#include "hicx/sv/small_variants.hpp"

#include <algorithm>
#include <atomic>
#include <cstdio>
#include <memory>
#include <numeric>
#include <stdexcept>
#include <string_view>
#include <tuple>
#include <unordered_map>
#include <unordered_set>

#include "hicx/bam_file.hpp"
#include "hicx/parallel.hpp"
#include "hicx/sv/alignment.hpp"
#include "hicx/sv/enzyme.hpp"
#include "hicx/sv/microc.hpp"
#include "hicx/sv/reference.hpp"
#include "hicx/sv/region_search.hpp"
#include "hicx/sv/text_search.hpp"

namespace hicx::sv {
namespace {

constexpr std::uint16_t kExclude = 0x904;  // unmapped, secondary, supplementary
constexpr std::int32_t kMinMapq = 20;
constexpr std::int64_t kMinClip = 10;
constexpr std::int64_t kSeed = 12;
constexpr std::int64_t kSearch = 1000;
constexpr std::int64_t kFlank = 10;        // junction k-mer half width
constexpr std::int64_t kCountFlank = 300;  // reads fetched around an event

enum class Kind : std::uint8_t { Del, Dup, Ins, InsUnknown };

const char* kind_name(Kind k) {
    switch (k) {
        case Kind::Del: return "DEL";
        case Kind::Dup: return "DUP";
        case Kind::Ins: return "INS";
        case Kind::InsUnknown: return "INS?";
    }
    return "";
}

struct Event {
    Kind kind;
    std::int64_t start;
    std::int64_t length;
    std::string seq;  // INS only
};

struct Key {
    std::int32_t tid;
    Kind kind;
    std::int64_t start;
    std::int64_t length;
    std::string seq;
    bool operator==(const Key& o) const {
        return tid == o.tid && kind == o.kind && start == o.start && length == o.length && seq == o.seq;
    }
};

struct KeyHash {
    std::size_t operator()(const Key& k) const noexcept {
        std::size_t h = std::hash<std::int64_t>{}(k.start * 1315423911LL + k.length);
        h ^= std::hash<std::int32_t>{}(k.tid) + 0x9e3779b97f4a7c15ULL + (h << 6) + (h >> 2);
        h ^= static_cast<std::size_t>(k.kind) * 0x85ebca6bULL + (h << 6);
        if (!k.seq.empty()) {
            h ^= std::hash<std::string>{}(k.seq) + (h << 6);
        }
        return h;
    }
};

// The molecule of a read: outer ends, strand, SEQ length.
struct Molecule {
    std::int64_t start;
    std::int64_t end;
    std::int32_t qlen;
    bool reverse;
    std::uint64_t name = 0;  // read name hash, 0 when read pairs are not counted (ignored by the comparisons)
    friend bool operator<(const Molecule& a, const Molecule& b) {
        return std::tie(a.start, a.end, a.reverse, a.qlen) < std::tie(b.start, b.end, b.reverse, b.qlen);
    }
    friend bool operator==(const Molecule& a, const Molecule& b) {
        return a.start == b.start && a.end == b.end && a.reverse == b.reverse && a.qlen == b.qlen;
    }
};

// A clip observation of --assay microc: the read name and the outer ends.
struct ClipObs {
    Key key;
    std::uint64_t name_hash;
    Molecule molecule;
};

struct Entry {
    Key key;
    std::vector<Molecule> molecules;
    std::int64_t cigar_reads = 0;
    std::int64_t clip_reads = 0;
    std::vector<Molecule> cigar_molecules;  // --assay microc: the molecules of the CIGAR evidence alone
};

// Events in order of first appearance.
class EventTable {
  public:
    void add(const Key& key, const Molecule& mol, bool from_cigar, std::uint64_t name_hash = 0, bool microc = false) {
        Entry& e = entry(key);
        if (microc) {
            if (from_cigar) {
                if (e.cigar_molecules.empty() || !(e.cigar_molecules.back() == mol)) {
                    e.cigar_molecules.push_back(mol);
                }
            } else {
                clip_obs.push_back(ClipObs{key, name_hash, mol});
            }
        } else if (e.molecules.empty() || !(e.molecules.back() == mol)) {
            e.molecules.push_back(mol);
        }
        (from_cigar ? e.cigar_reads : e.clip_reads) += 1;
    }
    void merge(EventTable& other) {
        for (Entry& o : other.entries) {
            Entry& e = entry(o.key);
            e.molecules.insert(e.molecules.end(), o.molecules.begin(), o.molecules.end());
            e.cigar_molecules.insert(e.cigar_molecules.end(), o.cigar_molecules.begin(), o.cigar_molecules.end());
            e.cigar_reads += o.cigar_reads;
            e.clip_reads += o.clip_reads;
        }
        clip_obs.insert(clip_obs.end(), other.clip_obs.begin(), other.clip_obs.end());
        std::vector<ClipObs>().swap(other.clip_obs);
        other.entries.clear();
        other.index.clear();
    }
    std::vector<Entry> entries;
    std::vector<ClipObs> clip_obs;  // --assay microc

  private:
    Entry& entry(const Key& key) {
        auto [it, inserted] = index.try_emplace(key, entries.size());
        if (inserted) {
            entries.push_back(Entry{key, {}, 0, 0});
        }
        return entries[it->second];
    }
    std::unordered_map<Key, std::size_t, KeyHash> index;
};

struct Region {
    std::int32_t tid;
    std::int64_t beg;
    std::int64_t end;
    std::int64_t prev_end = -1;  // end of the previous interval of a region set on the same reference (a read that starts before it was seen there)
};

struct Task {
    std::size_t region;
    std::int64_t beg;
    std::int64_t end;
    bool first_chunk;
};

struct Context {
    const SmallVariantOptions* options;
    const Enzyme* enzyme;
    std::vector<std::string> names;  // BAM references
    std::vector<Region> regions;
    std::uint64_t run_id;
};

struct Worker {
    std::uint64_t run_id = 0;
    std::unique_ptr<BamReader> bam;
    std::unique_ptr<ReferenceFasta> reference;
    BamRecord record;
    std::vector<CigarElement> cigar;
    std::string seq;
    std::vector<std::int64_t> hits;
};

std::atomic<std::uint64_t> g_run_counter{0};

Worker& thread_worker() {
    thread_local Worker worker;
    return worker;
}

Worker& worker_for(const Context& ctx) {
    Worker& worker = thread_worker();
    if (worker.run_id != ctx.run_id) {
        worker.bam.reset();
        worker.reference.reset();
        worker.bam = std::make_unique<BamReader>(ctx.options->bam);
        worker.bam->load_index();
        worker.reference = std::make_unique<ReferenceFasta>(ctx.options->reference);
        worker.run_id = ctx.run_id;
    }
    return worker;
}

// Events of the CIGAR insertions and deletions of a read.
void cigar_events(Worker& w, const std::string& chrom, std::int64_t min_len, std::vector<Event>& out) {
    std::int64_t pos = w.record.pos();
    std::int64_t q = 0;
    for (const CigarElement& el : w.cigar) {
        const std::int64_t n = el.length;
        switch (el.op) {
            case 'M': case '=': case 'X':
                pos += n;
                q += n;
                break;
            case 'D':
                if (n >= min_len) {
                    out.push_back(Event{Kind::Del, pos, n, {}});
                }
                pos += n;
                break;
            case 'N':
                pos += n;
                break;
            case 'I':
                if (n >= min_len && !w.seq.empty()) {
                    // A tandem duplication: the inserted bases equal an adjacent
                    // reference stretch, possibly shifted (the aligner places the
                    // copy anywhere in a repeat), so the insertion is a rotation
                    // of the neighbouring bases.
                    const std::string ins = w.seq.substr(static_cast<std::size_t>(q), static_cast<std::size_t>(n));
                    const std::int64_t off = std::max<std::int64_t>(0, pos - 2 * n);
                    const std::string_view local = w.reference->view_upper(chrom, off, pos + 2 * n);
                    find_all_overlapping(local, ins, off, w.hits);
                    bool rotation = false;
                    if (w.hits.empty()) {
                        const std::string_view next = w.reference->view_upper(chrom, pos, pos + n);
                        if (static_cast<std::int64_t>(next.size()) == n) {
                            for (std::int64_t k = 0; k < n && !rotation; ++k) {
                                rotation = std::string_view(ins).substr(static_cast<std::size_t>(k)) ==
                                               next.substr(0, static_cast<std::size_t>(n - k)) &&
                                           std::string_view(ins).substr(0, static_cast<std::size_t>(k)) ==
                                               next.substr(static_cast<std::size_t>(n - k));
                            }
                        }
                    }
                    if (!w.hits.empty()) {
                        std::int64_t best = w.hits.front();
                        for (std::int64_t h : w.hits) {
                            if (std::abs(h + n - pos) < std::abs(best + n - pos)) {
                                best = h;
                            }
                        }
                        out.push_back(Event{Kind::Dup, best, n, {}});
                    } else if (rotation) {
                        out.push_back(Event{Kind::Dup, pos, n, {}});
                    } else {
                        out.push_back(Event{Kind::Ins, pos, n, ins});
                    }
                }
                q += n;
                break;
            case 'S':
                q += n;
                break;
            default:
                break;
        }
    }
}

// Events explained by the soft clips of a read.
void clip_events(Worker& w, const Context& ctx, const std::string& chrom, std::int64_t reference_end,
                 std::vector<Event>& out) {
    const std::int64_t seq_len = static_cast<std::int64_t>(w.seq.size());
    for (int side = 0; side < 2; ++side) {
        const CigarElement& el = side == 0 ? w.cigar.front() : w.cigar.back();
        const std::int64_t n = el.length;
        if (el.op != 'S' || n < kMinClip) {
            continue;
        }
        const std::int64_t cut = side == 0 ? n : seq_len - n;
        if (has_ligation_motif(*ctx.enzyme, w.seq, cut)) {
            continue;
        }
        if (side == 1) {
            const std::int64_t p = reference_end;
            const std::string_view c = python_slice(w.seq, cut, cut + kSeed);
            const std::int64_t lo = std::max<std::int64_t>(0, p - kSearch);
            const std::string_view win = w.reference->view_upper(chrom, lo, p + kSearch);
            find_all_overlapping(win, c, lo, w.hits);
            std::int64_t del = -1;
            std::int64_t dup = -1;
            for (std::int64_t h : w.hits) {
                if (h > p && (del < 0 || h - p < del)) {
                    del = h - p;
                } else if (h < p && (dup < 0 || p - h < dup)) {
                    dup = p - h;
                }
            }
            if (del >= 0) {
                out.push_back(Event{Kind::Del, p, del, {}});
            } else if (dup >= 0) {
                out.push_back(Event{Kind::Dup, p - dup, dup, {}});
            } else {
                out.push_back(Event{Kind::InsUnknown, p, n, {}});
            }
        } else {
            const std::int64_t p = w.record.pos();
            const std::string_view c = python_slice(w.seq, cut - kSeed, cut);
            const std::int64_t lo = std::max<std::int64_t>(0, p - kSearch);
            const std::string_view win = w.reference->view_upper(chrom, lo, p + kSearch);
            find_all_overlapping(win, c, lo + kSeed, w.hits);  // ends of the matches
            std::int64_t del = -1;
            std::int64_t dup = -1;
            for (std::int64_t e : w.hits) {
                if (e < p && (del < 0 || p - e < del)) {
                    del = p - e;
                } else if (e > p && (dup < 0 || e - p < dup)) {
                    dup = e - p;
                }
            }
            if (del >= 0) {
                out.push_back(Event{Kind::Del, p - del, del, {}});
            } else if (dup >= 0) {
                out.push_back(Event{Kind::Dup, p, dup, {}});
            } else {
                out.push_back(Event{Kind::InsUnknown, p, n, {}});
            }
        }
    }
}

void run_task(const Context& ctx, const Task& task, EventTable& table) {
    Worker& w = worker_for(ctx);
    const Region& region = ctx.regions[task.region];
    const std::string& chrom = ctx.names[static_cast<std::size_t>(region.tid)];
    w.bam->fetch(region.tid, task.beg, task.end);
    std::vector<Event> events;
    while (w.bam->read(w.record)) {
        if ((w.record.flag() & kExclude) != 0 || w.record.mapq() < kMinMapq) {
            continue;
        }
        if (!task.first_chunk && w.record.pos() < task.beg) {
            continue;
        }
        if (task.first_chunk && w.record.pos() < region.prev_end) {
            continue;
        }
        w.record.cigar_into(w.cigar);
        if (w.cigar.empty()) {
            continue;
        }
        w.record.sequence_into(w.seq);
        const std::int64_t reflen = cigar_extent(w.cigar).reference_length;
        const std::int64_t pos = w.record.pos();
        const std::int64_t reference_end = pos + (reflen > 0 ? reflen : 1);  // bam_endpos
        Molecule mol{pos, reference_end, w.record.sequence_length(), (w.record.flag() & 0x10) != 0, 0};
        if (ctx.options->pair_count) {
            mol.name = read_name_hash(w.record.qname_cstr());
        }
        events.clear();
        cigar_events(w, chrom, ctx.options->min_length, events);
        const bool microc = ctx.options->assay == "microc";
        const std::uint64_t name_hash = microc ? read_name_hash(w.record.qname_cstr()) : 0;
        for (const Event& ev : events) {
            const Key key{region.tid, ev.kind, ev.start, ev.length, ev.seq};
            table.add(key, mol, true, name_hash, microc);
        }
        events.clear();
        if (!w.seq.empty()) {
            clip_events(w, ctx, chrom, reference_end, events);
        }
        for (const Event& ev : events) {
            if (ev.kind != Kind::InsUnknown && ev.length < ctx.options->min_length) {
                continue;
            }
            if (microc && ev.kind == Kind::InsUnknown) {
                continue;  // a clip that matches nothing nearby is a ligation partner in this assay
            }
            table.add(Key{region.tid, ev.kind, ev.start, ev.length, {}}, mol, false, name_hash, microc);
        }
    }
}

// The 20-mers across the mutant junction and across the reference at the same point.
void junction_kmers(ReferenceFasta& ref, const std::string& chrom, const Entry& e, std::string& mutant,
                    std::string& wild) {
    mutant.clear();
    wild.clear();
    auto f = [&](std::int64_t a, std::int64_t b) { return std::string(ref.view_upper(chrom, a, b)); };
    const std::int64_t start = e.key.start;
    const std::int64_t length = e.key.length;
    switch (e.key.kind) {
        case Kind::Del:
            mutant = f(start - kFlank, start) + f(start + length, start + length + kFlank);
            wild = f(start - kFlank, start + kFlank);
            break;
        case Kind::Dup: {
            const std::int64_t end = start + length;
            mutant = f(end - kFlank, end) + f(start, start + kFlank);
            wild = f(end - kFlank, end + kFlank);
            break;
        }
        case Kind::Ins:
            if (!e.key.seq.empty()) {
                std::string ins = e.key.seq + f(start, start + kFlank);
                ins.resize(std::min<std::size_t>(ins.size(), kFlank));
                mutant = f(start - kFlank, start) + ins;
                wild = f(start - kFlank, start + kFlank);
            }
            break;
        case Kind::InsUnknown:
            break;
    }
}

struct MoleculeName {
    std::string name;
    std::int64_t pos;
    bool reverse;
    bool operator==(const MoleculeName& o) const {
        return pos == o.pos && reverse == o.reverse && name == o.name;
    }
};
struct MoleculeNameHash {
    std::size_t operator()(const MoleculeName& m) const noexcept {
        return std::hash<std::string>{}(m.name) ^ (std::hash<std::int64_t>{}(m.pos) * 31 + m.reverse);
    }
};

// Molecules (name before '/', start, strand) whose read contains the mutant or
// the reference k-mer on either strand.
void kmer_counts(Worker& w, const Context& ctx, std::int32_t tid, std::int64_t pos, const std::string& mutant,
                 const std::string& wild, std::int64_t& n_mut, std::int64_t& n_wild,
                 bool duplication, std::int64_t far_pos = -1) {
    n_mut = n_wild = 0;
    if (mutant.empty()) {
        return;
    }
    const std::string mutant_rc = reverse_complement_acgtn(mutant);
    const std::string wild_rc = reverse_complement_acgtn(wild);
    std::unordered_set<MoleculeName, MoleculeNameHash> in_mutant, in_wild;
    // The reads within kCountFlank of the event start are searched first, as always.
    // far_pos is the junction of a tandem duplication, where the reference k-mer
    // lies ([far_pos - kFlank, far_pos + kFlank)); it is >= 0 only when the junction
    // is beyond the start window. That window then covers the k-mer position when
    // one of its reads reaches the end of the k-mer; reach is the largest end
    // (reference end, or start plus read length, the larger) among the reads
    // searched. If no read reaches it, the reference molecules were never searched
    // and the window around the junction is searched as well. Otherwise nothing changes.
    std::int64_t reach = 0;
    auto scan = [&](std::int64_t beg, std::int64_t end) {
        w.bam->fetch(tid, std::max<std::int64_t>(0, beg), end);
        while (w.bam->read(w.record)) {
            if ((w.record.flag() & 0x900) != 0 || w.record.sequence_length() == 0) {
                continue;
            }
            reach = std::max<std::int64_t>(reach, static_cast<std::int64_t>(w.record.end_pos()));
            reach = std::max<std::int64_t>(
                reach, static_cast<std::int64_t>(w.record.pos()) + static_cast<std::int64_t>(w.record.sequence_length()));
            w.record.sequence_into(w.seq);
            std::string name = w.record.qname();
            name.resize(std::min(name.size(), name.find('/')));
            MoleculeName mol{std::move(name), w.record.pos(), (w.record.flag() & 0x10) != 0};
            if (w.seq.find(mutant) != std::string::npos || w.seq.find(mutant_rc) != std::string::npos) {
                in_mutant.insert(mol);
            }
            if (w.seq.find(wild) != std::string::npos || w.seq.find(wild_rc) != std::string::npos) {
                in_wild.insert(std::move(mol));
            }
        }
    };
    scan(pos - kCountFlank, pos + kCountFlank);
    if (far_pos >= 0 && reach < far_pos + kFlank) {
        scan(far_pos - kCountFlank, far_pos + kCountFlank);
    }
    n_mut = static_cast<std::int64_t>(in_mutant.size());
    n_wild = static_cast<std::int64_t>(in_wild.size());
    if (duplication) {
        // The reference k-mer across the junction is carried by every molecule that covers
        // it, the reference allele once and the duplicated allele at the end of its second
        // copy, like k_alt once per molecule. The molecules of the reference allele are the
        // carriers of k_ref minus the carriers of k_alt. (Removing the molecules that
        // carry both k-mers is not enough: the carriers of k_ref in the duplicated allele
        // are other reads than the carriers of k_alt.)
        n_wild = n_wild > n_mut ? n_wild - n_mut : 0;
    }
    (void)ctx;
}


// Two support values of a tandem duplication that do not depend on the k-mers.
//  outward_pairs: read pairs (mates are separate alignments, paired by the read name up to
//    '/') whose two mates lie inside [start - 50, end + 50] with the left mate on the reverse
//    and the right mate on the forward strand; in the duplicated allele such a pair joins the
//    end of one copy to the start of the next. Primary alignments with MAPQ >= 20. Counted as
//    molecules like the support: by the read name and the outer positions of the pair
//    (--countMolecules pair), or by the outer positions (outerEnds).
//  copy_ratio: reads whose midpoint lies inside [start, end) over the mean of the reads of the
//    flanks [start - length, start) and [end, end + length), same filters, reads collapsed
//    like the support molecules. One fetch of the three intervals serves both values.
void dup_support(Worker& w, const Context& ctx, std::int32_t tid, std::int64_t start, std::int64_t length,
                 std::int64_t& outward_pairs, double& copy_ratio) {
    constexpr std::int64_t kPairSlack = 50;
    const std::int64_t end = start + length;
    const std::int64_t reach = std::max(length, kPairSlack);
    const bool by_name = ctx.options->pair_count;
    struct Mate {
        std::uint64_t name;
        std::int64_t pos;
        std::int64_t end;
        bool reverse;
    };
    std::vector<Mate> mates;
    std::vector<std::tuple<std::uint64_t, std::int64_t, std::int64_t, bool>> inside, left, right;
    w.bam->fetch(tid, std::max<std::int64_t>(0, start - reach), end + reach);
    while (w.bam->read(w.record)) {
        if ((w.record.flag() & kExclude) != 0 || w.record.mapq() < kMinMapq || w.record.sequence_length() == 0) {
            continue;
        }
        const std::int64_t pos = w.record.pos();
        const std::int64_t read_end = static_cast<std::int64_t>(w.record.end_pos());
        const bool reverse = (w.record.flag() & 0x10) != 0;
        const std::uint64_t name = read_name_hash(w.record.qname_cstr());
        const std::int64_t mid = (pos + read_end) / 2;
        const auto key = std::make_tuple(by_name ? name : 0ULL, pos, read_end, reverse);
        if (mid >= start && mid < end) {
            inside.push_back(key);
        } else if (mid >= start - length && mid < start) {
            left.push_back(key);
        } else if (mid >= end && mid < end + length) {
            right.push_back(key);
        }
        if (pos >= start - kPairSlack && read_end <= end + kPairSlack) {
            mates.push_back(Mate{name, pos, read_end, reverse});
        }
    }
    auto distinct = [](auto& v) {
        std::sort(v.begin(), v.end());
        return static_cast<std::int64_t>(std::unique(v.begin(), v.end()) - v.begin());
    };
    const double flank = 0.5 * static_cast<double>(distinct(left) + distinct(right));
    copy_ratio = flank > 0 ? static_cast<double>(distinct(inside)) / flank : -1;
    std::sort(mates.begin(), mates.end(), [](const Mate& a, const Mate& b) { return a.name < b.name; });
    std::vector<std::tuple<std::uint64_t, std::int64_t, std::int64_t>> pairs;
    for (std::size_t i = 0; i < mates.size();) {
        std::size_t j = i;
        while (j < mates.size() && mates[j].name == mates[i].name) {
            ++j;
        }
        for (std::size_t a = i; a < j; ++a) {
            for (std::size_t b = a + 1; b < j; ++b) {
                const Mate& l = mates[a].pos <= mates[b].pos ? mates[a] : mates[b];
                const Mate& r = mates[a].pos <= mates[b].pos ? mates[b] : mates[a];
                if (l.pos < r.pos && l.reverse && !r.reverse) {
                    pairs.emplace_back(by_name ? l.name : 0ULL, l.pos, r.end);
                }
            }
        }
        i = j;
    }
    outward_pairs = distinct(pairs);
}

}  // namespace

SmallVariantResult call_small_variants(const SmallVariantOptions& options) {
    if (options.assay != "hic" && options.assay != "microc") {
        throw std::runtime_error("unknown assay '" + options.assay + "' (hic or microc)");
    }
    const bool microc = options.assay == "microc";
    const Enzyme& enzyme = enzyme_by_name(microc ? std::string("none") : options.enzyme);
    BamReader header(options.bam);
    header.load_index();
    Context ctx;
    ctx.options = &options;
    ctx.enzyme = &enzyme;
    ctx.names = header.references();
    ctx.run_id = ++g_run_counter;
    RegionSearch search;
    search.select(options.selection, options.regions_mode, options.region_min_support, options.drop_problem_regions,
                  !options.regions.empty(), header.references(), header.lengths());
    if (search.restrict) {
        for (const SearchInterval& interval :
             search_intervals(search.selected.regions, [&](const std::string& name) { return header.tid_of(name); })) {
            ctx.regions.push_back(Region{interval.tid, interval.beg, interval.end, interval.prev_end});
        }
    } else if (options.regions.empty()) {
        for (std::size_t tid = 0; tid < header.references().size(); ++tid) {
            ctx.regions.push_back(Region{static_cast<std::int32_t>(tid), 0, header.lengths()[tid]});
        }
    } else {
        for (const std::string& text : options.regions) {
            Region region{};
            if (!header.parse_region(text, &region.tid, &region.beg, &region.end)) {
                throw std::runtime_error("region '" + text + "' is not a reference of " + options.bam);
            }
            ctx.regions.push_back(region);
        }
    }
    {
        ReferenceFasta reference(options.reference);  // fail early for a chromosome the FASTA lacks
        for (const Region& region : ctx.regions) {
            if (!reference.has(ctx.names[static_cast<std::size_t>(region.tid)])) {
                throw std::runtime_error("reference sequence '" + ctx.names[static_cast<std::size_t>(region.tid)] +
                                         "' is not in " + options.reference);
            }
        }
    }

    std::vector<Task> tasks;
    const std::int64_t chunk = std::max<std::int64_t>(1, options.chunk_bp);
    for (std::size_t r = 0; r < ctx.regions.size(); ++r) {
        bool first = true;
        std::int64_t beg = ctx.regions[r].beg;
        do {
            const std::int64_t end = std::min(ctx.regions[r].end, beg + chunk);
            tasks.push_back(Task{r, beg, end, first});
            first = false;
            beg = end;
        } while (beg < ctx.regions[r].end);
    }
    std::vector<EventTable> tables(tasks.size());
    const unsigned int threads = std::max(1U, options.threads);
    parallel_for(tasks.size(), threads, [&](std::size_t i) { run_task(ctx, tasks[i], tables[i]); });
    EventTable merged;
    for (EventTable& t : tables) {
        merged.merge(t);
    }
    tables.clear();

    // --assay microc: recurrence test of the clip evidence against the ligation null.
    struct ClipClass {
        std::int32_t exact = 0;
        double expected = 0, p = 1, q = 1;
        AssayClass klass = AssayClass::Ligation;
    };
    struct ClipKey {
        std::int32_t tid;
        char side;
        std::int32_t p1, p2;
        bool operator==(const ClipKey& o) const { return tid == o.tid && side == o.side && p1 == o.p1 && p2 == o.p2; }
    };
    struct ClipKeyHash {
        std::size_t operator()(const ClipKey& k) const noexcept {
            return std::hash<std::int64_t>{}((static_cast<std::int64_t>(k.p1) * 1000003LL + k.p2) * 131 + k.tid * 7 + k.side);
        }
    };
    std::unordered_map<ClipKey, ClipClass, ClipKeyHash> clip_class;
    std::string null_curve_text;
    if (microc) {
        std::vector<JunctionObservation> observations;
        std::vector<MicrocExtra> extras;
        observations.reserve(merged.clip_obs.size());
        for (const ClipObs& c : merged.clip_obs) {
            const bool del = c.key.kind == Kind::Del;
            const Breakend b1{c.key.tid, static_cast<std::int32_t>(c.key.start), del ? 'L' : 'R'};
            const Breakend b2{c.key.tid, static_cast<std::int32_t>(c.key.start + c.key.length), del ? 'R' : 'L'};
            JunctionObservation o;
            o.junction = BreakendPair{b1, b2};
            o.dedup = DedupKey{c.key.tid, c.molecule.start, c.molecule.qlen * 2 + (c.molecule.reverse ? 1 : 0),
                               c.molecule.end};
            observations.push_back(o);
            MicrocExtra x;
            x.name_hash = c.name_hash;
            x.start_chrom = c.key.tid;
            x.start_pos = static_cast<std::int32_t>(c.molecule.reverse ? c.molecule.end : c.molecule.start);
            x.start_reverse = c.molecule.reverse ? 1 : 0;
            extras.push_back(x);
        }
        MicrocOptions mo;
        mo.min_exact = options.min_exact_molecules;
        mo.fdr = options.assay_fdr;
        mo.window = options.null_window;
        mo.heldout = options.null_heldout;
        mo.min_support = 1;
        mo.cluster_distance = 0;
        const MicrocStage1 stage = microc_stage1(observations, extras, mo);
        for (const MicrocCall& c : stage.calls) {
            clip_class[ClipKey{c.cluster.junction.first.chrom, c.cluster.junction.first.side,
                               c.cluster.junction.first.pos, c.cluster.junction.second.pos}] =
                ClipClass{c.exact_molecules, c.expected, c.p, c.q, c.klass};
        }
        null_curve_text = format_null_curve(stage.null_curve);
        merged.clip_obs.clear();
        merged.clip_obs.shrink_to_fit();
    }
    std::vector<std::int64_t> support_of(merged.entries.size(), 0);
    std::vector<ClipClass> class_of(merged.entries.size());
    std::vector<bool> has_class(merged.entries.size(), false);

    // An event is kept with enough molecules (the threshold is lowered inside an interval), when it starts in an
    // interval in --regionsMode restrict, and not in a problem region with --dropProblemRegions.
    const auto accepted = [&](const Entry& entry, std::int64_t support) {
        const std::string& chrom = ctx.names[static_cast<std::size_t>(entry.key.tid)];
        if (support < search.lowered(options.min_support, chrom, entry.key.start)) {
            return false;
        }
        if (search.restrict && !search.in_region(chrom, entry.key.start)) {
            return false;
        }
        return !(search.drop_problem && search.in_problem(chrom, entry.key.start));
    };
    // The events with enough molecules, in order of first appearance.
    std::vector<std::size_t> kept;
    for (std::size_t i = 0; i < merged.entries.size(); ++i) {
        Entry& entry = merged.entries[i];
        if (microc) {
            std::vector<Molecule>& cm = entry.cigar_molecules;
            std::sort(cm.begin(), cm.end());
            cm.erase(std::unique(cm.begin(), cm.end()), cm.end());
            std::int64_t support = static_cast<std::int64_t>(cm.size());
            if (entry.clip_reads > 0 && (entry.key.kind == Kind::Del || entry.key.kind == Kind::Dup)) {
                const bool del = entry.key.kind == Kind::Del;
                const auto found = clip_class.find(ClipKey{entry.key.tid, del ? 'L' : 'R',
                                                            static_cast<std::int32_t>(entry.key.start),
                                                            static_cast<std::int32_t>(entry.key.start + entry.key.length)});
                ClipClass cc;
                if (found != clip_class.end()) {
                    cc = found->second;
                } else {
                    cc.exact = 1;
                }
                class_of[i] = cc;
                has_class[i] = true;
                if (cc.klass == AssayClass::Genomic) {
                    support += cc.exact;
                }
            }
            support_of[i] = support;
            if (accepted(entry, support)) {
                kept.push_back(i);
            }
            continue;
        }
        std::vector<Molecule>& m = entry.molecules;
        std::sort(m.begin(), m.end());
        std::int64_t support = 0;
        if (options.pair_count) {
            // molecules with identical ends are PCR duplicates, molecules of one read name are one pair
            std::vector<std::int32_t> parent(m.size());
            std::iota(parent.begin(), parent.end(), 0);
            const auto find = [&](std::int32_t x) {
                while (parent[static_cast<std::size_t>(x)] != x) {
                    parent[static_cast<std::size_t>(x)] = parent[static_cast<std::size_t>(parent[static_cast<std::size_t>(x)])];
                    x = parent[static_cast<std::size_t>(x)];
                }
                return x;
            };
            const auto unite = [&](std::int32_t a, std::int32_t b) {
                a = find(a);
                b = find(b);
                if (a != b) {
                    parent[static_cast<std::size_t>(std::max(a, b))] = std::min(a, b);
                }
            };
            for (std::size_t k = 1; k < m.size(); ++k) {
                if (m[k] == m[k - 1]) {
                    unite(static_cast<std::int32_t>(k), static_cast<std::int32_t>(k - 1));
                }
            }
            std::vector<std::int32_t> order(m.size());
            std::iota(order.begin(), order.end(), 0);
            std::sort(order.begin(), order.end(), [&](std::int32_t a, std::int32_t b) {
                return std::tie(m[static_cast<std::size_t>(a)].name, a) < std::tie(m[static_cast<std::size_t>(b)].name, b);
            });
            for (std::size_t k = 1; k < order.size(); ++k) {
                if (m[static_cast<std::size_t>(order[k])].name != 0 &&
                    m[static_cast<std::size_t>(order[k])].name == m[static_cast<std::size_t>(order[k - 1])].name) {
                    unite(order[k], order[k - 1]);
                }
            }
            for (std::size_t k = 0; k < m.size(); ++k) {
                support += find(static_cast<std::int32_t>(k)) == static_cast<std::int32_t>(k) ? 1 : 0;
            }
        } else {
            m.erase(std::unique(m.begin(), m.end()), m.end());
            support = static_cast<std::int64_t>(m.size());
        }
        support_of[i] = support;
        if (accepted(entry, support)) {
            kept.push_back(i);
        }
    }
    std::vector<SmallVariantCall> calls(kept.size());
    parallel_for(kept.size(), threads, [&](std::size_t i) {
        Worker& w = worker_for(ctx);
        const Entry& e = merged.entries[kept[i]];
        const std::string& chrom = ctx.names[static_cast<std::size_t>(e.key.tid)];
        std::string mutant, wild;
        junction_kmers(*w.reference, chrom, e, mutant, wild);
        SmallVariantCall& c = calls[i];
        const std::int64_t far_pos =
            (e.key.kind == Kind::Dup && e.key.length > kCountFlank) ? e.key.start + e.key.length : -1;
        kmer_counts(w, ctx, e.key.tid, e.key.start, mutant, wild, c.mut_reads, c.ref_reads,
                    e.key.kind == Kind::Dup, far_pos);
        if (e.key.kind == Kind::Dup) {
            c.has_dup_support = true;
            dup_support(w, ctx, e.key.tid, e.key.start, e.key.length, c.outward_pairs, c.copy_ratio);
        }
        c.chrom = chrom;
        c.start = e.key.start;
        c.type = kind_name(e.key.kind);
        c.length = e.key.length;
        c.ins_seq = e.key.seq;
        c.support = support_of[kept[i]];
        if (microc) {
            if (has_class[kept[i]]) {
                const ClipClass& cc = class_of[kept[i]];
                c.clip_molecules = cc.exact;
                c.expected = cc.expected;
                c.p = cc.p;
                c.q = cc.q;
                c.assay_class = assay_class_name(cc.klass);
            } else {
                c.assay_class = "cigar";
            }
        }
        c.cigar_reads = e.cigar_reads;
        c.clip_reads = e.clip_reads;
        c.in_region = search.in_region(chrom, e.key.start);
        c.in_problem_region = search.in_problem(chrom, e.key.start);
        const bool insertion = e.key.kind == Kind::Ins || e.key.kind == Kind::Dup;
        if (insertion && e.key.length == 4 &&
            (is_fill_in_rotation(e.key.seq) || is_fill_in_rotation(w.reference->view_upper(chrom, e.key.start, e.key.start + 4)))) {
            c.flag = "ligation_fillin?";
        }
    });
    Worker& caller = thread_worker();
    caller.bam.reset();
    caller.reference.reset();
    caller.run_id = 0;
    std::stable_sort(calls.begin(), calls.end(),
                     [](const SmallVariantCall& a, const SmallVariantCall& b) { return a.support > b.support; });
    SmallVariantResult result;
    result.calls = std::move(calls);
    result.microc = microc;
    result.null_curve_text = std::move(null_curve_text);
    result.region_column = search.regions;
    result.problem_column = search.problem;
    result.messages = search.selected.messages;
    return result;
}

std::string format_small_variant_table(const SmallVariantResult& result) {
    std::string out = "chrom\tstart0\ttype\tlength\tins_seq\tsupport\tcigar_reads\tclip_reads\tref_reads\taf\tflag";
    if (result.microc) {
        out += "\tclip_molecules\tligation_expected\tp_recurrence\tq_recurrence\tassay_class";
    }
    if (result.region_column) {
        out += "\tin_region";
    }
    if (result.problem_column) {
        out += "\tin_problem_region";
    }
    out += "\toutward_pairs\tcopy_ratio\n";
    for (const SmallVariantCall& c : result.calls) {
        // Python round(x, 3) printed with str(): three decimals, trailing zeros
        // removed, at least one decimal.
        const double af = static_cast<double>(c.mut_reads) / static_cast<double>(std::max<std::int64_t>(1, c.mut_reads + c.ref_reads));
        char buf[32];
        std::snprintf(buf, sizeof buf, "%.3f", af);
        std::string text = buf;
        while (text.size() > 1 && text.back() == '0' && text[text.size() - 2] != '.') {
            text.pop_back();
        }
        out += c.chrom + '\t' + std::to_string(c.start) + '\t' + c.type + '\t' + std::to_string(c.length) + '\t' +
               c.ins_seq + '\t' + std::to_string(c.support) + '\t' + std::to_string(c.cigar_reads) + '\t' +
               std::to_string(c.clip_reads) + '\t' + std::to_string(c.ref_reads) + '\t' + text + '\t' + c.flag;
        if (result.microc) {
            char nb[96];
            std::snprintf(nb, sizeof nb, "\t%lld\t%.4g\t%.4g\t%.4g\t", static_cast<long long>(c.clip_molecules),
                          c.expected, c.p, c.q);
            out += nb + c.assay_class;
        }
        if (result.region_column) {
            out += c.in_region ? "\t1" : "\t0";
        }
        if (result.problem_column) {
            out += c.in_problem_region ? "\t1" : "\t0";
        }
        if (c.has_dup_support) {
            out += '\t' + std::to_string(c.outward_pairs) + '\t';
            if (c.copy_ratio < 0) {
                out += "NA";
            } else {
                char rb[32];
                std::snprintf(rb, sizeof rb, "%.3f", c.copy_ratio);
                out += rb;
            }
        } else {
            out += "\t\t";
        }
        out += '\n';
    }
    return out;
}

}  // namespace hicx::sv
