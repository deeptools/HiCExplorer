#include "hicx/sv/junction_caller.hpp"

#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <memory>
#include <stdexcept>
#include <unordered_map>
#include <unordered_set>

#include "hicx/bam_file.hpp"
#include "hicx/cool_adapter.hpp"
#include "hicx/json_lite.hpp"
#include "hicx/parallel.hpp"
#include "hicx/sv/alignment.hpp"
#include "hicx/sv/clip_realign.hpp"
#include "hicx/sv/enzyme.hpp"
#include "hicx/sv/library_index.hpp"
#include "hicx/sv/junction_annotation.hpp"
#include "hicx/sv/microc.hpp"
#include "hicx/sv/reference.hpp"
#include "hicx/sv/region_search.hpp"

namespace hicx::sv {
namespace {

constexpr std::uint16_t kSplitExclude = 0x904;  // unmapped, secondary, supplementary
constexpr std::uint16_t kClipExclude = 0x504;   // unmapped, secondary, duplicate

struct Counters {
    std::int64_t reads_with_SA = 0;
    std::int64_t junction_low_quality = 0;
    std::int64_t junction_ligation_motif = 0;
    std::int64_t junction_ref_site = 0;
    std::int64_t junction_trivial = 0;
    std::int64_t junction_genomic = 0;
    std::int64_t clip_realigned = 0;
    std::int64_t clip_ref_site = 0;
    std::int64_t clip_trivial = 0;
    std::int64_t junction_clip = 0;
    std::int64_t junction_polyg = 0;
    std::int64_t records_primary = 0;  // --assay microc only
};

struct Region {
    std::int32_t tid;
    std::int64_t beg;
    std::int64_t end;
    std::int64_t prev_end = -1;  // end of the previous interval of a region set on the same reference (a read that starts before it was seen there)
};

struct Task {
    std::size_t region;
    std::int64_t beg;  // query interval [beg, end)
    std::int64_t end;
    bool first_chunk;  // accepts reads that start before beg
    bool clip_pass;
};

struct TaskOutput {
    Counters counters;
    std::vector<JunctionObservation> observations;
    std::vector<MicrocExtra> extras;   // --assay microc: parallel to observations
    std::vector<ReadJoints> reads;     // --assay microc: split reads with at least one joint
    std::vector<MateHit> hits;         // --assay microc, second pass
};

struct Context {
    const JunctionCallOptions* options;
    const Enzyme* enzyme;
    const ChromTable* chroms;
    std::vector<Region> regions;
    std::uint64_t run_id;
    bool microc = false;
    bool poly_g_mask = false;
    const std::unordered_set<std::uint64_t>* mate_names = nullptr;
    const RegionSearch* search = nullptr;
    const LibraryIndex* library = nullptr;  // sequence mode
    std::int32_t min_kmer_hits = 1;
};

// The library element that a read piece [qs, qe) of `seq` matches best, -1: none.
std::int32_t piece_label(const Context& ctx, const std::string& seq, std::int32_t qs, std::int32_t qe) {
    if (ctx.library == nullptr || qs < 0 || qe > static_cast<std::int32_t>(seq.size()) ||
        qe - qs < ctx.library->k()) {
        return -1;
    }
    const auto hit = ctx.library->search(std::string_view(seq).substr(static_cast<std::size_t>(qs), static_cast<std::size_t>(qe - qs)),
                                         ctx.min_kmer_hits);
    return hit ? hit->element : -1;
}
// label of the breakend `own` of an observation whose junction is in canonical order
void set_label(JunctionObservation& o, const Breakend& own, std::int32_t label) {
    if (o.junction.first == own) {
        o.label1 = label;
    } else {
        o.label2 = label;
    }
}

// Region modes: a call lies in an interval (or a problem region) when one of its two breakends does.
bool breakend_in_region(const Context& ctx, const Breakend& b) {
    return ctx.search->in_region(ctx.chroms->name(b.chrom), b.pos);
}
bool call_in_region(const Context& ctx, const Breakend& a, const Breakend& b) {
    return breakend_in_region(ctx, a) || breakend_in_region(ctx, b);
}
bool call_in_problem(const Context& ctx, const Breakend& a, const Breakend& b) {
    return ctx.search->in_problem(ctx.chroms->name(a.chrom), a.pos) || ctx.search->in_problem(ctx.chroms->name(b.chrom), b.pos);
}
// --regionMinSupport: the threshold of a call with a breakend in an interval.
std::int32_t lowered_for(const Context& ctx, std::int32_t threshold, const Breakend& a, const Breakend& b) {
    return ctx.search->min_support > 0 && call_in_region(ctx, a, b) ? std::min(threshold, ctx.search->min_support) : threshold;
}

// Per thread handles, rebuilt when a new run starts.
struct Worker {
    std::uint64_t run_id = 0;
    std::unique_ptr<BamReader> bam;
    std::unique_ptr<ReferenceFasta> reference;
    BamRecord record;
    std::vector<CigarElement> cigar;
    std::string seq;
    std::vector<Segment> segments;
    std::vector<SaHit> sa_scratch;
    std::vector<CigarElement> cigar_scratch;
    LocalRealigner realigner;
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
        worker.realigner.reset();
        worker.run_id = ctx.run_id;
    }
    return worker;
}

void primary_of(Worker& w, const Context& ctx, PrimaryAlignment& primary, std::string_view& sa,
                bool& has_sa) {
    const BamRecord& r = w.record;
    r.cigar_into(w.cigar);
    r.sequence_into(w.seq);
    if (w.seq.empty()) {
        w.seq = "*";  // SAM text of a record without a sequence
    }
    primary.chrom = ctx.chroms->id_of_tid(r.tid());
    primary.pos = r.pos();
    primary.reverse = (r.flag() & 0x10) != 0;
    primary.mapq = r.mapq();
    primary.seq_length = static_cast<std::int32_t>(w.seq.size());
    primary.cigar = &w.cigar;
    has_sa = r.has_tag("SA");
    const char* text = r.tag_z("SA");
    sa = text != nullptr ? std::string_view(text) : std::string_view();
}

std::uint8_t xa_alternatives(const BamRecord& record) {
    const char* xa = record.tag_z("XA");
    if (xa == nullptr) {
        return 0;
    }
    int n = 0;
    for (const char* p = xa; *p != '\0'; ++p) {
        n += *p == ';';
    }
    return static_cast<std::uint8_t>(std::min(n, 255));
}

// DUST score times three of the read piece, 0 when the piece is not inside the sequence.
std::uint8_t piece_dust3(const std::string& seq, const Segment& s) {
    if (s.qs < 0 || s.qe > static_cast<std::int32_t>(seq.size()) || s.qe <= s.qs) {
        return 0;
    }
    const double score = dust_score(seq.data() + s.qs, static_cast<std::size_t>(s.qe - s.qs));
    return static_cast<std::uint8_t>(std::min(255.0, std::floor(score * 3.0 + 0.5)));
}


// A joint passes when both pieces are long enough and confidently placed.
bool passes_quality(const Segment& a, const Segment& b) {
    return a.query_length() >= kMinPieceLength && b.query_length() >= kMinPieceLength &&
           a.mapq >= kMinMappingQuality && b.mapq >= kMinMappingQuality;
}

std::uint8_t count_joints(const std::vector<Segment>& ps) {
    int joints = 0;
    for (std::size_t i = 0; i + 1 < ps.size(); ++i) {
        joints += passes_quality(ps[i], ps[i + 1]) ? 1 : 0;
    }
    return static_cast<std::uint8_t>(std::min(joints, 255));
}

std::int64_t breakend_pos_a(const Segment& a, std::int64_t cut) {
    return a.same_strand ? a.re - 1 - (a.qe - cut) : a.rs + (a.qe - cut);
}
std::int64_t breakend_pos_b(const Segment& b, std::int64_t cut) {
    return b.same_strand ? b.rs - (b.qs - cut) : b.re - 1 + (b.qs - cut);
}

char complement_base(char c) {
    switch (c) {
        case 'A': return 'T';
        case 'C': return 'G';
        case 'G': return 'C';
        case 'T': return 'A';
        default: return 'N';
    }
}

// Left normalisation of a microhomology. When the two pieces abut or overlap, every cut point
// between the largest and the smallest one for which the read bases agree with both
// reference placements describes the same junction. The cut points are extended from the
// aligned ones over the bases that match; of the two extreme placements the one with
// the smaller breakend pair (the order of canonical_pair) is returned, which does not depend
// on the orientation of the read. A junction with inserted bases between the pieces is kept.
void normalise_microhomology(Worker& w, const Context& ctx, const Segment& a, const Segment& b, Breakend& be_a,
                             Breakend& be_b) {
    constexpr std::int64_t kMaxShift = 50;
    constexpr std::int64_t kKeep = 15;  // bases that stay with a piece
    if (a.qe < b.qs || w.seq.empty() || w.seq == "*") {
        return;
    }
    std::int64_t lo = b.qs;
    std::int64_t hi = a.qe;
    const std::int64_t seq_len = static_cast<std::int64_t>(w.seq.size());
    // base of the reference at pos of the chromosome, from a window fetched once per side
    std::string window;
    std::int64_t window_start = 0;
    const auto fetch_window = [&](std::int32_t chrom, std::int64_t from, std::int64_t to) {
        window_start = std::max<std::int64_t>(0, from);
        w.reference->fetch_upper(ctx.chroms->name(chrom), window_start, std::max(window_start, to), window);
    };
    const auto ref_base = [&](std::int64_t pos) -> char {
        const std::int64_t i = pos - window_start;
        return i >= 0 && i < static_cast<std::int64_t>(window.size()) ? window[static_cast<std::size_t>(i)] : 'N';
    };
    // extend the cut to the left: bases move from piece a to piece b
    {
        const std::int64_t span = std::min<std::int64_t>(kMaxShift, std::max<std::int64_t>(0, lo - a.qs - kKeep));
        if (span > 0) {
            if (b.same_strand) {
                fetch_window(b.chrom, b.rs - span, b.rs);
            } else {
                fetch_window(b.chrom, b.re, b.re + span);
            }
        }
        for (std::int64_t t = 1; t <= span; ++t) {
            const std::int64_t q = lo - 1;
            const std::int64_t ref_pos = b.same_strand ? b.rs - (b.qs - q) : b.re - 1 + (b.qs - q);
            if (ref_pos < 0 || q < 0 || q >= seq_len) {
                break;
            }
            const char r = ref_base(ref_pos);
            const char expected = b.same_strand ? r : complement_base(r);
            if (expected == 'N' || expected != w.seq[static_cast<std::size_t>(q)]) {
                break;
            }
            --lo;
        }
    }
    // extend the cut to the right: bases move from piece b to piece a
    {
        const std::int64_t span = std::min<std::int64_t>(kMaxShift, std::max<std::int64_t>(0, b.qe - hi - kKeep));
        if (span > 0) {
            if (a.same_strand) {
                fetch_window(a.chrom, a.re, a.re + span);
            } else {
                fetch_window(a.chrom, a.rs - span, a.rs);
            }
        }
        for (std::int64_t t = 1; t <= span; ++t) {
            const std::int64_t q = hi;
            const std::int64_t ref_pos = a.same_strand ? a.re + (q - a.qe) : a.rs - 1 - (q - a.qe);
            if (ref_pos < 0 || q >= seq_len) {
                break;
            }
            const char r = ref_base(ref_pos);
            const char expected = a.same_strand ? r : complement_base(r);
            if (expected == 'N' || expected != w.seq[static_cast<std::size_t>(q)]) {
                break;
            }
            ++hi;
        }
    }
    const auto breakends_at = [&](std::int64_t cut) {
        const Breakend ea{a.chrom, static_cast<std::int32_t>(breakend_pos_a(a, cut)), a.same_strand ? 'L' : 'R'};
        const Breakend eb{b.chrom, static_cast<std::int32_t>(breakend_pos_b(b, cut)), b.same_strand ? 'R' : 'L'};
        return std::pair<Breakend, Breakend>(ea, eb);
    };
    const auto at_lo = breakends_at(lo);
    const auto at_hi = breakends_at(hi);
    const BreakendPair p_lo = canonical_pair(at_lo.first, at_lo.second);
    const BreakendPair p_hi = canonical_pair(at_hi.first, at_hi.second);
    const bool choose_lo = std::tie(p_lo.first, p_lo.second) < std::tie(p_hi.first, p_hi.second);
    be_a = choose_lo ? at_lo.first : at_hi.first;
    be_b = choose_lo ? at_lo.second : at_hi.second;
}

// A piece of at least 20 bases of which 80 percent or more are G, or C (poly-G read on the other strand).
bool is_poly_gc(const std::string& seq, const Segment& s) {
    if (s.qs < 0 || s.qe > static_cast<std::int32_t>(seq.size()) || s.qe - s.qs < 20) {
        return false;
    }
    std::int32_t g = 0, c = 0;
    for (std::int32_t i = s.qs; i < s.qe; ++i) {
        g += seq[static_cast<std::size_t>(i)] == 'G' ? 1 : 0;
        c += seq[static_cast<std::size_t>(i)] == 'C' ? 1 : 0;
    }
    const std::int32_t need = (4 * (s.qe - s.qs) + 4) / 5;
    return g >= need || c >= need;
}

std::uint64_t piece_locus(const Segment& s) { return locus_id(s.chrom, s.rs); }

void run_split_task(const Context& ctx, const Task& task, TaskOutput& out) {
    Worker& w = worker_for(ctx);
    const Region& region = ctx.regions[task.region];
    SiteTest site(*w.reference, *ctx.enzyme);
    w.bam->fetch(region.tid, task.beg, task.end);
    Counters& cnt = out.counters;
    while (w.bam->read(w.record)) {
        const std::uint16_t flag = w.record.flag();
        if (task.first_chunk && w.record.pos() < region.prev_end) {
            continue;
        }
        if (ctx.microc && (flag & kSplitExclude) == 0 && (task.first_chunk || w.record.pos() >= task.beg)) {
            ++cnt.records_primary;
        }
        if ((flag & kSplitExclude) != 0 || w.record.mapq() < kMinMappingQuality) {
            continue;
        }
        if (!w.record.has_tag("SA")) {
            continue;
        }
        if (!task.first_chunk && w.record.pos() < task.beg) {
            continue;
        }
        PrimaryAlignment primary;
        std::string_view sa;
        bool has_sa = false;
        primary_of(w, ctx, primary, sa, has_sa);
        read_segments(primary, sa, *ctx.chroms, w.segments, w.sa_scratch, w.cigar_scratch);
        ++cnt.reads_with_SA;
        const std::vector<Segment>& ps = w.segments;
        std::uint8_t read_joints = 0;
        std::uint64_t name_hash = 0;
        if (ctx.options->pair_count || ctx.microc) {
            name_hash = read_name_hash(w.record.qname_cstr());
        }
        if (ctx.microc) {
            read_joints = count_joints(ps);
            if (read_joints > 0) {
                out.reads.push_back(ReadJoints{name_hash, read_joints});
            }
        }
        for (std::size_t i = 0; i + 1 < ps.size(); ++i) {
            const Segment& a = ps[i];
            const Segment& b = ps[i + 1];
            if (a.query_length() < kMinPieceLength || b.query_length() < kMinPieceLength ||
                a.mapq < kMinMappingQuality || b.mapq < kMinMappingQuality) {
                ++cnt.junction_low_quality;
                continue;
            }
            if (ctx.poly_g_mask && (is_poly_gc(w.seq, a) || is_poly_gc(w.seq, b))) {
                ++cnt.junction_polyg;
                continue;
            }
            const std::int64_t cut = split_point(a.qe, b.qs);
            if (has_ligation_motif(*ctx.enzyme, w.seq, cut)) {
                ++cnt.junction_ligation_motif;
                continue;
            }
            Breakend be_a = leaving_breakend(a);
            Breakend be_b = entering_breakend(b);
            if (ctx.microc) {
                normalise_microhomology(w, ctx, a, b, be_a, be_b);
            }
            if (site.enabled() && site.near(ctx.chroms->name(be_a.chrom), be_a.pos) &&
                site.near(ctx.chroms->name(be_b.chrom), be_b.pos)) {
                ++cnt.junction_ref_site;
                continue;
            }
            if (be_a.chrom == be_b.chrom && std::abs(be_a.pos - be_b.pos) < 2) {
                ++cnt.junction_trivial;
                continue;
            }
            JunctionObservation observation{canonical_pair(be_a, be_b), molecule_ends(ps), b.qs - a.qe};
            if (ctx.options->pair_count) {
                observation.name_hash = name_hash;
            }
            if (ctx.library != nullptr) {
                // the piece a ends the read at be_a, the piece b continues it at be_b
                set_label(observation, be_a, piece_label(ctx, w.seq, a.qs, a.qe));
                if (observation.junction.first == be_a && observation.junction.second == be_b) {
                    observation.label2 = piece_label(ctx, w.seq, b.qs, b.qe);
                } else {
                    observation.label1 = piece_label(ctx, w.seq, b.qs, b.qe);
                }
            }
            if (ctx.options->annotation.uniqueness) {
                observation.mapq_min = static_cast<std::uint8_t>(std::min<std::int32_t>(255, std::min(a.mapq, b.mapq)));
                observation.xa_count = xa_alternatives(w.record);
                observation.dust3 = std::max(piece_dust3(w.seq, a), piece_dust3(w.seq, b));
            }
            out.observations.push_back(observation);
            if (ctx.microc) {
                MicrocExtra extra;
                extra.name_hash = name_hash;
                extra.own_chrom = primary.chrom;
                extra.own_pos = static_cast<std::int32_t>(primary.pos);
                extra.own_reverse = primary.reverse ? 1 : 0;
                extra.joints = read_joints;
                {
                    // 5' end of the read: the first piece of SEQ for a forward record, the last for a reverse one
                    const Segment& five = primary.reverse ? ps.back() : ps.front();
                    extra.start_chrom = five.chrom;
                    const bool forward_record = !primary.reverse;
                    extra.start_pos = static_cast<std::int32_t>(forward_record == five.same_strand ? five.rs : five.re);
                    extra.start_reverse = (forward_record ? !five.same_strand : five.same_strand) ? 1 : 0;
                }
                std::size_t slot = 0;
                for (std::size_t j = 0; j < ps.size() && slot < extra.other.size(); ++j) {
                    if (j != i && j != i + 1) {
                        extra.other[slot++] = piece_locus(ps[j]);
                    }
                }
                out.extras.push_back(extra);
            }
            ++cnt.junction_genomic;
        }
    }
}

// Second pass of --assay microc: the records of the molecules of the called junctions (the mates).
void run_mate_task(const Context& ctx, const Task& task, TaskOutput& out) {
    Worker& w = worker_for(ctx);
    const Region& region = ctx.regions[task.region];
    w.bam->fetch(region.tid, task.beg, task.end);
    while (w.bam->read(w.record)) {
        if ((w.record.flag() & kSplitExclude) != 0) {
            continue;
        }
        if (!task.first_chunk && w.record.pos() < task.beg) {
            continue;
        }
        const std::uint64_t hash = read_name_hash(w.record.qname_cstr());
        if (ctx.mate_names->find(hash) == ctx.mate_names->end()) {
            continue;
        }
        MateHit hit;
        hit.name_hash = hash;
        hit.chrom = ctx.chroms->id_of_tid(w.record.tid());
        hit.pos = static_cast<std::int32_t>(w.record.pos());
        hit.reverse = (w.record.flag() & 0x10) != 0 ? 1 : 0;
        hit.loci[0] = locus_id(hit.chrom, hit.pos);
        if (w.record.has_tag("SA")) {
            PrimaryAlignment primary;
            std::string_view sa;
            bool has_sa = false;
            primary_of(w, ctx, primary, sa, has_sa);
            read_segments(primary, sa, *ctx.chroms, w.segments, w.sa_scratch, w.cigar_scratch);
            hit.joints = count_joints(w.segments);
            std::size_t slot = 1;
            for (const Segment& s : w.segments) {
                const std::uint64_t locus = piece_locus(s);
                if (slot < hit.loci.size() &&
                    std::find(hit.loci.begin(), hit.loci.begin() + static_cast<std::ptrdiff_t>(slot), locus) ==
                        hit.loci.begin() + static_cast<std::ptrdiff_t>(slot)) {
                    hit.loci[slot++] = locus;
                }
            }
        }
        out.hits.push_back(hit);
    }
}

void run_clip_task(const Context& ctx, const Task& task, TaskOutput& out) {
    Worker& w = worker_for(ctx);
    const Region& region = ctx.regions[task.region];
    SiteTest site(*w.reference, *ctx.enzyme);
    const std::int64_t window = ctx.options->clip_window;
    const std::int32_t clip_id = ctx.chroms->clip_id();
    w.bam->fetch(region.tid, task.beg, task.end);
    Counters& cnt = out.counters;
    std::vector<std::pair<std::int32_t, std::int32_t>> covered;
    while (w.bam->read(w.record)) {
        const std::uint16_t flag = w.record.flag();
        if ((flag & kClipExclude) != 0 || w.record.mapq() < kMinMappingQuality) {
            continue;
        }
        if (!task.first_chunk && w.record.pos() < task.beg) {
            continue;
        }
        if (task.first_chunk && w.record.pos() < region.prev_end) {
            continue;
        }
        w.record.cigar_into(w.cigar);
        if (std::none_of(w.cigar.begin(), w.cigar.end(),
                         [](const CigarElement& e) { return e.op == 'S'; })) {
            continue;
        }
        const bool left_clip = w.cigar.front().op == 'S' && w.cigar.front().length >= kMinPieceLength;
        const bool right_clip = w.cigar.back().op == 'S' && w.cigar.back().length >= kMinPieceLength;
        if (!left_clip && !right_clip) {
            continue;
        }
        PrimaryAlignment primary;
        std::string_view sa;
        bool has_sa = false;
        primary_of(w, ctx, primary, sa, has_sa);
        const std::int64_t pos = primary.pos;
        const std::int64_t ref_length = cigar_extent(w.cigar).reference_length;
        const std::int32_t chrom = primary.chrom;
        const std::string& chrom_name = ctx.chroms->name(chrom);
        // query intervals of confident SA pieces (not the primary itself)
        covered.clear();
        if (!sa.empty()) {
            read_segments(primary, sa, *ctx.chroms, w.segments, w.sa_scratch, w.cigar_scratch);
            for (const Segment& s : w.segments) {
                if (s.mapq >= kMinMappingQuality && !(s.chrom == chrom && s.rs == pos)) {
                    covered.emplace_back(s.qs, s.qe);
                }
            }
        }
        const std::int64_t seq_length = static_cast<std::int64_t>(w.seq.size());
        for (int end = 0; end < 2; ++end) {
            const bool right = end == 1;
            if (right ? !right_clip : !left_clip) {
                continue;
            }
            const std::int64_t n = right ? w.cigar.back().length : w.cigar.front().length;
            const std::int64_t cut = right ? seq_length - n : n;
            const std::int64_t anchor = right ? pos + ref_length - 1 : pos;
            const std::int64_t qa = right ? cut : 0;
            const std::int64_t qb = right ? seq_length : cut;
            const bool explained = clip_explained(covered, qa, qb);
            if (explained) {
                continue;
            }
            if (has_ligation_motif(*ctx.enzyme, w.seq, cut)) {
                continue;
            }
            const std::string_view clip =
                right ? std::string_view(w.seq).substr(static_cast<std::size_t>(seq_length - n))
                      : std::string_view(w.seq).substr(0, static_cast<std::size_t>(n));
            const auto hit = w.realigner.realign(*w.reference, chrom_name, anchor, window, clip);
            if (!hit) {
                continue;
            }
            const BreakendPair pair = clip_breakends(chrom, anchor, right, *hit, clip.size());
            ++cnt.clip_realigned;
            if (site.enabled() && site.near(chrom_name, pair.first.pos) &&
                site.near(chrom_name, pair.second.pos)) {
                ++cnt.clip_ref_site;
                continue;
            }
            if (std::abs(pair.first.pos - pair.second.pos) < 2) {
                ++cnt.clip_trivial;
                continue;
            }
            JunctionObservation clip_observation{
                canonical_pair(pair.first, pair.second),
                DedupKey{chrom, pos + 1, clip_id, static_cast<std::int64_t>(flag & 16)}, 0};
            if (ctx.options->pair_count) {
                clip_observation.name_hash = read_name_hash(w.record.qname_cstr());
            }
            if (ctx.library != nullptr && clip.size() <= static_cast<std::size_t>(INT32_MAX)) {
                // the clipped bases are retained at the partner breakend, the anchor side is the read's own alignment
                const std::string clip_text(clip);
                set_label(clip_observation, pair.second, piece_label(ctx, clip_text, 0, static_cast<std::int32_t>(clip_text.size())));
            }
            out.observations.push_back(clip_observation);
            if (ctx.microc) {
                MicrocExtra extra;
                extra.name_hash = read_name_hash(w.record.qname_cstr());
                extra.own_chrom = chrom;
                extra.own_pos = static_cast<std::int32_t>(pos);
                extra.own_reverse = (flag & 16) != 0 ? 1 : 0;
                out.extras.push_back(extra);
            }
            ++cnt.junction_clip;
        }
    }
}


std::string format_number(const char* format, double value) {
    char buf[64];
    std::snprintf(buf, sizeof buf, format, value);
    return buf;
}

// Sequence mode: partner_class1, partner_element1, partner_reads1 and the same for the second breakend: the class
// and the name of the library record that most reads of the call have at the breakend ('.' and 0: none) and
// the number of reads. Appended before the region columns.
void append_sequence_columns(const Context& ctx, const std::vector<ElementInfo>& info, const LibraryIndex& library,
                             JunctionCallResult& result) {
    result.extra_values.resize(result.calls.size());
    for (const char* name : {"partner_class1", "partner_element1", "partner_reads1", "partner_class2",
                             "partner_element2", "partner_reads2"}) {
        result.extra_columns.emplace_back(name);
    }
    (void)ctx;
    for (std::size_t i = 0; i < result.calls.size(); ++i) {
        const JunctionCluster& c = result.calls[i];
        for (int side = 0; side < 2; ++side) {
            const std::int32_t label = side == 0 ? c.label1 : c.label2;
            const std::int32_t reads = side == 0 ? c.label1_reads : c.label2_reads;
            std::vector<std::string>& row = result.extra_values[i];
            if (label < 0) {
                row.insert(row.end(), {".", ".", "0"});
            } else {
                const std::string& cls = info[static_cast<std::size_t>(label)].cls;
                row.push_back(cls.empty() ? "." : cls);
                row.push_back(library.name(label));
                row.push_back(std::to_string(reads));
            }
        }
    }
}

// The columns in_region and in_problem_region (only when intervals or problem regions are given): 1 when a
// breakend of the call lies in one. Appended after every other extra column.
void append_region_columns(const Context& ctx, JunctionCallResult& result) {
    if (!ctx.search->regions && !ctx.search->problem) {
        return;
    }
    result.extra_values.resize(result.calls.size());
    if (ctx.search->regions) {
        result.extra_columns.emplace_back("in_region");
    }
    if (ctx.search->problem) {
        result.extra_columns.emplace_back("in_problem_region");
    }
    for (std::size_t i = 0; i < result.calls.size(); ++i) {
        const Breakend& a = result.calls[i].junction.first;
        const Breakend& b = result.calls[i].junction.second;
        if (ctx.search->regions) {
            result.extra_values[i].emplace_back(call_in_region(ctx, a, b) ? "1" : "0");
        }
        if (ctx.search->problem) {
            result.extra_values[i].emplace_back(call_in_problem(ctx, a, b) ? "1" : "0");
        }
    }
}

// The part of the run that follows the read scan in --assay microc: exact recurrence
// test, second pass over the mates of the reported calls, library summary.
void run_microc_assay(const JunctionCallOptions& options, Context& ctx, const BamReader& header,
                      const std::vector<JunctionObservation>& observations,
                      const std::vector<MicrocExtra>& extras, std::vector<ReadJoints>& reads,
                      JunctionCallResult& result) {
    MicrocOptions mo;
    std::unique_ptr<CoolFile> cool;
    std::vector<std::int64_t> chrom_first_bin;  // by cool chromosome index
    std::unordered_map<std::string, std::size_t> cool_chrom;
    std::int64_t bin_size = 0;
    double total_contacts = 0;
    if (!options.matrix.empty()) {
        cool = std::make_unique<CoolFile>(options.matrix);
        const json::Value* bs = cool->info_value("bin-size");
        const json::Value* sum = cool->info_value("sum");
        if (bs == nullptr || !bs->is_number() || sum == nullptr || !sum->is_number()) {
            throw std::runtime_error("--matrix: the cooler has no bin-size or sum attribute (needs a fixed bin size cooler)");
        }
        bin_size = bs->as_int();
        total_contacts = sum->as_double();
        std::int64_t first = 0;
        for (std::size_t i = 0; i < cool->chrom_names().size(); ++i) {
            chrom_first_bin.push_back(first);
            cool_chrom[cool->chrom_names()[i]] = i;
            first += (cool->chrom_lengths()[i] + bin_size - 1) / bin_size;
        }
    }
    mo.min_exact = options.min_exact_molecules;
    mo.fdr = options.assay_fdr;
    mo.window = options.null_window;
    mo.heldout = options.null_heldout;
    mo.keep_ligation = options.keep_ligation;
    mo.min_support = options.min_support;
    mo.cluster_distance = options.cluster_distance;
    if (ctx.search->min_support > 0) {
        mo.lower = [&ctx](std::int32_t threshold, const Breakend& a, const Breakend& b) { return lowered_for(ctx, threshold, a, b); };
    }
    if (cool) {
        const double rate = static_cast<double>(observations.size()) / std::max(1.0, total_contacts);
        const double area = std::pow(static_cast<double>(mo.window) / static_cast<double>(bin_size), 2.0);
        mo.density = [&](std::int32_t c1, std::int32_t p1, std::int32_t c2, std::int32_t p2) -> double {
            const auto i1 = cool_chrom.find(ctx.chroms->name(c1));
            const auto i2 = cool_chrom.find(ctx.chroms->name(c2));
            if (i1 == cool_chrom.end() || i2 == cool_chrom.end()) {
                return 0.0;
            }
            const std::int64_t b1 = chrom_first_bin[i1->second] + p1 / bin_size;
            const std::int64_t b2 = chrom_first_bin[i2->second] + p2 / bin_size;
            const std::int64_t lo = std::min(b1, b2);
            const std::int64_t hi = std::max(b1, b2);
            double count = 0;
            cool->for_each_pixel_chunk(lo, lo + 1, hi, hi + 1, [&](const PixelChunk& chunk) {
                for (double v : chunk.count) {
                    count += v;
                }
            });
            return rate * count * area;
        };
    }
    MicrocStage1 stage = microc_stage1(observations, extras, mo);

    // second pass: the records of the molecules of the reported calls (their mates), over the whole BAM
    const std::vector<std::uint64_t> names = microc_mate_names(stage, extras, mo);
    if (!names.empty()) {
        const std::unordered_set<std::uint64_t> name_set(names.begin(), names.end());
        ctx.mate_names = &name_set;
        ctx.regions.clear();
        for (std::size_t tid = 0; tid < header.references().size(); ++tid) {
            ctx.regions.push_back(Region{static_cast<std::int32_t>(tid), 0, header.lengths()[tid]});
        }
        std::vector<Task> tasks;
        const std::int64_t chunk = std::max<std::int64_t>(1, options.chunk_bp);
        for (std::size_t r = 0; r < ctx.regions.size(); ++r) {
            bool first = true;
            std::int64_t beg = ctx.regions[r].beg;
            do {
                const std::int64_t end = std::min(ctx.regions[r].end, beg + chunk);
                tasks.push_back(Task{r, beg, end, first, false});
                first = false;
                beg = end;
            } while (beg < ctx.regions[r].end);
        }
        std::vector<TaskOutput> outputs(tasks.size());
        parallel_for(tasks.size(), std::max(1U, options.threads),
                     [&](std::size_t i) { run_mate_task(ctx, tasks[i], outputs[i]); });
        std::vector<MateHit> hits;
        for (TaskOutput& o : outputs) {
            hits.insert(hits.end(), o.hits.begin(), o.hits.end());
            std::vector<MateHit>().swap(o.hits);
        }
        std::sort(hits.begin(), hits.end(), [](const MateHit& a, const MateHit& b) {
            return std::tie(a.name_hash, a.chrom, a.pos, a.reverse) < std::tie(b.name_hash, b.chrom, b.pos, b.reverse);
        });
        microc_stage2(stage, observations, extras, hits, mo);
        ctx.mate_names = nullptr;
    }

    // library level multi-joint rate outside the genomic calls
    std::vector<std::uint64_t> excluded;
    std::int64_t n_genomic = 0, n_uncertain = 0, n_ligation = 0;
    for (const MicrocCall& c : stage.calls) {
        if (c.klass == AssayClass::Genomic) {
            ++n_genomic;
            for (std::uint32_t i : c.point_members) {
                excluded.push_back(extras[i].name_hash);
            }
        } else if (c.klass == AssayClass::Uncertain) {
            ++n_uncertain;
        } else {
            ++n_ligation;
        }
    }
    std::sort(excluded.begin(), excluded.end());
    excluded.erase(std::unique(excluded.begin(), excluded.end()), excluded.end());
    const MultiJointRate rate = multi_joint_rate(std::move(reads), excluded);

    result.counters["assay_clusters"] = stage.clusters;
    result.counters["assay_points"] = stage.points;
    result.counters["assay_tested"] = stage.exact2_clusters;
    result.counters["assay_genomic"] = n_genomic;
    result.counters["assay_uncertain"] = n_uncertain;
    result.counters["split_pairs"] = rate.split_pairs;
    result.counters["multi_joint_pairs"] = rate.multi_pairs;
    for (auto it = result.counters.begin(); it != result.counters.end();) {
        it = it->second == 0 ? result.counters.erase(it) : std::next(it);
    }

    std::vector<const MicrocCall*> reported;
    for (const MicrocCall& c : stage.calls) {
        if (c.cluster.support_dedup >= lowered_for(ctx, options.min_support, c.cluster.junction.first, c.cluster.junction.second) &&
            (c.klass != AssayClass::Ligation || options.keep_ligation)) {
            if (ctx.search->restrict && !call_in_region(ctx, c.cluster.junction.first, c.cluster.junction.second)) {
                continue;
            }
            if (ctx.search->drop_problem && call_in_problem(ctx, c.cluster.junction.first, c.cluster.junction.second)) {
                continue;
            }
            reported.push_back(&c);
            result.calls.push_back(c.cluster);
        }
    }
    result.clusters = static_cast<std::size_t>(stage.clusters);
    if (options.annotation.any()) {
        const JunctionAnnotator annotator(options.annotation);
        result.extra_columns = annotator.columns();
        for (const JunctionCluster& c : result.calls) {
            CallView view;
            view.chrom1 = result.chroms->name(c.junction.first.chrom);
            view.chrom2 = result.chroms->name(c.junction.second.chrom);
            view.pos1 = c.junction.first.pos;
            view.pos2 = c.junction.second.pos;
            view.side1 = c.junction.first.side;
            view.side2 = c.junction.second.side;
            view.support = c.support_dedup;
            view.support_reads = c.support_reads;
            if (ctx.search->min_support > 0 && options.annotation.rescue_support > 0) {
                view.rescue_support = lowered_for(ctx, options.annotation.rescue_support, c.junction.first, c.junction.second);
            }
            view.has_uniqueness = false;
            view.has_anchor_evidence = false;
            result.extra_values.push_back(annotator.annotate(view));
        }
    }
    for (const char* name : {"exact_molecules", "position_spread", "partner_loci", "multi_joint_molecules",
                             "ligation_expected", "p_recurrence", "q_recurrence", "assay_class", "cluster_molecules"}) {
        result.extra_columns.emplace_back(name);
    }
    result.extra_values.resize(reported.size());
    for (std::size_t i = 0; i < reported.size(); ++i) {
        const MicrocCall& c = *reported[i];
        std::vector<std::string>& row = result.extra_values[i];
        row.push_back(std::to_string(c.exact_molecules));
        row.push_back(format_number("%.1f", c.position_spread));
        row.push_back(std::to_string(c.partner_loci));
        row.push_back(std::to_string(c.multi_joint_molecules));
        row.push_back(format_number("%.4g", c.expected));
        row.push_back(format_number("%.4g", c.p));
        row.push_back(format_number("%.4g", c.q));
        row.push_back(assay_class_name(c.klass));
        row.push_back(std::to_string(c.cluster_molecules));
    }

    append_region_columns(ctx, result);
    result.null_curve_text = format_null_curve(stage.null_curve);
    const auto ratio = [](std::int64_t a, std::int64_t b) { return b > 0 ? static_cast<double>(a) / static_cast<double>(b) : 0.0; };
    std::string& text = result.summary_text;
    text += "assay=microc\n";
    text += "primary_records=" + std::to_string(result.counters.count("records_primary") ? result.counters["records_primary"] : 0) + "\n";
    text += "junction_observations=" + std::to_string(observations.size()) + "\n";
    text += "clusters=" + std::to_string(stage.clusters) + "\n";
    text += "exact_positions=" + std::to_string(stage.points) + "\n";
    text += "tested_clusters_exact2=" + std::to_string(stage.exact2_clusters) + "\n";
    text += "calls_genomic=" + std::to_string(n_genomic) + "\n";
    text += "calls_uncertain=" + std::to_string(n_uncertain) + "\n";
    text += "calls_ligation_retained=" + std::to_string(n_ligation) + "\n";
    text += "split_pairs=" + std::to_string(rate.split_pairs) + "\n";
    text += "multi_joint_pairs=" + std::to_string(rate.multi_pairs) + "\n";
    text += "multi_joint_rate_of_split_pairs=" + format_number("%.6g", ratio(rate.multi_pairs, rate.split_pairs)) + "\n";
    text += "split_pairs_outside_calls=" + std::to_string(rate.split_pairs_outside) + "\n";
    text += "multi_joint_pairs_outside_calls=" + std::to_string(rate.multi_pairs_outside) + "\n";
    text += "multi_joint_rate_outside_calls=" + format_number("%.6g", ratio(rate.multi_pairs_outside, rate.split_pairs_outside)) + "\n";
}

}  // namespace

JunctionCallResult call_junctions(const JunctionCallOptions& options) {
    if (options.assay != "hic" && options.assay != "microc") {
        throw std::runtime_error("unknown assay '" + options.assay + "' (hic or microc)");
    }
    const bool microc = options.assay == "microc";
    // Micro-C and Omni-C have no restriction site: both ligation tests are off.
    const Enzyme& enzyme = enzyme_by_name(microc ? std::string("none") : options.enzyme);
    BamReader header(options.bam);
    header.load_index();
    JunctionCallResult result;
    result.chroms = std::make_shared<ChromTable>(header.references());
    Context ctx;
    ctx.options = &options;
    ctx.enzyme = &enzyme;
    ctx.chroms = result.chroms.get();
    ctx.run_id = ++g_run_counter;
    ctx.microc = microc;
    if (options.poly_g_mask != "auto" && options.poly_g_mask != "on" && options.poly_g_mask != "off") {
        throw std::runtime_error("unknown polyG mask '" + options.poly_g_mask + "' (auto, on or off)");
    }
    ctx.poly_g_mask = options.poly_g_mask == "on" || (options.poly_g_mask == "auto" && microc);
    RegionSearch search;
    search.select(options.selection, options.regions_mode, options.region_min_support, options.drop_problem_regions,
                  !options.regions.empty(), header.references(), header.lengths());
    ctx.search = &search;
    result.messages = search.selected.messages;

    // Sequence mode: the library of the pieces.
    std::unique_ptr<LibraryIndex> library;
    std::vector<ElementInfo> element_info;
    if (!options.libraries.empty() || !search.selected.sequences.empty() || !search.selected.classification.empty()) {
        if (microc) {
            throw std::runtime_error("--library, --classify and sequence resources are not available with --assay microc");
        }
        std::vector<LibraryRecord> records;
        for (const std::string& path : options.libraries) {
            for (LibraryRecord& record : read_library_fasta(path)) {
                records.push_back(std::move(record));
            }
        }
        for (const std::vector<LibraryRecord>* more : {&search.selected.sequences, &search.selected.classification}) {
            for (const LibraryRecord& record : *more) {
                records.push_back(record);
            }
        }
        library = std::make_unique<LibraryIndex>(options.kmer);
        element_info = add_records(*library, records, search.selected.species);
        library->finish();
        if (library->elements() == 0) {
            throw std::runtime_error("the library has no sequence");
        }
        ctx.library = library.get();
        ctx.min_kmer_hits = options.min_kmer_hits;
    }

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
    if (options.clip_window > 0) {
        // the prototype reads the whole chromosome of the reference first, so a
        // chromosome missing from the FASTA is an error even without clips
        ReferenceFasta reference(options.reference);
        for (const Region& region : ctx.regions) {
            const std::string& name = header.references()[static_cast<std::size_t>(region.tid)];
            if (!reference.has(name)) {
                throw std::runtime_error("reference sequence '" + name + "' is not in " + options.reference);
            }
        }
    }

    // Tasks in output order: per region the split read chunks, then the clip chunks.
    std::vector<Task> tasks;
    const std::int64_t chunk = std::max<std::int64_t>(1, options.chunk_bp);
    for (std::size_t r = 0; r < ctx.regions.size(); ++r) {
        const Region& region = ctx.regions[r];
        for (int pass = 0; pass < (options.clip_window > 0 ? 2 : 1); ++pass) {
            bool first = true;
            std::int64_t beg = region.beg;
            do {
                const std::int64_t end = std::min(region.end, beg + chunk);
                tasks.push_back(Task{r, beg, end, first, pass == 1});
                first = false;
                beg = end;
            } while (beg < region.end);
        }
    }

    std::vector<TaskOutput> outputs(tasks.size());
    parallel_for(tasks.size(), std::max(1U, options.threads), [&](std::size_t i) {
        if (tasks[i].clip_pass) {
            run_clip_task(ctx, tasks[i], outputs[i]);
        } else {
            run_split_task(ctx, tasks[i], outputs[i]);
        }
    });

    Counters total;
    std::vector<JunctionObservation> observations;
    std::vector<MicrocExtra> extras;
    std::vector<ReadJoints> reads;
    for (TaskOutput& o : outputs) {
        const Counters& c = o.counters;
        total.records_primary += c.records_primary;
        total.reads_with_SA += c.reads_with_SA;
        total.junction_low_quality += c.junction_low_quality;
        total.junction_ligation_motif += c.junction_ligation_motif;
        total.junction_ref_site += c.junction_ref_site;
        total.junction_trivial += c.junction_trivial;
        total.junction_genomic += c.junction_genomic;
        total.clip_realigned += c.clip_realigned;
        total.clip_ref_site += c.clip_ref_site;
        total.clip_trivial += c.clip_trivial;
        total.junction_clip += c.junction_clip;
        total.junction_polyg += c.junction_polyg;
        observations.insert(observations.end(), o.observations.begin(), o.observations.end());
        std::vector<JunctionObservation>().swap(o.observations);
        extras.insert(extras.end(), o.extras.begin(), o.extras.end());
        std::vector<MicrocExtra>().swap(o.extras);
        reads.insert(reads.end(), o.reads.begin(), o.reads.end());
        std::vector<ReadJoints>().swap(o.reads);
    }
    const std::pair<const char*, std::int64_t> named[] = {
        {"reads_with_SA", total.reads_with_SA},
        {"junction_low_quality", total.junction_low_quality},
        {"junction_ligation_motif", total.junction_ligation_motif},
        {"junction_ref_site", total.junction_ref_site},
        {"junction_trivial", total.junction_trivial},
        {"junction_genomic", total.junction_genomic},
        {"clip_realigned", total.clip_realigned},
        {"clip_ref_site", total.clip_ref_site},
        {"clip_trivial", total.clip_trivial},
        {"junction_clip", total.junction_clip},
        {"junction_polyg", total.junction_polyg},
        {"records_primary", total.records_primary},
    };
    for (const auto& [name, value] : named) {
        if (value != 0) {
            result.counters[name] = value;
        }
    }

    if (microc) {
        run_microc_assay(options, ctx, header, observations, extras, reads, result);
        Worker& caller = thread_worker();
        caller.bam.reset();
        caller.reference.reset();
        caller.run_id = 0;
        return result;
    }

    std::vector<JunctionCluster> clusters = cluster_junctions(observations, options.cluster_distance, options.annotation.unique_mapq);
    count_partners(clusters);
    result.clusters = clusters.size();
    for (const JunctionCluster& c : clusters) {
        if (c.support_dedup >= lowered_for(ctx, options.min_support, c.junction.first, c.junction.second)) {
            if (search.restrict && !call_in_region(ctx, c.junction.first, c.junction.second)) {
                continue;
            }
            if (search.drop_problem && call_in_problem(ctx, c.junction.first, c.junction.second)) {
                continue;
            }
            result.calls.push_back(c);
        }
    }
    std::stable_sort(result.calls.begin(), result.calls.end(),
                     [](const JunctionCluster& a, const JunctionCluster& b) {
                         return a.support_dedup > b.support_dedup;
                     });
    if (options.annotation.any()) {
        const JunctionAnnotator annotator(options.annotation);
        result.extra_columns = annotator.columns();
        for (const JunctionCluster& c : result.calls) {
            CallView view;
            view.chrom1 = result.chroms->name(c.junction.first.chrom);
            view.chrom2 = result.chroms->name(c.junction.second.chrom);
            view.pos1 = c.junction.first.pos;
            view.pos2 = c.junction.second.pos;
            view.side1 = c.junction.first.side;
            view.side2 = c.junction.second.side;
            view.support = c.support_dedup;
            view.support_reads = c.support_reads;
            if (ctx.search->min_support > 0 && options.annotation.rescue_support > 0) {
                view.rescue_support = lowered_for(ctx, options.annotation.rescue_support, c.junction.first, c.junction.second);
            }
            view.has_uniqueness = options.annotation.uniqueness;
            view.has_anchor_evidence = options.annotation.uniqueness;
            view.mapq_best = c.mapq_best;
            view.xa_reads = c.xa_reads;
            view.unique_reads = c.unique_reads;
            view.dust3_sum = c.dust3_sum;
            result.extra_values.push_back(annotator.annotate(view));
        }
    }
    if (library) {
        append_sequence_columns(ctx, element_info, *library, result);
    }
    append_region_columns(ctx, result);
    // The calling thread took part in the work and keeps a thread_local worker;
    // drop its file handles now that the run is over.
    Worker& caller = thread_worker();
    caller.bam.reset();
    caller.reference.reset();
    caller.run_id = 0;
    return result;
}

std::string format_junction_table(const JunctionCallResult& result) {
    std::string out = "#";
    bool first = true;
    for (const auto& [name, value] : result.counters) {
        if (!first) {
            out += ' ';
        }
        first = false;
        out += name + "=" + std::to_string(value);
    }
    out += "\nchrom1\tpos1\tside1\tchrom2\tpos2\tside2\ttype\tsupport_dedup\tsupport_reads\tgap\t"
           "partners1\tpartners2";
    for (const std::string& name : result.extra_columns) {
        out += '\t' + name;
    }
    out += '\n';
    std::size_t row = 0;
    for (const JunctionCluster& c : result.calls) {
        out += result.chroms->name(c.junction.first.chrom) + '\t' + std::to_string(c.junction.first.pos) +
               '\t' + c.junction.first.side + '\t' + result.chroms->name(c.junction.second.chrom) + '\t' +
               std::to_string(c.junction.second.pos) + '\t' + c.junction.second.side + '\t' +
               junction_type_name(classify(c.junction)) + '\t' + std::to_string(c.support_dedup) + '\t' +
               std::to_string(c.support_reads) + '\t' + std::to_string(c.gap) + '\t' +
               std::to_string(c.partners_first) + '\t' + std::to_string(c.partners_second);
        if (row < result.extra_values.size()) {
            for (const std::string& value : result.extra_values[row]) {
                out += '\t' + value;
            }
        }
        out += '\n';
        ++row;
    }
    return out;
}

}  // namespace hicx::sv
