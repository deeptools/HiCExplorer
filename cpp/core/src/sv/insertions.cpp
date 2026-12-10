#include "hicx/sv/insertions.hpp"

#include <algorithm>
#include <array>
#include <atomic>
#include <cstdio>
#include <iterator>
#include <memory>
#include <optional>
#include <stdexcept>
#include <string_view>
#include <tuple>
#include <unordered_map>

#include "hicx/bam_file.hpp"
#include "hicx/fasta_reader.hpp"
#include "hicx/parallel.hpp"
#include "hicx/sv/alignment.hpp"
#include "hicx/sv/chrom_table.hpp"
#include "hicx/sv/clip_realign.hpp"
#include "hicx/sv/consensus.hpp"
#include "hicx/sv/enzyme.hpp"
#include "hicx/sv/junction.hpp"
#include "hicx/sv/library_index.hpp"
#include "hicx/sv/reference.hpp"
#include "hicx/sv/text_search.hpp"
#include "hicx/sv/walk_evidence.hpp"

namespace hicx::sv {
namespace {

constexpr std::uint16_t kNotPrimary = 0x900;
constexpr std::uint16_t kUnmapped = 0x4;
constexpr std::uint16_t kDuplicate = 0x400;
constexpr std::int32_t kCoverageBin = 500;
constexpr std::int64_t kLigationWindow = 25;
constexpr int kConsensusMinOverlap = 20;
constexpr double kConsensusMinIdentity = 0.9;

// Where the read is placed relative to the reference.
enum class Kind : std::uint8_t { Unmapped = 0, Multimap = 1, HitMapped = 2 };

struct UnplacedRead {
    std::string name;
    std::string seq;  // as stored in the BAM (reference orientation of a mapped read)
    std::int32_t tid = -1;
    std::int32_t pos = -1;
    std::uint16_t flag = 0;
    std::uint8_t mapq = 0;
    Kind kind = Kind::Unmapped;
    std::int32_t element = -1;  // best library sequence, -1 without a hit
};

struct ClipEvidence {
    std::int32_t chrom = -1;  // ChromTable id
    std::int32_t pos = 0;     // breakend position (0-based)
    char side = 'L';          // L: the clip follows pos; R: the clip precedes pos
    DedupKey dedup;
    std::string seq;          // clipped bases in reference orientation
    std::int32_t element = -1;
    std::int64_t molecule = -1;  // walk evidence: molecule_id
    std::uint8_t walk = 0;       // 0: soft clip, 1: walk, full span, 2: walk, partial
};

struct HitRow {
    std::string name;
    std::int32_t tid;
    std::int32_t pos;
    std::uint16_t flag;
    std::uint8_t mapq;
    LibraryHit hit;
};

struct LibraryClip {
    std::int32_t tid;
    std::int64_t pos1;
    bool right;
};

struct AnchorEvidence {
    std::uint32_t unplaced = 0;
    std::int32_t chrom = -1;
    std::int32_t tid = -1;
    std::int32_t pos5 = 0;  // 5' end of the anchor read (0-based)
    std::int64_t pos1 = 0;  // SAM position
    bool reverse = false;
};

struct Region {
    std::int32_t tid;
    std::int64_t beg;
    std::int64_t end;
    std::int64_t prev_end = -1;  // end of the previous interval of a region set on the same reference: a read that starts before it was seen there
};

struct Task {
    std::int64_t region;  // -1: the unmapped tail
    std::int64_t beg;
    std::int64_t end;
    bool first_chunk;
};

struct PassOne {
    std::int64_t records = 0;
    std::int64_t hit_reads = 0;
    std::int64_t unmapped = 0;
    std::int64_t multimap_unplaced = 0;
    std::int64_t clip_candidates = 0;
    std::int64_t clip_ambiguous = 0;
    std::int64_t clip_explained = 0;
    std::int64_t clip_ligation = 0;
    std::int64_t clip_realigned = 0;
    std::int64_t clip_unplaced = 0;
    std::int64_t clip_flank_in_library = 0;
    std::vector<UnplacedRead> unplaced;
    std::vector<ClipEvidence> clips;
    std::vector<HitRow> hits;
    std::vector<LibraryClip> library_clips;
    std::map<std::int32_t, std::array<std::int64_t, 2>> element_reads;  // reads, unmapped reads
    std::map<std::pair<std::int32_t, std::int32_t>, std::int64_t> coverage;
};

struct Context {
    const InsertionOptions* options;
    const Enzyme* enzyme;
    const ChromTable* chroms;
    const LibraryIndex* library;  // null without libraries
    std::vector<Region> regions;
    std::vector<std::string> names;  // BAM references by tid
    const std::unordered_map<std::string_view, std::array<std::int32_t, 2>>* by_name = nullptr;  // pass two
    const std::vector<UnplacedRead>* unplaced = nullptr;
    std::uint64_t run_id = 0;
};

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

Worker& worker_for(const Context& ctx, bool need_reference) {
    Worker& worker = thread_worker();
    if (worker.run_id != ctx.run_id) {
        worker.bam.reset();
        worker.reference.reset();
        worker.bam = std::make_unique<BamReader>(ctx.options->bam);
        worker.bam->load_index();
        worker.realigner.reset();
        worker.run_id = ctx.run_id;
    }
    if (need_reference && !worker.reference) {
        worker.reference = std::make_unique<ReferenceFasta>(ctx.options->reference);
    }
    return worker;
}

// The clip evidence (ii) of a mapped read: both clips are tested.
void clip_evidence(Worker& w, const Context& ctx, PassOne& out) {
    const InsertionOptions& o = *ctx.options;
    const BamRecord& r = w.record;
    if (r.has_tag("XA")) {
        ++out.clip_ambiguous;  // alternative hits: the read is not placed uniquely
        return;
    }
    const std::int64_t min_clip = o.min_clip;
    const bool left_clip = w.cigar.front().op == 'S' && w.cigar.front().length >= min_clip;
    const bool right_clip = w.cigar.back().op == 'S' && w.cigar.back().length >= min_clip;
    if (!left_clip && !right_clip) {
        return;
    }
    const std::int32_t chrom = ctx.chroms->id_of_tid(r.tid());
    const std::string& chrom_name = ctx.names[static_cast<std::size_t>(r.tid())];
    const std::int64_t pos = r.pos();
    const std::int64_t ref_length = cigar_extent(w.cigar).reference_length;
    const bool reverse = (r.flag() & 0x10) != 0;
    const std::int64_t seq_length = static_cast<std::int64_t>(w.seq.size());
    // query intervals of confident SA pieces (not the primary itself)
    // An SA piece of any quality places the clip somewhere (a repeat copy if its MAPQ is low), so it
    // is not a sequence that is absent from the reference; a clip with a library hit is exempt.
    std::vector<std::pair<std::int32_t, std::int32_t>> covered;
    const char* sa_text = r.tag_z("SA");
    if (sa_text != nullptr && *sa_text != '\0') {
        PrimaryAlignment primary;
        primary.chrom = chrom;
        primary.pos = pos;
        primary.reverse = reverse;
        primary.mapq = r.mapq();
        primary.seq_length = static_cast<std::int32_t>(seq_length);
        primary.cigar = &w.cigar;
        read_segments(primary, std::string_view(sa_text), *ctx.chroms, w.segments, w.sa_scratch, w.cigar_scratch);
        for (const Segment& s : w.segments) {
            if (!(s.chrom == chrom && s.rs == pos)) {
                covered.emplace_back(s.qs, s.qe);
            }
        }
    }
    Segment self;
    self.chrom = chrom;
    self.rs = pos;
    self.re = pos + ref_length;
    self.same_strand = !reverse;
    const DedupKey dedup = molecule_ends({self});
    for (int end = 0; end < 2; ++end) {
        const bool right = end == 1;
        if (right ? !right_clip : !left_clip) {
            continue;
        }
        ++out.clip_candidates;
        const std::int64_t n = right ? w.cigar.back().length : w.cigar.front().length;
        const std::int64_t cut = right ? seq_length - n : n;
        const std::int64_t anchor = right ? pos + ref_length - 1 : pos;
        const std::string_view clip = right ? std::string_view(w.seq).substr(static_cast<std::size_t>(cut))
                                            : std::string_view(w.seq).substr(0, static_cast<std::size_t>(n));
        // A clip with a library hit is placed by its element copies in the reference, so the SA
        // pieces and the local search say nothing against it.
        std::optional<LibraryHit> hit;
        if (ctx.library != nullptr && n >= ctx.library->k()) {
            hit = ctx.library->search(clip, o.min_kmer_hits);
        }
        if (!hit && clip_explained(covered, right ? cut : 0, right ? seq_length : cut)) {
            ++out.clip_explained;
            continue;
        }
        // The aligner extends the genomic part across the first bases of a ligation partner by chance,
        // so the ligation motif is looked for in a wider window than the +-10 bp of the junction callers.
        if (contains_motif(python_slice(w.seq, std::max<std::int64_t>(0, cut - kLigationWindow), cut + kLigationWindow), ctx.enzyme->ligation)) {
            ++out.clip_ligation;
            continue;
        }
        if (!hit && o.clip_window > 0) {
            if (w.realigner.realign(*w.reference, chrom_name, anchor, o.clip_window, clip)) {
                ++out.clip_realigned;
                continue;
            }
        }
        // The aligned part of the read lies in a copy of a library sequence (a repeat copy of the
        // reference whose length differs, e.g. the poly-A tail): the clip is not an insertion.
        if (ctx.library != nullptr) {
            const std::int64_t a_begin = right ? (w.cigar.front().op == 'S' ? w.cigar.front().length : 0) : n;
            const std::int64_t a_end = right ? cut : seq_length - (w.cigar.back().op == 'S' ? w.cigar.back().length : 0);
            if (a_end - a_begin >= ctx.library->k() &&
                ctx.library->search(std::string_view(w.seq).substr(static_cast<std::size_t>(a_begin),
                                                                   static_cast<std::size_t>(a_end - a_begin)),
                                    o.min_kmer_hits)) {
                ++out.clip_flank_in_library;
                continue;
            }
        }
        ++out.clip_unplaced;
        ClipEvidence e;
        e.chrom = chrom;
        e.pos = static_cast<std::int32_t>(anchor);
        e.side = right ? 'L' : 'R';
        e.dedup = dedup;
        e.seq = std::string(clip);
        e.element = hit ? hit->element : -1;
        out.clips.push_back(std::move(e));
    }
}

void library_clip_rows(const Worker& w, const InsertionOptions& o, PassOne& out) {
    const BamRecord& r = w.record;
    if ((r.flag() & 0x904) != 0 || r.mapq() < 30 || w.cigar.empty()) {
        return;
    }
    std::int64_t reference_length = 0;
    for (const CigarElement& e : w.cigar) {
        if (e.op == 'M' || e.op == 'D' || e.op == 'N') {
            reference_length += e.length;
        }
    }
    if (w.cigar.front().op == 'S' && w.cigar.front().length >= static_cast<std::uint32_t>(o.library_clip_min)) {
        out.library_clips.push_back(LibraryClip{r.tid(), static_cast<std::int64_t>(r.pos()) + 1, false});
    }
    if (w.cigar.back().op == 'S' && w.cigar.back().length >= static_cast<std::uint32_t>(o.library_clip_min)) {
        out.library_clips.push_back(
            LibraryClip{r.tid(), static_cast<std::int64_t>(r.pos()) + reference_length, true});
    }
}

void run_pass_one(const Context& ctx, const Task& task, PassOne& out) {
    const InsertionOptions& o = *ctx.options;
    Worker& w = worker_for(ctx, o.clip_window > 0);
    if (task.region < 0) {
        w.bam->fetch_unmapped();
    } else {
        const Region& region = ctx.regions[static_cast<std::size_t>(task.region)];
        w.bam->fetch(region.tid, task.beg, task.end);
    }
    const std::int64_t seen_before = task.region >= 0 ? ctx.regions[static_cast<std::size_t>(task.region)].prev_end : -1;
    while (w.bam->read(w.record)) {
        const BamRecord& r = w.record;
        const std::uint16_t flag = r.flag();
        if ((flag & kNotPrimary) != 0) {
            continue;
        }
        if (task.region >= 0 && !task.first_chunk && r.pos() < task.beg) {
            continue;
        }
        if (task.first_chunk && r.pos() < seen_before) {
            continue;
        }
        ++out.records;
        const bool unmapped = (flag & kUnmapped) != 0;
        r.sequence_into(w.seq);
        std::optional<LibraryHit> hit;
        if (ctx.library != nullptr && !w.seq.empty()) {
            hit = ctx.library->search(w.seq, o.min_kmer_hits);
        }
        if (hit) {
            ++out.hit_reads;
            auto& counts = out.element_reads[hit->element];
            ++counts[0];
            counts[1] += unmapped ? 1 : 0;
            ++out.coverage[{hit->element, hit->start / kCoverageBin}];
            if (o.detail_tables) {
                out.hits.push_back(HitRow{r.qname(), r.tid(), r.pos(), flag, r.mapq(), *hit});
            }
        }
        bool keep = false;
        Kind kind = Kind::Unmapped;
        if (unmapped) {
            keep = true;
            ++out.unmapped;
        } else if (hit && o.anchor_all_hits) {
            keep = true;
            kind = Kind::HitMapped;
        } else if (hit && o.multimap_unplaced && r.mapq() == 0 && !r.has_tag("XA")) {
            keep = true;
            kind = Kind::Multimap;
            ++out.multimap_unplaced;
        }
        if (keep) {
            UnplacedRead u;
            u.name = r.qname();
            u.seq = w.seq;
            u.tid = r.tid();
            u.pos = r.pos();
            u.flag = flag;
            u.mapq = r.mapq();
            u.kind = kind;
            u.element = hit ? hit->element : -1;
            out.unplaced.push_back(std::move(u));
        }
        if (unmapped) {
            continue;
        }
        r.cigar_into(w.cigar);
        if (w.cigar.empty()) {
            continue;
        }
        if (hit && o.detail_tables) {
            library_clip_rows(w, o, out);
        }
        if ((flag & kDuplicate) != 0 || r.mapq() < o.min_mapq ||
            std::none_of(w.cigar.begin(), w.cigar.end(), [](const CigarElement& e) { return e.op == 'S'; })) {
            continue;
        }
        clip_evidence(w, ctx, out);
    }
}

void run_pass_two(const Context& ctx, const Task& task, std::vector<AnchorEvidence>& out) {
    const InsertionOptions& o = *ctx.options;
    Worker& w = worker_for(ctx, false);
    const Region& region = ctx.regions[static_cast<std::size_t>(task.region)];
    w.bam->fetch(region.tid, task.beg, task.end);
    while (w.bam->read(w.record)) {
        const BamRecord& r = w.record;
        const std::uint16_t flag = r.flag();
        if ((flag & 0x904) != 0 || r.mapq() < o.anchor_mapq) {
            continue;
        }
        if (!task.first_chunk && r.pos() < task.beg) {
            continue;
        }
        if (task.first_chunk && r.pos() < region.prev_end) {
            continue;
        }
        const auto found = ctx.by_name->find(std::string_view(r.qname_cstr()));
        if (found == ctx.by_name->end()) {
            continue;
        }
        const bool reverse = (flag & 0x10) != 0;
        for (const std::int32_t u : found->second) {
            if (u < 0) {
                continue;
            }
            const UnplacedRead& read = (*ctx.unplaced)[static_cast<std::size_t>(u)];
            if (read.kind == Kind::HitMapped && read.tid == r.tid() && read.pos == r.pos() &&
                (read.flag & 0x10) == (flag & 0x10)) {
                continue;  // the record itself
            }
            AnchorEvidence a;
            a.unplaced = static_cast<std::uint32_t>(u);
            a.chrom = ctx.chroms->id_of_tid(r.tid());
            a.tid = r.tid();
            a.reverse = reverse;
            a.pos1 = static_cast<std::int64_t>(r.pos()) + 1;
            a.pos5 = reverse ? static_cast<std::int32_t>(r.end_pos()) - 1 : r.pos();
            out.push_back(a);
        }
    }
}

bool looks_like_adapter(std::string_view seq) {
    // Seeds of the Illumina TruSeq and Nextera adapters (both orientations are tested).
    static const std::array<std::string, 4> seeds = {"AGATCGGAAGAGC", "CTGTCTCTTATACAC", "AGATGTGTATAAGAG",
                                                      "GATCGGAAGAGCACA"};
    static const std::array<std::string, 4> reversed = [] {
        std::array<std::string, 4> out;
        for (std::size_t i = 0; i < seeds.size(); ++i) {
            out[i] = reverse_complement_acgtn(seeds[i]);
        }
        return out;
    }();
    for (std::size_t i = 0; i < seeds.size(); ++i) {
        if (seq.find(seeds[i]) != std::string_view::npos || seq.find(reversed[i]) != std::string_view::npos) {
            return true;
        }
    }
    return false;
}

// A run of one base (poly-A tails, poly-T runs of repeat copies) is not a junction sequence.
bool low_complexity(std::string_view seq) {
    if (seq.size() < 12) {
        return false;
    }
    std::array<std::size_t, 4> counts{0, 0, 0, 0};
    for (const char c : seq) {
        switch (c) {
            case 'A': ++counts[0]; break;
            case 'C': ++counts[1]; break;
            case 'G': ++counts[2]; break;
            case 'T': ++counts[3]; break;
            default: break;
        }
    }
    return static_cast<double>(*std::max_element(counts.begin(), counts.end())) >= 0.9 * static_cast<double>(seq.size());
}

// A tandem repeat: the text agrees with itself shifted by some period up to max_period at
// min_fraction of the positions (satellites, microsatellites, poly-A).
bool tandem_repeat(std::string_view text, int max_period, double min_fraction) {
    const int n = static_cast<int>(text.size());
    for (int period = 1; period <= max_period && 3 * period <= n; ++period) {
        int same = 0;
        for (int i = 0; i + period < n; ++i) {
            same += text[static_cast<std::size_t>(i)] == text[static_cast<std::size_t>(i + period)] ? 1 : 0;
        }
        if (static_cast<double>(same) >= min_fraction * static_cast<double>(n - period)) {
            return true;
        }
    }
    return false;
}

// Share of distinct 4-mers among the 4-mers of a text: about 0.9 for random sequence, low for
// microsatellites and A/G-rich repeats.
double distinct_four_mers(std::string_view text) {
    if (text.size() < 8) {
        return 1.0;
    }
    std::vector<std::uint32_t> keys;
    for (std::size_t i = 0; i + 4 <= text.size(); ++i) {
        std::uint32_t key = 0;
        for (std::size_t j = 0; j < 4; ++j) {
            key = (key << 8) | static_cast<unsigned char>(text[i + j]);
        }
        keys.push_back(key);
    }
    const std::size_t windows = keys.size();
    std::sort(keys.begin(), keys.end());
    keys.erase(std::unique(keys.begin(), keys.end()), keys.end());
    return static_cast<double>(keys.size()) / static_cast<double>(windows);
}

struct ClipCluster {
    std::int32_t chrom;
    char side;
    std::int32_t pos;
    std::int32_t support;
    std::vector<std::int32_t> members;  // distinct molecules, first member of each, clips at `pos` only
    std::string consensus;
    std::vector<std::int64_t> walk_full;     // molecule ids of the members with full span walk evidence
    std::vector<std::int64_t> walk_partial;  // and with partial walk evidence
    std::int32_t walk_seq_max = 0;           // longest inserted sequence of a walk member
    bool used = false;
};

struct AnchorCluster {
    std::int32_t chrom;
    std::int32_t lo;
    std::int32_t hi;
    std::vector<std::int32_t> members;  // anchor evidence indices
    std::int32_t support;
    bool used = false;
};

struct EventDraft {
    std::int32_t chrom = -1;
    std::int32_t left = -1;   // left junction clip cluster
    std::int32_t right = -1;
    std::vector<std::int32_t> anchors;  // anchor cluster indices
};

}  // namespace

InsertionResult find_insertions(const InsertionOptions& options) {
    const Enzyme& enzyme = enzyme_by_name(options.enzyme);
    BamReader header(options.bam);
    header.load_index();
    const ChromTable chroms(header.references());

    // Search modes and resources: intervals, sequence resources, classification set.
    SelectedResources selected;
    const SelectionRequest& wanted = options.selection;
    const bool selection_active = !wanted.region_files.empty() || !wanted.problem_files.empty() || !wanted.resources.empty() ||
                                  !wanted.classify.empty() || !wanted.species.empty();
    if (selection_active) {
        selected = select_resources(wanted, header.references(), header.lengths());
    }
    const bool has_regions = selected.has_regions;
    const bool has_problem = selected.has_problem;
    const bool restrict_to_regions = has_regions && options.regions_mode != "relax";
    if (restrict_to_regions && !options.regions.empty()) {
        throw std::runtime_error("--regions cannot be combined with intervals in --regionsMode restrict "
                                 "(use --regionsMode relax)");
    }
    if (options.region_min_support > 0 && !has_regions) {
        throw std::runtime_error("--regionMinSupport needs intervals (--regionsFile or a region resource)");
    }

    std::unique_ptr<LibraryIndex> library;
    std::vector<ElementInfo> element_info;
    bool library_has_classes = false;
    bool library_has_metadata = false;
    if (!options.libraries.empty() || !selected.sequences.empty()) {
        std::vector<LibraryRecord> records;
        for (const std::string& path : options.libraries) {
            for (LibraryRecord& record : read_library_fasta(path)) {
                records.push_back(std::move(record));
            }
        }
        for (LibraryRecord& record : selected.sequences) {
            records.push_back(std::move(record));
        }
        for (const LibraryRecord& record : records) {
            library_has_classes = library_has_classes || !record.cls.empty();
            library_has_metadata = library_has_metadata || record.has_metadata;
        }
        library = std::make_unique<LibraryIndex>(options.kmer);
        element_info = add_records(*library, records, selected.species);
        library->finish();
        if (library->elements() == 0) {
            throw std::runtime_error("the library FASTA files have no sequence");
        }
    }
    if (options.library_tables && !library) {
        throw std::runtime_error("--libraryTables needs a sequence library (--library or a sequence resource)");
    }
    std::unique_ptr<SequenceClassifier> classifier;
    if (!selected.classification.empty()) {
        classifier = std::make_unique<SequenceClassifier>(options.kmer, selected.species);
        classifier->add(selected.classification);
        classifier->finish();
    }
    const RegionSet* region_set = has_regions ? &selected.regions : nullptr;
    const auto in_regions = [&](const std::string& chrom, std::int64_t pos) {
        return region_set != nullptr && pos >= 0 && region_set->contains(chrom, pos);
    };
    // A support threshold inside an interval is lowered to --regionMinSupport.
    const auto lowered = [&](std::int32_t threshold, const std::string& chrom, std::int64_t pos) {
        return (options.region_min_support > 0 && in_regions(chrom, pos))
                   ? std::min(threshold, options.region_min_support)
                   : threshold;
    };

    Context ctx;
    ctx.options = &options;
    ctx.enzyme = &enzyme;
    ctx.chroms = &chroms;
    ctx.library = library.get();
    ctx.names = header.references();
    ctx.run_id = ++g_run_counter;
    if (restrict_to_regions) {
        for (const Interval& interval : selected.regions.intervals()) {
            const std::int32_t tid = header.tid_of(interval.chrom);
            if (tid >= 0) {
                ctx.regions.push_back(Region{tid, interval.begin, interval.end});
            }
        }
        std::stable_sort(ctx.regions.begin(), ctx.regions.end(), [](const Region& a, const Region& b) {
            return std::tie(a.tid, a.beg) < std::tie(b.tid, b.beg);
        });
        for (std::size_t r = 1; r < ctx.regions.size(); ++r) {
            if (ctx.regions[r].tid == ctx.regions[r - 1].tid) {
                ctx.regions[r].prev_end = ctx.regions[r - 1].end;
            }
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
        ReferenceFasta reference(options.reference);
        for (const Region& region : ctx.regions) {
            const std::string& name = header.references()[static_cast<std::size_t>(region.tid)];
            if (!reference.has(name)) {
                throw std::runtime_error("reference sequence '" + name + "' is not in " + options.reference);
            }
        }
    }

    std::vector<Task> tasks;
    const std::int64_t chunk = std::max<std::int64_t>(1, options.chunk_bp);
    for (std::size_t r = 0; r < ctx.regions.size(); ++r) {
        const Region& region = ctx.regions[r];
        bool first = true;
        std::int64_t beg = region.beg;
        do {
            const std::int64_t end = std::min(region.end, beg + chunk);
            tasks.push_back(Task{static_cast<std::int64_t>(r), beg, end, first});
            first = false;
            beg = end;
        } while (beg < region.end);
    }
    const std::size_t region_tasks = tasks.size();
    tasks.push_back(Task{-1, 0, 0, false});  // the unmapped tail

    const unsigned int threads = std::max(1U, options.threads);
    std::vector<PassOne> one(tasks.size());
    parallel_for(tasks.size(), threads, [&](std::size_t i) { run_pass_one(ctx, tasks[i], one[i]); });

    InsertionResult result;
    result.walks = !options.walks.empty();
    std::vector<UnplacedRead> unplaced;
    std::vector<ClipEvidence> clips;
    std::vector<HitRow> hits;
    std::vector<LibraryClip> library_clips;
    std::vector<LibraryRow> rows;
    if (library) {
        for (std::size_t e = 0; e < library->elements(); ++e) {
            LibraryRow row;
            row.name = library->name(static_cast<std::int32_t>(e));
            row.length = library->length(static_cast<std::int32_t>(e));
            row.cls = element_info[e].cls.empty() ? std::string(".") : element_info[e].cls;
            row.use = format_use(element_info[e], row.length);
            rows.push_back(row);
        }
    }
    std::map<std::pair<std::int32_t, std::int32_t>, std::int64_t> coverage;
    PassOne total;
    for (PassOne& p : one) {
        total.records += p.records;
        total.hit_reads += p.hit_reads;
        total.unmapped += p.unmapped;
        total.multimap_unplaced += p.multimap_unplaced;
        total.clip_candidates += p.clip_candidates;
        total.clip_ambiguous += p.clip_ambiguous;
        total.clip_explained += p.clip_explained;
        total.clip_ligation += p.clip_ligation;
        total.clip_realigned += p.clip_realigned;
        total.clip_unplaced += p.clip_unplaced;
        total.clip_flank_in_library += p.clip_flank_in_library;
        for (auto& u : p.unplaced) {
            unplaced.push_back(std::move(u));
        }
        for (auto& c : p.clips) {
            clips.push_back(std::move(c));
        }
        for (auto& h : p.hits) {
            hits.push_back(std::move(h));
        }
        for (const auto& c : p.library_clips) {
            library_clips.push_back(c);
        }
        for (const auto& [element, counts] : p.element_reads) {
            rows[static_cast<std::size_t>(element)].reads += counts[0];
            rows[static_cast<std::size_t>(element)].unmapped_reads += counts[1];
        }
        for (const auto& [key, n] : p.coverage) {
            coverage[key] += n;
        }
        PassOne().unplaced.swap(p.unplaced);
    }
    one.clear();
    one.shrink_to_fit();

    // Walk evidence: junctions of the unplaced stretches of the molecule walks. They go in front of
    // the clips, so that a read that is evidence of both kinds counts once as the walk (duplicate key
    // of the flank, the key of the soft clip of the same read).
    WalkStats walk_stats;
    std::int64_t walk_realigned = 0;
    if (!options.walks.empty()) {
        const auto in_region = [&](std::int32_t chrom, std::int64_t pos) {
            if (options.regions.empty()) {
                return true;
            }
            for (const Region& r : ctx.regions) {
                if (chroms.id_of_tid(r.tid) == chrom && pos >= r.beg && pos < r.end) {
                    return true;
                }
            }
            return false;
        };
        std::vector<WalkCandidate> candidates =
            read_walk_candidates(options.walks, chroms, options.window, options.min_clip, in_region, walk_stats);
        // Library hit and local realignment as for a soft clip; blocks keep the order of the file.
        std::vector<std::int32_t> element(candidates.size(), -1);
        std::vector<std::uint8_t> keep(candidates.size(), 1);
        constexpr std::size_t kBlock = 256;
        const std::size_t blocks = (candidates.size() + kBlock - 1) / kBlock;
        parallel_for(blocks, threads, [&](std::size_t b) {
            Worker& w = worker_for(ctx, options.clip_window > 0);
            for (std::size_t i = b * kBlock; i < std::min(candidates.size(), (b + 1) * kBlock); ++i) {
                const WalkCandidate& c = candidates[i];
                std::optional<LibraryHit> hit;
                if (library && c.seq.size() >= static_cast<std::size_t>(library->k())) {
                    hit = library->search(c.seq, options.min_kmer_hits);
                }
                if (!hit && options.clip_window > 0) {
                    const WalkJunction& j = c.junctions.front();
                    if (w.realigner.realign(*w.reference, chroms.name(j.chrom), j.pos, options.clip_window, c.seq)) {
                        keep[i] = 0;
                        continue;
                    }
                }
                element[i] = hit ? hit->element : -1;
            }
        });
        std::vector<ClipEvidence> walk_clips;
        for (std::size_t i = 0; i < candidates.size(); ++i) {
            if (keep[i] == 0) {
                ++walk_realigned;
                continue;
            }
            for (const WalkJunction& j : candidates[i].junctions) {
                ClipEvidence e;
                e.chrom = j.chrom;
                e.pos = j.pos;
                e.side = j.side;
                e.dedup = j.dedup;
                e.seq = candidates[i].seq;
                e.element = element[i];
                e.molecule = candidates[i].molecule;
                e.walk = candidates[i].full_span ? 1 : 2;
                walk_clips.push_back(std::move(e));
            }
        }
        clips.insert(clips.begin(), std::make_move_iterator(walk_clips.begin()),
                     std::make_move_iterator(walk_clips.end()));
    }

    // Pass two: the uniquely mapped mates of the unplaced reads.
    std::unordered_map<std::string_view, std::array<std::int32_t, 2>> by_name;
    by_name.reserve(unplaced.size() * 2);
    for (std::size_t u = 0; u < unplaced.size(); ++u) {
        auto [it, inserted] = by_name.try_emplace(std::string_view(unplaced[u].name), std::array<std::int32_t, 2>{-1, -1});
        if (it->second[0] < 0) {
            it->second[0] = static_cast<std::int32_t>(u);
        } else if (it->second[1] < 0) {
            it->second[1] = static_cast<std::int32_t>(u);
        }
    }
    ctx.by_name = &by_name;
    ctx.unplaced = &unplaced;
    std::vector<AnchorEvidence> anchors;
    if (!unplaced.empty()) {
        std::vector<std::vector<AnchorEvidence>> two(region_tasks);
        parallel_for(region_tasks, threads, [&](std::size_t i) { run_pass_two(ctx, tasks[i], two[i]); });
        for (auto& v : two) {
            anchors.insert(anchors.end(), v.begin(), v.end());
            std::vector<AnchorEvidence>().swap(v);
        }
    }
    // Evidence (iii) and the pairs: names with two unplaced mates.
    std::int64_t pairs_unplaced = 0;
    for (const auto& [name, ids] : by_name) {
        if (ids[0] < 0 || ids[1] < 0) {
            continue;
        }
        ++pairs_unplaced;
        if (options.unplaced_pairs && library) {
            const UnplacedRead& a = unplaced[static_cast<std::size_t>(ids[0])];
            const UnplacedRead& b = unplaced[static_cast<std::size_t>(ids[1])];
            const std::int32_t element = a.element >= 0 ? a.element : b.element;
            if (element >= 0) {
                ++rows[static_cast<std::size_t>(element)].unplaced_pairs;
            }
        }
    }

    // Clip clusters (ii).
    std::vector<JunctionObservation> clip_observations;
    clip_observations.reserve(clips.size());
    for (const ClipEvidence& c : clips) {
        clip_observations.push_back(JunctionObservation{
            BreakendPair{Breakend{c.chrom, c.pos, c.side}, Breakend{c.chrom, 0, 'L'}}, c.dedup, 0});
    }
    const LinkedClusters clip_linked = cluster_junctions_single_linkage(clip_observations, options.cluster_distance);
    std::vector<ClipCluster> clip_clusters;
    std::int64_t adapter_clusters = 0;
    std::int64_t low_complexity_clusters = 0;
    std::int64_t short_consensus_clusters = 0;
    std::int64_t repeat_flank_clusters = 0;
    std::unique_ptr<ReferenceFasta> reference_for_flanks;
    std::string flank;
    std::unique_ptr<SiteTest> site_test;
    std::int64_t site_clusters = 0;
    if (!clips.empty()) {
        reference_for_flanks = std::make_unique<ReferenceFasta>(options.reference);
        if (options.site_tolerance > 0) {
            site_test = std::make_unique<SiteTest>(reference_for_flanks.get(), enzyme, options.site_tolerance);
        }
    }
    for (std::size_t c = 0; c < clip_linked.clusters.size(); ++c) {
        const JunctionCluster& jc = clip_linked.clusters[c];
        ClipCluster cc;
        cc.chrom = jc.junction.first.chrom;
        cc.side = jc.junction.first.side;
        cc.pos = jc.junction.first.pos;
        cc.support = jc.support_dedup;
        std::vector<DedupKey> seen;
        std::int32_t adapters = 0;
        std::int32_t all = 0;
        for (const std::int32_t m : clip_linked.members[c]) {
            const ClipEvidence& e = clips[static_cast<std::size_t>(m)];
            ++all;
            if (looks_like_adapter(e.seq)) {
                ++adapters;
            }
            if (e.pos != cc.pos || std::find(seen.begin(), seen.end(), e.dedup) != seen.end()) {
                continue;
            }
            seen.push_back(e.dedup);
            cc.members.push_back(m);
            if (e.walk == 1) {
                cc.walk_full.push_back(e.molecule);
            } else if (e.walk == 2) {
                cc.walk_partial.push_back(e.molecule);
            }
            if (e.walk != 0) {
                cc.walk_seq_max = std::max<std::int32_t>(cc.walk_seq_max, static_cast<std::int32_t>(e.seq.size()));
            }
        }
        if (2 * adapters > all) {
            ++adapter_clusters;
            continue;
        }
        std::vector<std::string_view> seqs;
        for (const std::int32_t m : cc.members) {
            seqs.emplace_back(clips[static_cast<std::size_t>(m)].seq);
        }
        const int depth = std::min<int>(2, static_cast<int>(seqs.size()));
        cc.consensus = pileup_consensus(seqs, cc.side == 'R', depth, 0.5);
        if (cc.support < lowered(options.min_junction_support, chroms.name(cc.chrom), cc.pos)) {
            continue;
        }
        if (static_cast<std::int32_t>(cc.consensus.size()) < options.min_consensus) {
            ++short_consensus_clusters;
            continue;
        }
        if (site_test && site_test->enabled() && reference_for_flanks->has(chroms.name(cc.chrom)) &&
            site_test->near(chroms.name(cc.chrom), cc.pos)) {
            ++site_clusters;  // a clip at a restriction site is a Hi-C ligation (or a fragment end), not an insertion
            continue;
        }
        if (reference_for_flanks != nullptr && reference_for_flanks->has(chroms.name(cc.chrom))) {
            const std::string& name = chroms.name(cc.chrom);
            reference_for_flanks->fetch_upper(name, std::max<std::int64_t>(0, cc.pos - 24), cc.pos + 26, flank);
            if (tandem_repeat(flank, 12, 0.8) || distinct_four_mers(flank) < 0.7) {
                ++repeat_flank_clusters;
                continue;
            }
        }
        if (low_complexity(cc.consensus)) {
            ++low_complexity_clusters;
            continue;
        }
        clip_clusters.push_back(std::move(cc));
    }

    // Anchor clusters (i), per orientation.
    std::vector<JunctionObservation> anchor_observations;
    anchor_observations.reserve(anchors.size());
    for (const AnchorEvidence& a : anchors) {
        const UnplacedRead& u = unplaced[a.unplaced];
        std::uint64_t h = 1469598103934665603ULL;  // FNV-1a of the first 16 bases of the unplaced mate
        for (std::size_t i = 0; i < std::min<std::size_t>(16, u.seq.size()); ++i) {
            h = (h ^ static_cast<unsigned char>(u.seq[i])) * 1099511628211ULL;
        }
        anchor_observations.push_back(JunctionObservation{
            BreakendPair{Breakend{a.chrom, a.pos5, a.reverse ? 'R' : 'L'}, Breakend{a.chrom, 0, 'L'}},
            DedupKey{a.chrom, a.pos5, a.reverse ? 1 : 0, static_cast<std::int64_t>(h >> 1)}, 0});
    }
    const LinkedClusters anchor_linked = cluster_junctions_single_linkage(anchor_observations, options.window);
    std::vector<AnchorCluster> anchor_clusters;
    for (std::size_t c = 0; c < anchor_linked.clusters.size(); ++c) {
        AnchorCluster ac;
        ac.chrom = anchor_linked.clusters[c].junction.first.chrom;
        ac.support = anchor_linked.clusters[c].support_dedup;
        ac.lo = INT32_MAX;
        ac.hi = INT32_MIN;
        for (const std::int32_t m : anchor_linked.members[c]) {
            ac.members.push_back(m);
            ac.lo = std::min(ac.lo, anchor_observations[static_cast<std::size_t>(m)].junction.first.pos);
            ac.hi = std::max(ac.hi, anchor_observations[static_cast<std::size_t>(m)].junction.first.pos);
        }
        anchor_clusters.push_back(std::move(ac));
    }

    // Events: pair the junction clusters.
    std::vector<std::size_t> lefts;
    std::vector<std::size_t> rights;
    for (std::size_t c = 0; c < clip_clusters.size(); ++c) {
        (clip_clusters[c].side == 'L' ? lefts : rights).push_back(c);
    }
    const auto by_position = [&](std::size_t a, std::size_t b) {
        return std::tie(clip_clusters[a].chrom, clip_clusters[a].pos, a) <
               std::tie(clip_clusters[b].chrom, clip_clusters[b].pos, b);
    };
    std::sort(lefts.begin(), lefts.end(), by_position);
    std::sort(rights.begin(), rights.end(), by_position);
    std::vector<EventDraft> drafts;
    // A left junction at a (last base before the insertion) pairs with a right junction at b
    // (first base after it): b = a + 1 - tsd, so b in [a + 1 - pair_distance, a + 1 + pair_distance].
    for (const std::size_t l : lefts) {
        ClipCluster& left = clip_clusters[l];
        std::int64_t best = -1;
        const std::int64_t centre = static_cast<std::int64_t>(left.pos) + 1;
        const auto first_right = std::partition_point(rights.begin(), rights.end(), [&](std::size_t r) {
            return std::make_pair(clip_clusters[r].chrom, static_cast<std::int64_t>(clip_clusters[r].pos)) <
                   std::make_pair(left.chrom, centre - options.pair_distance);
        });
        for (auto it = first_right; it != rights.end(); ++it) {
            const ClipCluster& right = clip_clusters[*it];
            const std::size_t r = *it;
            if (right.chrom != left.chrom || right.pos > centre + options.pair_distance) {
                break;
            }
            if (right.used) {
                continue;
            }
            const std::int64_t d = static_cast<std::int64_t>(right.pos) - centre;
            if (best < 0) {
                best = static_cast<std::int64_t>(r);
                continue;
            }
            const ClipCluster& cur = clip_clusters[static_cast<std::size_t>(best)];
            const std::int64_t dc = static_cast<std::int64_t>(cur.pos) - centre;
            if (right.support > cur.support || (right.support == cur.support && std::abs(d) < std::abs(dc))) {
                best = static_cast<std::int64_t>(r);
            }
        }
        EventDraft d;
        d.chrom = left.chrom;
        d.left = static_cast<std::int32_t>(l);
        left.used = true;
        if (best >= 0) {
            d.right = static_cast<std::int32_t>(best);
            clip_clusters[static_cast<std::size_t>(best)].used = true;
        }
        drafts.push_back(d);
    }
    for (const std::size_t r : rights) {
        if (!clip_clusters[r].used) {
            EventDraft d;
            d.chrom = clip_clusters[r].chrom;
            d.right = static_cast<std::int32_t>(r);
            drafts.push_back(d);
        }
    }
    const auto draft_position = [&](const EventDraft& d) -> std::int64_t {
        return d.left >= 0 ? clip_clusters[static_cast<std::size_t>(d.left)].pos + 1
                           : clip_clusters[static_cast<std::size_t>(d.right)].pos;
    };
    // Attach the anchor clusters to the nearest event within the window.
    std::vector<std::size_t> draft_order(drafts.size());
    for (std::size_t d = 0; d < drafts.size(); ++d) {
        draft_order[d] = d;
    }
    std::sort(draft_order.begin(), draft_order.end(), [&](std::size_t a, std::size_t b) {
        return std::make_tuple(drafts[a].chrom, draft_position(drafts[a]), a) <
               std::make_tuple(drafts[b].chrom, draft_position(drafts[b]), b);
    });
    for (std::size_t a = 0; a < anchor_clusters.size(); ++a) {
        AnchorCluster& ac = anchor_clusters[a];
        std::int64_t best = -1;
        std::int64_t best_distance = 0;
        const std::int64_t lo = static_cast<std::int64_t>(ac.lo) - options.window;
        const std::int64_t hi = static_cast<std::int64_t>(ac.hi) + options.window;
        const std::int64_t centre = (static_cast<std::int64_t>(ac.lo) + ac.hi) / 2;
        const auto first = std::partition_point(draft_order.begin(), draft_order.end(), [&](std::size_t d) {
            return std::make_pair(drafts[d].chrom, draft_position(drafts[d])) < std::make_pair(ac.chrom, lo);
        });
        for (auto it = first; it != draft_order.end(); ++it) {
            const std::int64_t p = draft_position(drafts[*it]);
            if (drafts[*it].chrom != ac.chrom || p > hi) {
                break;
            }
            const std::int64_t distance = std::abs(p - centre);
            if (best < 0 || distance < best_distance) {
                best = static_cast<std::int64_t>(*it);
                best_distance = distance;
            }
        }
        if (best >= 0) {
            drafts[static_cast<std::size_t>(best)].anchors.push_back(static_cast<std::int32_t>(a));
            ac.used = true;
        }
    }
    // The remaining anchor clusters of both orientations that lie within the window of each other form one event.
    {
        std::vector<std::size_t> rest;
        for (std::size_t a = 0; a < anchor_clusters.size(); ++a) {
            if (!anchor_clusters[a].used) {
                rest.push_back(a);
            }
        }
        std::sort(rest.begin(), rest.end(), [&](std::size_t a, std::size_t b) {
            return std::tie(anchor_clusters[a].chrom, anchor_clusters[a].lo, a) <
                   std::tie(anchor_clusters[b].chrom, anchor_clusters[b].lo, b);
        });
        std::int32_t reach = 0;
        for (const std::size_t a : rest) {
            const AnchorCluster& ac = anchor_clusters[a];
            if (drafts.empty() || drafts.back().left >= 0 || drafts.back().right >= 0 || drafts.back().chrom != ac.chrom ||
                static_cast<std::int64_t>(ac.lo) > static_cast<std::int64_t>(reach) + options.window) {
                EventDraft d;
                d.chrom = ac.chrom;
                drafts.push_back(d);
                reach = ac.hi;
            }
            drafts.back().anchors.push_back(static_cast<std::int32_t>(a));
            reach = std::max(reach, ac.hi);
        }
    }

    // Build the events.
    struct Built {
        InsertionEvent event;
        std::int32_t chrom;
        std::int64_t order;
        std::int32_t element;
    };
    std::vector<Built> built;
    for (const EventDraft& d : drafts) {
        InsertionEvent ev;
        ev.chrom = chroms.name(d.chrom);
        const ClipCluster* left = d.left >= 0 ? &clip_clusters[static_cast<std::size_t>(d.left)] : nullptr;
        const ClipCluster* right = d.right >= 0 ? &clip_clusters[static_cast<std::size_t>(d.right)] : nullptr;
        if (left) {
            ev.pos = static_cast<std::int64_t>(left->pos) + 1;
            ev.support_left = left->support;
            ev.left_seq = left->consensus;
        }
        if (right) {
            ev.right_pos = right->pos;
            ev.support_right = right->support;
            ev.right_seq = right->consensus;
        }
        if (left && right) {
            ev.tsd = ev.pos - ev.right_pos;
        }
        ev.precise = left != nullptr || right != nullptr;
        // Anchored molecules and unplaced sequences.
        std::vector<DedupKey> molecules;
        std::vector<std::int32_t> anchor_reads;  // unplaced read per distinct molecule
        std::vector<std::int32_t> positions;
        for (const std::int32_t a : d.anchors) {
            for (const std::int32_t m : anchor_clusters[static_cast<std::size_t>(a)].members) {
                const DedupKey& key = anchor_observations[static_cast<std::size_t>(m)].dedup;
                positions.push_back(anchor_observations[static_cast<std::size_t>(m)].junction.first.pos);
                if (std::find(molecules.begin(), molecules.end(), key) == molecules.end()) {
                    molecules.push_back(key);
                    anchor_reads.push_back(static_cast<std::int32_t>(anchors[static_cast<std::size_t>(m)].unplaced));
                }
            }
        }
        ev.support_anchor = static_cast<std::int32_t>(molecules.size());
        if (result.walks) {
            std::vector<std::int64_t> full;
            std::vector<std::int64_t> partial;
            std::vector<std::int64_t> shared;
            for (const ClipCluster* cc : {left, right}) {
                if (cc == nullptr) {
                    continue;
                }
                std::vector<std::int64_t> ids = cc->walk_full;
                std::sort(ids.begin(), ids.end());
                ids.erase(std::unique(ids.begin(), ids.end()), ids.end());
                std::vector<std::int64_t> seen_before;
                std::set_intersection(ids.begin(), ids.end(), full.begin(), full.end(), std::back_inserter(seen_before));
                shared.insert(shared.end(), seen_before.begin(), seen_before.end());
                std::vector<std::int64_t> merged;
                std::merge(full.begin(), full.end(), ids.begin(), ids.end(), std::back_inserter(merged));
                merged.erase(std::unique(merged.begin(), merged.end()), merged.end());
                full.swap(merged);
                partial.insert(partial.end(), cc->walk_partial.begin(), cc->walk_partial.end());
                ev.walk_seq_len_max = std::max(ev.walk_seq_len_max, cc->walk_seq_max);
            }
            std::sort(partial.begin(), partial.end());
            partial.erase(std::unique(partial.begin(), partial.end()), partial.end());
            ev.walk_full_span = static_cast<std::int32_t>(full.size());
            ev.walk_partial = static_cast<std::int32_t>(partial.size());
            ev.walk_shared = static_cast<std::int32_t>(shared.size());
        }
        if (!ev.precise && !positions.empty()) {
            std::sort(positions.begin(), positions.end());
            ev.pos = positions[positions.size() / 2];
        }
        const std::int32_t support = ev.support_left + ev.support_right + ev.support_anchor - ev.walk_shared;
        const bool event_in_region = has_regions && (in_regions(ev.chrom, ev.pos) || in_regions(ev.chrom, ev.right_pos));
        if (restrict_to_regions && !event_in_region) {
            continue;
        }
        ev.in_region = event_in_region;
        if (has_problem) {
            ev.in_problem_region = selected.problem.contains(ev.chrom, ev.pos) || selected.problem.contains(ev.chrom, ev.right_pos);
            if (ev.in_problem_region && options.drop_problem_regions) {
                continue;
            }
        }
        const std::int64_t threshold_pos = ev.pos >= 0 ? ev.pos : ev.right_pos;
        if (support < lowered(options.min_support, ev.chrom, threshold_pos) ||
            (!ev.precise && support < lowered(options.min_anchor_support, ev.chrom, threshold_pos)) ||
            (ev.precise && !(left && right) &&
             support < lowered(options.min_single_support, ev.chrom, threshold_pos))) {
            continue;
        }
        // Sequences: library hit counts, then the assembly.
        std::vector<std::int32_t> elements;
        std::int32_t library_reads = 0;
        std::vector<std::string_view> reads;
        for (const ClipCluster* cc : {left, right}) {
            if (cc == nullptr) {
                continue;
            }
            for (const std::int32_t m : cc->members) {
                if (clips[static_cast<std::size_t>(m)].element >= 0) {
                    ++library_reads;
                    elements.push_back(clips[static_cast<std::size_t>(m)].element);
                }
            }
        }
        for (const std::int32_t u : anchor_reads) {
            const UnplacedRead& read = unplaced[static_cast<std::size_t>(u)];
            if (read.element >= 0) {
                ++library_reads;
                elements.push_back(read.element);
            }
            if (static_cast<std::int32_t>(reads.size()) < options.max_event_reads) {
                reads.emplace_back(read.seq);
            }
        }
        ev.library_reads = library_reads;
        std::string seed;
        bool oriented = false;
        const std::string* other = nullptr;
        if (left && right) {
            const bool left_longer = left->consensus.size() >= right->consensus.size();
            seed = left_longer ? left->consensus : right->consensus;
            other = left_longer ? &right->consensus : &left->consensus;
        } else if (left) {
            seed = left->consensus;
        } else if (right) {
            seed = right->consensus;
        }
        if (!seed.empty()) {
            oriented = true;
        } else if (!reads.empty()) {
            std::size_t best = 0;
            for (std::size_t i = 1; i < reads.size(); ++i) {
                if (reads[i].size() > reads[best].size()) {
                    best = i;
                }
            }
            seed = std::string(reads[best]);
            reads.erase(reads.begin() + static_cast<std::ptrdiff_t>(best));
        }
        if (oriented && other != nullptr && !other->empty()) {
            reads.insert(reads.begin(), std::string_view(*other));
        }
        if (!seed.empty()) {
            const Assembly assembly = assemble_around(seed, reads, kConsensusMinOverlap, kConsensusMinIdentity);
            ev.consensus = assembly.sequence;
            ev.consensus_reads = assembly.reads;
        }
        std::int32_t element = -1;
        if (library) {
            std::optional<LibraryHit> best;
            bool strand_known = false;
            const auto consider = [&](const std::string& text, bool oriented_text) {
                if (text.size() < static_cast<std::size_t>(library->k())) {
                    return;
                }
                const auto hit = library->search(text, options.min_kmer_hits);
                if (hit && (!best || hit->kmers > best->kmers)) {
                    best = hit;
                    strand_known = oriented_text;
                }
            };
            consider(ev.consensus, oriented);
            if (left) {
                consider(ev.left_seq, true);
            }
            if (right) {
                consider(ev.right_seq, true);
            }
            if (best) {
                element = best->element;
                ev.element = library->name(best->element);
                ev.element_start = best->start;
                ev.element_end = best->end;
                ev.strand = strand_known ? best->strand : '.';
            } else if (!elements.empty() && (!oriented || seed.size() < static_cast<std::size_t>(library->k()))) {
                std::sort(elements.begin(), elements.end());
                std::int32_t mode = elements.front();
                std::int32_t mode_count = 0;
                for (std::size_t i = 0; i < elements.size();) {
                    std::size_t j = i;
                    while (j < elements.size() && elements[j] == elements[i]) {
                        ++j;
                    }
                    if (static_cast<std::int32_t>(j - i) > mode_count) {
                        mode_count = static_cast<std::int32_t>(j - i);
                        mode = elements[i];
                    }
                    i = j;
                }
                element = mode;
                ev.element = library->name(mode);
            }
            if (options.require_library && element < 0) {
                continue;
            }
            if (element >= 0) {
                ++rows[static_cast<std::size_t>(element)].events;
                ev.element_class = element_info[static_cast<std::size_t>(element)].cls;
            }
        }
        if (classifier) {
            const std::vector<std::string_view> texts = {ev.consensus, ev.left_seq, ev.right_seq};
            if (const auto label = classifier->classify(texts, options.min_kmer_hits)) {
                ev.inserted_class = label->cls;
                ev.inserted_element = label->element;
                ev.inserted_species = label->species;
                ev.inserted_kmers = label->kmers;
            }
        }
        for (const std::int32_t u : anchor_reads) {
            const std::int32_t e = unplaced[static_cast<std::size_t>(u)].element;
            if (e >= 0) {
                ++rows[static_cast<std::size_t>(e)].anchored_molecules;
            }
        }
        const std::int64_t order = ev.pos >= 0 ? ev.pos : ev.right_pos;
        built.push_back(Built{std::move(ev), d.chrom, order, element});
    }
    std::stable_sort(built.begin(), built.end(), [](const Built& a, const Built& b) {
        return std::tie(a.chrom, a.order) < std::tie(b.chrom, b.order);
    });
    // Anchors scatter over the contact neighbourhood of an insertion: an event without a junction that
    // has the library sequence of a nearby event with a junction is marked as linked to it.
    for (Built& b : built) {
        if (b.event.precise || b.element < 0) {
            continue;
        }
        std::int64_t best_distance = options.link_distance + 1;
        for (const Built& c : built) {
            if (!c.event.precise || c.chrom != b.chrom || c.element != b.element) {
                continue;
            }
            const std::int64_t d = std::abs(c.order - b.order);
            if (d < best_distance) {
                best_distance = d;
                b.event.linked = c.event.chrom + ":" + std::to_string(c.order);
            }
        }
    }
    std::int64_t class_count[2][3] = {{0, 0, 0}, {0, 0, 0}};  // [low][pair, junction, anchors]
    for (Built& b : built) {
        const InsertionEvent& e = b.event;
        const bool pair = e.pos >= 0 && e.right_pos >= 0;
        const bool confident = pair || !e.element.empty();
        ++class_count[confident ? 0 : 1][pair ? 0 : (e.precise ? 1 : 2)];
        if (confident) {
            result.events.push_back(std::move(b.event));
        } else if (options.keep_low_confidence) {
            result.low_confidence.push_back(std::move(b.event));
        }
    }
    result.library = std::move(rows);
    result.class_columns = library_has_classes || classifier != nullptr;
    result.label_columns = classifier != nullptr;
    result.region_column = has_regions;
    result.problem_column = has_problem;
    result.library_columns = library_has_metadata;
    result.messages = selected.messages;
    std::int64_t events_in_region = 0;
    std::int64_t events_in_problem = 0;
    for (const InsertionEvent& e : result.events) {
        events_in_region += e.in_region ? 1 : 0;
        events_in_problem += e.in_problem_region ? 1 : 0;
    }
    for (const InsertionEvent& e : result.low_confidence) {
        events_in_region += e.in_region ? 1 : 0;
        events_in_problem += e.in_problem_region ? 1 : 0;
    }

    // Counters.
    const std::pair<const char*, std::int64_t> named[] = {
        {"records", total.records},
        {"walk_molecules", walk_stats.molecules},
        {"walk_unplaced_segments", walk_stats.unplaced_segments},
        {"walk_full_span", walk_stats.full_span},
        {"walk_partial", walk_stats.partial},
        {"walk_realigned", walk_realigned},
        {"library_hit_reads", total.hit_reads},
        {"unplaced_unmapped", total.unmapped},
        {"unplaced_multimap", total.multimap_unplaced},
        {"unplaced_both_mates", pairs_unplaced},
        {"anchors", static_cast<std::int64_t>(anchors.size())},
        {"clip_candidates", total.clip_candidates},
        {"clip_ambiguous_reads", total.clip_ambiguous},
        {"clip_explained", total.clip_explained},
        {"clip_ligation", total.clip_ligation},
        {"clip_realigned", total.clip_realigned},
        {"clip_flank_in_library", total.clip_flank_in_library},
        {"clip_unplaced", total.clip_unplaced},
        {"clip_clusters", static_cast<std::int64_t>(clip_clusters.size())},
        {"clip_adapter_clusters", adapter_clusters},
        {"clip_low_complexity_clusters", low_complexity_clusters},
        {"clip_short_consensus_clusters", short_consensus_clusters},
        {"clip_repeat_flank_clusters", repeat_flank_clusters},
        {"clip_site_clusters", site_clusters},
        {"anchor_clusters", static_cast<std::int64_t>(anchor_clusters.size())},
        {"events", static_cast<std::int64_t>(result.events.size())},
        {"events_pair", class_count[0][0]},
        {"events_junction", class_count[0][1]},
        {"events_anchors", class_count[0][2]},
        {"low_confidence_events", class_count[1][0] + class_count[1][1] + class_count[1][2]},
        {"low_confidence_junction", class_count[1][1]},
        {"low_confidence_anchors", class_count[1][2]},
        {"events_in_region", events_in_region},
        {"events_in_problem_region", events_in_problem},
    };
    for (const auto& [name, value] : named) {
        if (value != 0) {
            result.counters[name] = value;
        }
    }

    // Detail tables.
    if (options.detail_tables && library) {
        std::string& h = result.hit_reads_text;
        h = "name\tchrom\tpos\tflag\tmapq\telement\tstrand\telement_start\telement_end\tkmers\ttotal_kmers\n";
        for (const HitRow& row : hits) {
            h += row.name + '\t' + (row.tid >= 0 ? ctx.names[static_cast<std::size_t>(row.tid)] : std::string("*")) +
                 '\t' + std::to_string(row.pos + 1) + '\t' + std::to_string(row.flag) + '\t' +
                 std::to_string(row.mapq) + '\t' + library->name(row.hit.element) + '\t' + row.hit.strand + '\t' +
                 std::to_string(row.hit.start) + '\t' + std::to_string(row.hit.end) + '\t' +
                 std::to_string(row.hit.kmers) + '\t' + std::to_string(row.hit.total_kmers) + '\n';
        }
        std::string& a = result.anchors_text;
        a = "chrom\tpos\tname\n";
        for (const AnchorEvidence& anchor : anchors) {
            const UnplacedRead& u = unplaced[anchor.unplaced];
            if (u.element < 0) {
                continue;
            }
            a += ctx.names[static_cast<std::size_t>(anchor.tid)] + '\t' + std::to_string(anchor.pos1) + '\t' + u.name +
                 '\n';
        }
        std::map<std::tuple<std::string, std::int64_t, bool>, std::int64_t> clip_counts;
        for (const LibraryClip& c : library_clips) {
            ++clip_counts[{ctx.names[static_cast<std::size_t>(c.tid)], c.pos1, c.right}];
        }
        std::string& c = result.clips_text;
        c = "chrom\tpos\ttype\treads\n";
        for (const auto& [key, n] : clip_counts) {
            c += std::get<0>(key) + '\t' + std::to_string(std::get<1>(key)) + '\t' +
                 (std::get<2>(key) ? "right_clip" : "left_clip") + '\t' + std::to_string(n) + '\n';
        }
    }
    if (options.library_tables && library) {
        std::string& v = result.coverage_text;
        v = "element\tbin_start\treads\n";
        for (const auto& [key, n] : coverage) {
            v += library->name(key.first) + '\t' + std::to_string(static_cast<std::int64_t>(key.second) * kCoverageBin) +
                 '\t' + std::to_string(n) + '\n';
        }
    }
    // The calling thread keeps a thread_local worker; drop its file handles now.
    Worker& caller = thread_worker();
    caller.bam.reset();
    caller.reference.reset();
    caller.run_id = 0;
    return result;
}

namespace {
std::string format_events(const InsertionResult& result, const std::vector<InsertionEvent>& events) {
    std::string out = "#";
    bool first = true;
    for (const auto& [name, value] : result.counters) {
        if (!first) {
            out += ' ';
        }
        first = false;
        out += name + "=" + std::to_string(value);
    }
    out += "\nchrom\tpos\tright_pos\ttsd\tclass\tstrand\telement\telement_start\telement_end\tlibrary_reads\t"
           "support_left\tsupport_right\tsupport_anchor\tsupport\tconsensus_length\tconsensus_reads\t"
           "linked\tleft_seq\tright_seq\tconsensus";
    if (result.class_columns) {
        out += "\telement_class";
    }
    if (result.label_columns) {
        out += "\tinserted_class\tinserted_element\tinserted_species\tinserted_kmers";
    }
    if (result.region_column) {
        out += "\tin_region";
    }
    if (result.problem_column) {
        out += "\tin_problem_region";
    }
    if (result.walks) {
        out += "\twalk_full_span\twalk_partial\twalk_seq_len_max";
    }
    out += '\n';
    const auto text = [](const std::string& s) { return s.empty() ? std::string(".") : s; };
    const auto number = [](std::int64_t v) { return v < 0 ? std::string("NA") : std::to_string(v); };
    for (const InsertionEvent& e : events) {
        out += e.chrom + '\t' + number(e.pos) + '\t' + number(e.right_pos) + '\t' +
               ((e.pos >= 0 && e.right_pos >= 0) ? std::to_string(e.tsd) : std::string("NA")) + '\t' +
               (e.precise ? ((e.pos >= 0 && e.right_pos >= 0) ? "pair" : "junction") : "anchors") + '\t' + e.strand + '\t' + text(e.element) + '\t' +
               (e.element.empty() ? std::string("NA") : std::to_string(e.element_start)) + '\t' +
               (e.element.empty() ? std::string("NA") : std::to_string(e.element_end)) + '\t' +
               std::to_string(e.library_reads) + '\t' + std::to_string(e.support_left) + '\t' +
               std::to_string(e.support_right) + '\t' + std::to_string(e.support_anchor) + '\t' +
               std::to_string(e.support_left + e.support_right + e.support_anchor - e.walk_shared) + '\t' +
               std::to_string(e.consensus.size()) + '\t' + std::to_string(e.consensus_reads) + '\t' +
               text(e.linked) + '\t' + text(e.left_seq) + '\t' + text(e.right_seq) + '\t' + text(e.consensus);
        if (result.class_columns) {
            out += '\t' + text(e.element_class);
        }
        if (result.label_columns) {
            out += '\t' + text(e.inserted_class) + '\t' + text(e.inserted_element) + '\t' + text(e.inserted_species) +
                   '\t' + std::to_string(e.inserted_kmers);
        }
        if (result.region_column) {
            out += e.in_region ? "\t1" : "\t0";
        }
        if (result.problem_column) {
            out += e.in_problem_region ? "\t1" : "\t0";
        }
        if (result.walks) {
            out += '\t' + std::to_string(e.walk_full_span) + '\t' + std::to_string(e.walk_partial) + '\t' +
                   std::to_string(e.walk_seq_len_max);
        }
        out += '\n';
    }
    return out;
}

}  // namespace

std::string format_insertion_table(const InsertionResult& result) { return format_events(result, result.events); }
std::string format_low_confidence_table(const InsertionResult& result) {
    return format_events(result, result.low_confidence);
}

std::string format_library_table(const InsertionResult& result) {
    std::string out = "element\tlength\treads\tunmapped_reads\tanchored_molecules\tunplaced_pairs\tevents";
    out += result.library_columns ? "\tclass\tuse\n" : "\n";
    for (const LibraryRow& r : result.library) {
        out += r.name + '\t' + std::to_string(r.length) + '\t' + std::to_string(r.reads) + '\t' +
               std::to_string(r.unmapped_reads) + '\t' + std::to_string(r.anchored_molecules) + '\t' +
               std::to_string(r.unplaced_pairs) + '\t' + std::to_string(r.events);
        if (result.library_columns) {
            out += '\t' + r.cls + '\t' + r.use;
        }
        out += '\n';
    }
    return out;
}

}  // namespace hicx::sv
