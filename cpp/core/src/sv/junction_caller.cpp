#include "hicx/sv/junction_caller.hpp"

#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstdlib>
#include <memory>
#include <stdexcept>

#include "hicx/bam_file.hpp"
#include "hicx/parallel.hpp"
#include "hicx/sv/alignment.hpp"
#include "hicx/sv/clip_realign.hpp"
#include "hicx/sv/enzyme.hpp"
#include "hicx/sv/junction_annotation.hpp"
#include "hicx/sv/reference.hpp"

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
};

struct Region {
    std::int32_t tid;
    std::int64_t beg;
    std::int64_t end;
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
};

struct Context {
    const JunctionCallOptions* options;
    const Enzyme* enzyme;
    const ChromTable* chroms;
    std::vector<Region> regions;
    std::uint64_t run_id;
};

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

void run_split_task(const Context& ctx, const Task& task, TaskOutput& out) {
    Worker& w = worker_for(ctx);
    const Region& region = ctx.regions[task.region];
    SiteTest site(*w.reference, *ctx.enzyme);
    w.bam->fetch(region.tid, task.beg, task.end);
    Counters& cnt = out.counters;
    while (w.bam->read(w.record)) {
        const std::uint16_t flag = w.record.flag();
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
        for (std::size_t i = 0; i + 1 < ps.size(); ++i) {
            const Segment& a = ps[i];
            const Segment& b = ps[i + 1];
            if (a.query_length() < kMinPieceLength || b.query_length() < kMinPieceLength ||
                a.mapq < kMinMappingQuality || b.mapq < kMinMappingQuality) {
                ++cnt.junction_low_quality;
                continue;
            }
            const std::int64_t cut = split_point(a.qe, b.qs);
            if (has_ligation_motif(*ctx.enzyme, w.seq, cut)) {
                ++cnt.junction_ligation_motif;
                continue;
            }
            const Breakend be_a = leaving_breakend(a);
            const Breakend be_b = entering_breakend(b);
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
            if (ctx.options->annotation.uniqueness) {
                observation.mapq_min = static_cast<std::uint8_t>(std::min<std::int32_t>(255, std::min(a.mapq, b.mapq)));
                observation.xa_count = xa_alternatives(w.record);
                observation.dust3 = std::max(piece_dust3(w.seq, a), piece_dust3(w.seq, b));
            }
            out.observations.push_back(observation);
            ++cnt.junction_genomic;
        }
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
            out.observations.push_back(JunctionObservation{
                canonical_pair(pair.first, pair.second),
                DedupKey{chrom, pos + 1, clip_id, static_cast<std::int64_t>(flag & 16)}, 0});
            ++cnt.junction_clip;
        }
    }
}

}  // namespace

JunctionCallResult call_junctions(const JunctionCallOptions& options) {
    const Enzyme& enzyme = enzyme_by_name(options.enzyme);
    BamReader header(options.bam);
    header.load_index();
    JunctionCallResult result;
    result.chroms = std::make_shared<ChromTable>(header.references());
    Context ctx;
    ctx.options = &options;
    ctx.enzyme = &enzyme;
    ctx.chroms = result.chroms.get();
    ctx.run_id = ++g_run_counter;

    if (options.regions.empty()) {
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
    for (TaskOutput& o : outputs) {
        const Counters& c = o.counters;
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
        observations.insert(observations.end(), o.observations.begin(), o.observations.end());
        std::vector<JunctionObservation>().swap(o.observations);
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
    };
    for (const auto& [name, value] : named) {
        if (value != 0) {
            result.counters[name] = value;
        }
    }

    std::vector<JunctionCluster> clusters = cluster_junctions(observations, options.cluster_distance, options.annotation.unique_mapq);
    count_partners(clusters);
    result.clusters = clusters.size();
    for (const JunctionCluster& c : clusters) {
        if (c.support_dedup >= options.min_support) {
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
            view.has_uniqueness = options.annotation.uniqueness;
            view.has_anchor_evidence = options.annotation.uniqueness;
            view.mapq_best = c.mapq_best;
            view.xa_reads = c.xa_reads;
            view.unique_reads = c.unique_reads;
            view.dust3_sum = c.dust3_sum;
            result.extra_values.push_back(annotator.annotate(view));
        }
    }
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
