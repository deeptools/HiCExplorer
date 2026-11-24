// See hicx/sv/allocate.hpp.

#include "hicx/sv/allocate.hpp"

#include <limits>
#include <htslib/sam.h>

#include <algorithm>
#include <functional>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <memory>
#include <tuple>
#include <stdexcept>
#include <unordered_map>

#include "hicx/bam_file.hpp"
#include "hicx/gz_text.hpp"
#include "hicx/mhic.hpp"
#include "hicx/sv/alignment.hpp"
#include "hicx/version.hpp"

namespace hicx::sv {

namespace {

using mhic::BinPair;
using mhic::PairRow;

struct Candidate {
    std::int32_t tid = -1;
    std::int64_t pos = 0;    // 0-based leftmost
    std::int64_t alen = 0;   // aligned reference length
    bool reverse = false;
    std::int32_t nm = 0;
    std::int32_t qaligned = 0;  // aligned query bases (M, I, =, X)
    bool allowed = true;     // false: not a candidate of the allocation (--candidates bestScore)
    std::string cigar;       // XA hits only
};

struct Mate {
    bool present = false;    // a primary record exists
    bool mapped = false;
    std::int32_t mapq = 0;
    bool has_xa = false;
    std::vector<Candidate> candidates;  // [0] is the primary alignment
};

enum class Kind : std::uint8_t { UniUni, AnchorMulti, MultiMulti };

struct PairInfo {
    std::uint32_t ordinal = 0;
    Kind kind = Kind::AnchorMulti;
    std::uint16_t valid = 0;
    bool in_region = false;          // a valid candidate has a position in an interval
    bool in_problem_region = false;  // a valid candidate has a position in a problem region
    const char* skipped = nullptr;   // status of a pair that is left out of the model (outside_regions, problem_region)
};

// The intervals of a RegionSet by chromosome id of the BAM header.
class RegionsByTid {
  public:
    RegionsByTid(const RegionSet& set, const std::vector<std::string>& names) : by_tid_(names.size()) {
        std::unordered_map<std::string, std::size_t> ids;
        for (std::size_t i = 0; i < names.size(); ++i) {
            ids.emplace(names[i], i);
        }
        for (const Interval& i : set.intervals()) {
            const auto it = ids.find(i.chrom);
            if (it != ids.end()) {
                by_tid_[it->second].emplace_back(i.begin, i.end);  // sorted and merged by RegionSet::finish
            }
        }
    }
    // pos 0-based
    [[nodiscard]] bool contains(std::int32_t tid, std::int64_t pos) const {
        if (tid < 0 || static_cast<std::size_t>(tid) >= by_tid_.size()) {
            return false;
        }
        const auto& v = by_tid_[static_cast<std::size_t>(tid)];
        auto it = std::partition_point(v.begin(), v.end(), [&](const std::pair<std::int64_t, std::int64_t>& i) { return i.first <= pos; });
        return it != v.begin() && (it - 1)->second > pos;
    }

  private:
    std::vector<std::vector<std::pair<std::int64_t, std::int64_t>>> by_tid_;
};

// Reads the records of one file in groups of a read name (primary and supplementary records).
class GroupReader {
  public:
    explicit GroupReader(const std::string& path, unsigned int threads) : reader_(path) {
        reader_.set_threads(threads);
        have_ = reader_.read(pending_);
    }
    [[nodiscard]] BamReader& reader() { return reader_; }
    bool next(std::vector<BamRecord>& group) {
        group.clear();
        if (!have_) {
            return false;
        }
        const std::string name = pending_.qname();
        group.push_back(std::move(pending_));
        pending_ = BamRecord();
        for (;;) {
            have_ = reader_.read(pending_);
            if (!have_ || pending_.qname() != name) {
                break;
            }
            group.push_back(std::move(pending_));
            pending_ = BamRecord();
        }
        return true;
    }

  private:
    BamReader reader_;
    BamRecord pending_;
    bool have_ = false;
};

const BamRecord* primary_of(const std::vector<BamRecord>& group) {
    for (const BamRecord& r : group) {
        if ((r.flag() & (0x100 | 0x800)) == 0) {
            return &r;
        }
    }
    return nullptr;
}

std::size_t primary_index(const std::vector<BamRecord>& group) {
    for (std::size_t i = 0; i < group.size(); ++i) {
        if ((group[i].flag() & (0x100 | 0x800)) == 0) {
            return i;
        }
    }
    return group.size();
}

struct Scratch {
    std::vector<CigarElement> cigar;
    std::vector<XaHit> xa;
};

std::int32_t query_aligned(const std::vector<CigarElement>& cigar) {
    std::int32_t n = 0;
    for (const CigarElement& e : cigar) {
        if (e.op == 'M' || e.op == 'I' || e.op == '=' || e.op == 'X') {
            n += static_cast<std::int32_t>(e.length);
        }
    }
    return n;
}

// --candidates bestScore: score = aligned query bases - 5 * NM (a match scores 1, an edit costs the match and 4 more, the
// default scoring of bwa mem and minibwa); the candidates with a score below the best score minus the tolerance are
// not candidates of the allocation.
void restrict_to_best_score(Mate& m, std::int32_t tolerance) {
    if (!m.has_xa || m.candidates.size() < 2) {
        return;
    }
    std::int32_t best = std::numeric_limits<std::int32_t>::min();
    for (const Candidate& c : m.candidates) {
        best = std::max(best, c.qaligned - 5 * c.nm);
    }
    for (Candidate& c : m.candidates) {
        c.allowed = c.qaligned - 5 * c.nm >= best - tolerance;
    }
}

Mate describe(const std::vector<BamRecord>& group, const BamReader& reader, Scratch& scratch) {
    Mate m;
    const BamRecord* p = primary_of(group);
    if (p == nullptr) {
        return m;
    }
    m.present = true;
    m.mapped = (p->flag() & 0x4) == 0;
    m.mapq = p->mapq();
    if (!m.mapped) {
        return m;
    }
    p->cigar_into(scratch.cigar);
    Candidate c;
    c.tid = p->tid();
    c.pos = p->pos();
    c.alen = cigar_extent(scratch.cigar).reference_length;
    c.reverse = (p->flag() & 0x10) != 0;
    c.qaligned = query_aligned(scratch.cigar);
    {
        std::int64_t nm_tag = 0;
        if (p->tag_int("NM", nm_tag)) {
            c.nm = static_cast<std::int32_t>(nm_tag);
        }
    }
    m.candidates.push_back(c);
    const std::string xa = p->tag_string("XA");
    if (!xa.empty()) {
        m.has_xa = true;
        parse_xa(xa, scratch.xa);
        for (const XaHit& hit : scratch.xa) {
            const std::int32_t tid = reader.tid_of(std::string(hit.chrom));
            if (tid < 0) {
                continue;  // the original stops on such a hit; the hit cannot be binned
            }
            parse_cigar_text(hit.cigar, scratch.cigar);
            Candidate h;
            h.tid = tid;
            h.pos = hit.pos;
            h.alen = cigar_extent(scratch.cigar).reference_length;
            h.reverse = hit.strand == '-';
            h.nm = hit.nm;
            h.qaligned = query_aligned(scratch.cigar);
            h.cigar = std::string(hit.cigar);
            m.candidates.push_back(std::move(h));
        }
    }
    return m;
}

bool is_unique(const Mate& m, std::int32_t unique_mapq) { return m.mapped && m.mapq > unique_mapq && !m.has_xa; }
bool is_low_quality_multi(const Mate& m, std::int32_t unique_mapq) {
    return m.mapped && m.mapq < unique_mapq + 1 && !m.has_xa;
}

std::int64_t bin_mid(std::int64_t posx2, std::int64_t window) {
    const std::int64_t pos = posx2 / 2;
    return (pos / window) * window + window / 2;
}

std::string half_text(std::int64_t twice) {
    std::string out = std::to_string(twice / 2);
    out += (twice % 2 != 0) ? ".5" : ".0";
    return out;
}

// ---- BAM rewriting ----------------------------------------------------------------

std::uint32_t cigar_code(char op) {
    static const char* const kOps = "MIDNSHP=X";
    const char* at = std::strchr(kOps, op);
    if (at == nullptr || op == '\0') {
        throw std::runtime_error(std::string("unknown CIGAR operation '") + op + "'");
    }
    return static_cast<std::uint32_t>(at - kOps);
}

// The record moved to a candidate alignment. Returns false when the candidate cannot be written (the CIGAR
// does not fit the read).
bool relocate(const BamRecord& source, const Candidate& cand, double posterior, std::int32_t mapq,
              const BamReader& reader, BamRecord& out) {
    bam1_t* src = source.handle();
    std::vector<CigarElement> cigar;
    parse_cigar_text(cand.cigar, cigar);
    std::int64_t query_length = 0;
    for (const CigarElement& e : cigar) {
        if (e.op == 'M' || e.op == 'I' || e.op == 'S' || e.op == '=' || e.op == 'X') {
            query_length += e.length;
        }
    }
    std::string seq;
    source.sequence_into(seq);
    if (static_cast<std::int64_t>(seq.size()) != query_length) {
        return false;
    }
    std::vector<std::uint8_t> qual;
    const bool has_qual = source.qualities_into(qual);
    const bool was_reverse = (src->core.flag & BAM_FREVERSE) != 0;
    if (was_reverse != cand.reverse) {
        seq = reverse_complement_acgtn(seq);
        std::reverse(qual.begin(), qual.end());
    }
    std::vector<std::uint32_t> ops;
    ops.reserve(cigar.size());
    for (const CigarElement& e : cigar) {
        ops.push_back((e.length << BAM_CIGAR_SHIFT) | cigar_code(e.op));
    }
    // Tags that stay: everything but the alternative hits and the tags that describe the old alignment.
    std::vector<std::uint8_t> kept;
    {
        const std::uint8_t* end = src->data + src->l_data;
        for (std::uint8_t* s = bam_aux_first(src); s != nullptr; s = bam_aux_next(src, s)) {
            const std::uint8_t* next = bam_aux_next(src, s);
            const std::uint8_t* stop = (next != nullptr) ? next - 2 : end;
            const char* tag = reinterpret_cast<const char*>(s) - 2;
            const bool drop = (tag[0] == 'X' && tag[1] == 'A') || (tag[0] == 'M' && tag[1] == 'D') ||
                              (tag[0] == 'N' && tag[1] == 'M') || (tag[0] == 'A' && tag[1] == 'S') ||
                              (tag[0] == 'X' && tag[1] == 'S') || (tag[0] == 'Y' && (tag[1] == 'P' || tag[1] == 'O'));
            if (!drop) {
                kept.insert(kept.end(), static_cast<const std::uint8_t*>(s) - 2, stop);
            }
        }
    }
    const std::string name = source.qname();
    std::uint16_t flag = static_cast<std::uint16_t>(src->core.flag);
    flag = static_cast<std::uint16_t>(cand.reverse ? (flag | BAM_FREVERSE) : (flag & ~BAM_FREVERSE));
    std::string qual_chars(seq.size(), '\0');
    for (std::size_t i = 0; i < seq.size(); ++i) {
        qual_chars[i] = has_qual ? static_cast<char>(qual[i]) : static_cast<char>(0xff);
    }
    bam1_t* dst = out.handle();
    if (bam_set1(dst, name.size(), name.c_str(), flag, cand.tid, cand.pos, static_cast<std::uint8_t>(mapq),
                 ops.size(), ops.data(), src->core.mtid, src->core.mpos, src->core.isize, seq.size(), seq.c_str(),
                 qual_chars.c_str(), kept.size()) < 0) {
        throw std::runtime_error("cannot build the relocated record of " + name);
    }
    if (!kept.empty()) {
        std::memcpy(bam_get_aux(dst), kept.data(), kept.size());
        dst->l_data += static_cast<int>(kept.size());  // bam_set1 only reserves the auxiliary data
    }
    const std::int32_t nm = cand.nm;
    bam_aux_append(dst, "NM", 'i', 4, reinterpret_cast<const std::uint8_t*>(&nm));
    const float p = static_cast<float>(posterior);
    bam_aux_append(dst, "YP", 'f', 4, reinterpret_cast<const std::uint8_t*>(&p));
    const std::string original = std::string(reader.references()[static_cast<std::size_t>(src->core.tid)]) + ',' +
                                 std::to_string(src->core.pos + 1) + ',' + (was_reverse ? '-' : '+');
    bam_aux_append(dst, "YO", 'Z', static_cast<int>(original.size() + 1),
                   reinterpret_cast<const std::uint8_t*>(original.c_str()));
    return true;
}

// A multimapping mate allocated to its primary alignment: allocated MAPQ, no alternative hits, posterior in YP.
void set_allocated_in_place(BamRecord& record, std::int32_t mapq, double posterior) {
    bam1_t* b = record.handle();
    b->core.qual = static_cast<std::uint8_t>(mapq);
    uint8_t* xa = bam_aux_get(b, "XA");
    if (xa != nullptr) {
        bam_aux_del(b, xa);
    }
    const float p = static_cast<float>(posterior);
    bam_aux_append(b, "YP", 'f', 4, reinterpret_cast<const std::uint8_t*>(&p));
}

struct Decision {
    std::uint16_t cand1 = 0;
    std::uint16_t cand2 = 0;
    double posterior = 0.0;
};

const char* kind_name(Kind k) {
    switch (k) {
        case Kind::UniUni:
            return "unique";
        case Kind::AnchorMulti:
            return "anchor_multi";
        default:
            return "multi_multi";
    }
}

}  // namespace

AllocateResult allocate_multimappers(const AllocateOptions& opt) {
    AllocateResult result;
    auto& counters = result.counters;
    if (opt.bin_size <= 0) {
        throw std::runtime_error("--binSize must be positive");
    }
    const std::int64_t min_distance = opt.min_distance >= 0 ? opt.min_distance : 2 * opt.bin_size;

    GroupReader reader1(opt.mate1, opt.threads);
    GroupReader reader2(opt.mate2, opt.threads);
    const std::vector<std::string>& names = reader1.reader().references();
    if (names != reader2.reader().references() || reader1.reader().lengths() != reader2.reader().lengths()) {
        throw std::runtime_error("the two mate files have different reference sequences");
    }
    std::vector<std::int32_t> allowed;
    std::unordered_map<std::string, std::int32_t> ids;
    for (std::size_t i = 0; i < names.size(); ++i) {
        ids.emplace(names[i], static_cast<std::int32_t>(i));
    }
    for (const std::string& c : opt.chromosomes) {
        const auto it = ids.find(c);
        if (it == ids.end()) {
            throw std::runtime_error("--chromosomes: '" + c + "' is not a reference of the BAM header");
        }
        allowed.push_back(it->second);
    }

    // ---- search modes and resources -----------------------------------------------------------------
    SelectedResources selected;
    {
        const SelectionRequest& wanted = opt.selection;
        if (!wanted.region_files.empty() || !wanted.problem_files.empty() || !wanted.resources.empty() ||
            !wanted.species.empty()) {
            selected = select_resources(wanted, names, reader1.reader().lengths());
            result.messages = selected.messages;
        }
    }
    if (!selected.sequences.empty() || !selected.classification.empty()) {
        throw std::runtime_error("sequence resources are not used by this tool: the allocation works on the alignments "
                                 "of the aligner (give region resources or BED files)");
    }
    const bool has_regions = selected.has_regions;
    const bool has_problem = selected.has_problem;
    const bool restrict_to_regions = has_regions && opt.regions_mode != "relax";
    if (opt.region_min_support > 0 && !has_regions) {
        throw std::runtime_error("--regionMinSupport needs intervals (--regionsFile or a region resource)");
    }
    if (opt.drop_problem_regions && !has_problem) {
        throw std::runtime_error("--dropProblemRegions needs problem regions (--problemFile or a resource of the role problem)");
    }
    const RegionsByTid region_index(selected.regions, names);
    const RegionsByTid problem_index(selected.problem, names);
    if (has_regions) {
        counters["region_intervals"] = static_cast<std::int64_t>(selected.regions.size());
    }
    if (has_problem) {
        counters["problem_intervals"] = static_cast<std::int64_t>(selected.problem.size());
    }

    // ---- step 3: the candidate alignment pairs of every read pair -------------------------------
    std::vector<PairRow> rows;
    std::unordered_map<std::uint32_t, std::string> multi_names;
    std::vector<std::string> dump_names;  // every read (only with mhic_dir)
    std::vector<PairInfo> multi_pairs;
    std::vector<PairRow> pair_rows;
    std::vector<BamRecord> g1;
    std::vector<BamRecord> g2;
    Scratch scratch;
    std::uint32_t ordinal = 0;
    while (reader1.next(g1)) {
        if (!reader2.next(g2)) {
            throw std::runtime_error("mate file 2 has fewer reads than mate file 1");
        }
        const BamRecord* p1 = primary_of(g1);
        const BamRecord* p2 = primary_of(g2);
        const std::string name1 = g1.front().qname();
        if (name1 != g2.front().qname()) {
            throw std::runtime_error("the mate files are out of step at read pair " + std::to_string(ordinal + 1) + " ('" +
                                     name1 + "' and '" + g2.front().qname() + "')");
        }
        (void)p1;
        (void)p2;
        const std::uint32_t this_ordinal = ordinal++;
        ++counters["pairs"];
        Mate m1 = describe(g1, reader1.reader(), scratch);
        Mate m2 = describe(g2, reader2.reader(), scratch);
        if (opt.best_score_candidates) {
            restrict_to_best_score(m1, opt.score_tolerance);
            restrict_to_best_score(m2, opt.score_tolerance);
        }
        if (!m1.mapped && !m2.mapped) {
            ++counters["both_unmapped"];
            continue;
        }
        if (!m1.mapped || !m2.mapped) {
            ++counters["one_mate_unmapped"];
            continue;
        }
        ++counters["both_mapped"];
        const bool u1 = is_unique(m1, opt.unique_mapq);
        const bool u2 = is_unique(m2, opt.unique_mapq);
        Kind kind;
        if (u1 && u2) {
            kind = Kind::UniUni;
            ++counters["pairs_unique"];
        } else if (is_low_quality_multi(m1, opt.unique_mapq) || is_low_quality_multi(m2, opt.unique_mapq)) {
            ++counters["pairs_low_quality_multi_dropped"];
            continue;
        } else {
            kind = (m1.has_xa && m2.has_xa) ? Kind::MultiMulti : Kind::AnchorMulti;
            ++counters[kind == Kind::MultiMulti ? "pairs_multi_multi" : "pairs_anchor_multi"];
        }
        pair_rows.clear();
        for (std::size_t i1 = 0; i1 < m1.candidates.size(); ++i1) {
            for (std::size_t i2 = 0; i2 < m2.candidates.size(); ++i2) {
                const Candidate& a = m1.candidates[i1];
                const Candidate& b = m2.candidates[i2];
                if (!a.allowed || !b.allowed) {
                    continue;
                }
                const std::int64_t pa = 2 * a.pos + a.alen;
                const std::int64_t pb = 2 * b.pos + b.alen;
                if (a.tid == b.tid && std::llabs(pa - pb) < 2 * min_distance) {
                    continue;
                }
                const std::int64_t ma = bin_mid(pa, opt.bin_size);
                const std::int64_t mb = bin_mid(pb, opt.bin_size);
                if (a.tid == b.tid && ma == mb) {
                    continue;
                }
                const bool a_first = (a.tid == b.tid) ? (pa < pb) : (a.tid < b.tid);
                PairRow r;
                r.read = this_ordinal;
                r.cand1 = static_cast<std::uint16_t>(i1);
                r.cand2 = static_cast<std::uint16_t>(i2);
                if (a_first) {
                    r.chrom1 = a.tid;
                    r.pos1x2 = pa;
                    r.bin1 = ma;
                    r.strand1 = a.reverse ? '-' : '+';
                    r.chrom2 = b.tid;
                    r.pos2x2 = pb;
                    r.bin2 = mb;
                    r.strand2 = b.reverse ? '-' : '+';
                } else {
                    r.chrom1 = b.tid;
                    r.pos1x2 = pb;
                    r.bin1 = mb;
                    r.strand1 = b.reverse ? '-' : '+';
                    r.chrom2 = a.tid;
                    r.pos2x2 = pa;
                    r.bin2 = ma;
                    r.strand2 = a.reverse ? '-' : '+';
                }
                pair_rows.push_back(r);
            }
        }
        bool pair_in_region = false;
        bool pair_in_problem = false;
        const char* skipped = nullptr;
        if (kind != Kind::UniUni && (has_regions || has_problem)) {
            for (const PairRow& r : pair_rows) {
                // the position of an alignment is its start plus half its aligned length
                pair_in_region = pair_in_region || (has_regions && (region_index.contains(r.chrom1, r.pos1x2 / 2) ||
                                                                    region_index.contains(r.chrom2, r.pos2x2 / 2)));
                pair_in_problem = pair_in_problem || (has_problem && (problem_index.contains(r.chrom1, r.pos1x2 / 2) ||
                                                                      problem_index.contains(r.chrom2, r.pos2x2 / 2)));
            }
            if (pair_rows.empty()) {
                // no valid candidate: nothing to allocate, the status stays no_valid_candidate
            } else if (restrict_to_regions && !pair_in_region) {
                skipped = "outside_regions";
            } else if (opt.drop_problem_regions && pair_in_problem) {
                skipped = "problem_region";
            }
        }
        if (kind != Kind::UniUni) {
            if (pair_rows.empty()) {
                ++counters["pairs_multi_without_valid_candidate"];
            } else if (pair_rows.size() == 1) {
                ++counters["pairs_multi_single_valid_candidate"];
            } else {
                ++counters["pairs_multi_several_valid_candidates"];
            }
            multi_names.emplace(this_ordinal, name1);
            multi_pairs.push_back({this_ordinal, kind, static_cast<std::uint16_t>(std::min<std::size_t>(pair_rows.size(), 65535)),
                                   pair_in_region, pair_in_problem, skipped});
            if (skipped != nullptr) {
                // not allocated; the pair stays in the tables of step 4, so that the unique contacts and the prior
                // are those of the run without intervals, and is left out of the EM
                ++counters[std::string("pairs_multi_") + skipped];
            }
        } else if (pair_rows.empty()) {
            ++counters["pairs_unique_dropped"];
        }
        const bool unique_row = pair_rows.size() == 1;
        for (PairRow& r : pair_rows) {
            r.uni = unique_row;
            rows.push_back(r);
        }
        if (!opt.mhic_dir.empty()) {
            if (dump_names.size() <= this_ordinal) {
                dump_names.resize(this_ordinal + 1);
            }
            dump_names[this_ordinal] = name1;
        }
    }
    if (reader2.next(g2)) {
        throw std::runtime_error("mate file 2 has more reads than mate file 1");
    }

    // ---- step 4 ---------------------------------------------------------------------------------
    mhic::TableInput input;
    input.rows = &rows;
    input.chrom_names = &names;
    input.read_names = &multi_names;
    input.allowed_chroms = allowed;
    mhic::Tables tables = mhic::build_tables(input);
    counters["unique_alignment_pairs"] = tables.unique_rows;
    counters["multi_alignment_pairs"] = tables.multi_rows;
    counters["multi_pairs_duplicate_of_unique"] = static_cast<std::int64_t>(tables.duplicate_of_unique.size());
    counters["multi_pairs_reduced_to_one_bin_pair"] = static_cast<std::int64_t>(tables.reduced.size());
    counters["multi_pairs_several_bin_pairs"] = static_cast<std::int64_t>(tables.multi.size());
    counters["unique_bin_pairs"] = static_cast<std::int64_t>(tables.unique.size());

    if (!opt.mhic_dir.empty()) {
        std::error_code ec;
        std::filesystem::create_directories(opt.mhic_dir, ec);
        if (ec) {
            throw std::runtime_error("cannot create --mhicDirectory '" + opt.mhic_dir + "': " + ec.message());
        }
        std::string valid;
        for (const PairRow& r : rows) {
            valid += dump_names[r.read];
            valid += '\t' + names[static_cast<std::size_t>(r.chrom1)] + '\t' + half_text(r.pos1x2) + '\t';
            valid += r.strand1;
            valid += "\tNA\t" + std::to_string(r.bin1) + '\t' + names[static_cast<std::size_t>(r.chrom2)] + '\t' +
                     half_text(r.pos2x2) + '\t';
            valid += r.strand2;
            valid += "\tNA\t" + std::to_string(r.bin2) + '\t';
            valid += (r.chrom1 == r.chrom2) ? half_text(std::llabs(r.pos1x2 - r.pos2x2)) : std::string("InterChrom");
            valid += r.uni ? "\tUNI\n" : "\tMULTI\n";
        }
        std::ofstream(opt.mhic_dir + "/sample.validPairs", std::ios::binary) << valid;
        std::string uni_text;
        for (const mhic::BinPairCount& c : tables.unique) {
            uni_text += names[static_cast<std::size_t>(c.pair.chrom1)] + '\t' + std::to_string(c.pair.bin1) + '\t' +
                        names[static_cast<std::size_t>(c.pair.chrom2)] + '\t' + std::to_string(c.pair.bin2) + '\t' +
                        std::to_string(c.count) + '\n';
        }
        std::ofstream(opt.mhic_dir + "/sample.validPairs.binPairCount.uni", std::ios::binary) << uni_text;
        std::string multi_text;
        for (const mhic::MultiRead& m : tables.multi) {
            for (const BinPair& p : m.pairs) {
                multi_text += multi_names.at(m.read) + '\t' + names[static_cast<std::size_t>(p.chrom1)] + '\t' +
                              std::to_string(p.bin1) + '\t' + names[static_cast<std::size_t>(p.chrom2)] + '\t' +
                              std::to_string(p.bin2) + '\n';
            }
        }
        std::ofstream(opt.mhic_dir + "/sample.validPairs.MULTI.binPair.multi", std::ios::binary) << multi_text;
    }

    // ---- step 5: prior -------------------------------------------------------------------------------
    mhic::Prior prior;
    if (!opt.prior_file.empty()) {
        prior = mhic::read_prior(opt.prior_file);
    } else {
        mhic::PriorOptions po;
        po.resolution = opt.bin_size;
        po.bins = opt.spline_bins;
        po.passes = opt.passes;
        po.low = opt.prior_min_distance >= 0 ? opt.prior_min_distance : opt.bin_size;
        po.up = opt.prior_max_distance;
        std::vector<mhic::ChromBins> chroms;
        for (std::size_t i = 0; i < names.size(); ++i) {
            if (!allowed.empty() && std::find(allowed.begin(), allowed.end(), static_cast<std::int32_t>(i)) == allowed.end()) {
                continue;
            }
            chroms.push_back({static_cast<std::int32_t>(i), names[i], reader1.reader().lengths()[i]});
        }
        mhic::BiasTable bias;
        if (!opt.bias_file.empty()) {
            text::LineReader lines(opt.bias_file);
            std::string line;
            std::vector<double> raw;
            std::vector<std::tuple<std::int32_t, std::int64_t, double>> entries;
            while (lines.next(line)) {
                if (line.empty()) {
                    continue;
                }
                char chrom[256];
                long long mid = 0;
                double value = 0;
                if (std::sscanf(line.c_str(), "%255s %lld %lf", chrom, &mid, &value) != 3) {
                    throw std::runtime_error("bias file: cannot read the line '" + line + "'");
                }
                const auto it = ids.find(chrom);
                if (it == ids.end()) {
                    continue;
                }
                entries.emplace_back(it->second, mid, value);
            }
            for (const auto& [chrom, mid, value] : entries) {
                double b = value;
                if (b < po.bias_low || b > po.bias_high) {
                    b = -1;
                }
                bias[chrom].emplace(mid, b);
            }
        }
        prior = mhic::fit_prior(tables.unique, chroms, opt.bias_file.empty() ? nullptr : &bias, po, opt.threads);
    }
    counters["prior_distances"] = static_cast<std::int64_t>(prior.distance.size());
    counters["prior_outliers_removed"] = prior.outliers;
    if (!opt.out_prefix.empty()) {
        std::ofstream(opt.out_prefix + ".prior.tsv", std::ios::binary) << mhic::format_prior(prior);
    }

    // The pairs that are outside the intervals (--regionsMode restrict) or in a problem region (--dropProblemRegions)
    // are not allocated: they leave the EM, and every status other than the one of the search mode is overwritten below.
    std::unordered_map<std::uint32_t, const char*> skipped_reads;
    for (const PairInfo& info : multi_pairs) {
        if (info.skipped != nullptr) {
            skipped_reads.emplace(info.ordinal, info.skipped);
        }
    }
    if (!skipped_reads.empty()) {
        std::vector<mhic::MultiRead> kept;
        kept.reserve(tables.multi.size());
        for (mhic::MultiRead& m : tables.multi) {
            if (skipped_reads.find(m.read) == skipped_reads.end()) {
                kept.push_back(std::move(m));
            }
        }
        counters["multi_pairs_left_out_of_em"] = static_cast<std::int64_t>(tables.multi.size() - kept.size());
        tables.multi = std::move(kept);
    }

    // ---- derivative chromosomes ----------------------------------------------------------------------
    mhic::Rearrangement rearrangement;
    if (!opt.junctions.empty()) {
        std::function<bool(std::int32_t, std::int64_t)> in_region;
        if (has_regions) {
            in_region = [&](std::int32_t tid, std::int64_t pos) { return region_index.contains(tid, pos); };
        }
        rearrangement = mhic::Rearrangement(
            mhic::load_junctions(opt.junctions, ids, opt.min_support, opt.region_min_support, in_region), opt.derivative_window);
        counters["junctions_used"] = static_cast<std::int64_t>(rearrangement.size());
    }

    // ---- step 6: EM -------------------------------------------------------------------------------------
    mhic::EmOptions eo;
    eo.threshold = opt.threshold;
    eo.threads = opt.threads;
    const mhic::EmResult em = mhic::run_em(tables.multi, tables.unique, names, prior, rearrangement.empty() ? nullptr : &rearrangement, eo);
    counters["em_iterations"] = em.iterations;
    counters["em_total_read_number"] = em.total_read_number;

    // posterior file (the .mHiC format)
    {
        std::string text;
        for (std::size_t r = 0; r < tables.multi.size(); ++r) {
            const std::string& q = multi_names.at(tables.multi[r].read);
            for (std::size_t k = 0; k < em.keys[r].size(); ++k) {
                const BinPair& p = em.keys[r][k];
                text += q + '\t' + names[static_cast<std::size_t>(p.chrom1)] + '\t' + std::to_string(p.bin1) + '\t' +
                        names[static_cast<std::size_t>(p.chrom2)] + '\t' + std::to_string(p.bin2) + '\t' +
                        mhic::python_repr(em.posterior[r][k]) + '\n';
            }
        }
        if (!opt.out_prefix.empty()) {
            std::ofstream(opt.out_prefix + ".posteriors.tsv", std::ios::binary) << text;
        }
    }

    // ---- decisions -----------------------------------------------------------------------------------------
    struct Outcome {
        const char* status = "no_valid_candidate";
        BinPair bins;
        double posterior = 0.0;
        std::uint16_t n_bin_pairs = 0;
        std::uint16_t cand1 = 0;
        std::uint16_t cand2 = 0;
        bool chosen = false;
    };
    std::unordered_map<std::uint32_t, Outcome> outcome;
    const auto first_row = [&](std::uint32_t read, const BinPair& bp, Outcome& o) {
        auto it = std::lower_bound(rows.begin(), rows.end(), read, [](const PairRow& r, std::uint32_t v) { return r.read < v; });
        for (; it != rows.end() && it->read == read; ++it) {
            if (it->chrom1 == bp.chrom1 && it->bin1 == bp.bin1 && it->chrom2 == bp.chrom2 && it->bin2 == bp.bin2) {
                o.cand1 = it->cand1;
                o.cand2 = it->cand2;
                return;
            }
        }
    };
    for (const PairInfo& info : multi_pairs) {
        Outcome o;
        if (info.skipped != nullptr) {
            o.status = info.skipped;
            outcome.emplace(info.ordinal, o);
            continue;
        }
        const auto it = std::lower_bound(rows.begin(), rows.end(), info.ordinal, [](const PairRow& r, std::uint32_t v) { return r.read < v; });
        if (it != rows.end() && it->read == info.ordinal) {
            const auto next = it + 1;
            if (next == rows.end() || next->read != info.ordinal) {
                o.status = "single_valid_candidate";
                o.bins = BinPair{it->chrom1, it->bin1, it->chrom2, it->bin2};
                o.posterior = 1.0;
                o.n_bin_pairs = 1;
                o.cand1 = it->cand1;
                o.cand2 = it->cand2;
                o.chosen = true;
            } else {
                o.status = "not_in_model";
            }
        }
        outcome.emplace(info.ordinal, o);
    }
    for (const std::uint32_t read : tables.duplicate_of_unique) {
        auto it = outcome.find(read);
        if (it != outcome.end() && skipped_reads.find(read) == skipped_reads.end()) {
            it->second.status = "duplicate_of_unique";
        }
    }
    for (const auto& [read, bp] : tables.reduced) {
        if (skipped_reads.find(read) != skipped_reads.end()) {
            continue;
        }
        Outcome& o = outcome[read];
        o.status = "one_bin_pair";
        o.bins = bp;
        o.posterior = 1.0;
        o.n_bin_pairs = 1;
        o.chosen = true;
        first_row(read, bp, o);
    }
    for (std::size_t r = 0; r < tables.multi.size(); ++r) {
        Outcome& o = outcome[tables.multi[r].read];
        o.n_bin_pairs = static_cast<std::uint16_t>(em.keys[r].size());
        std::size_t best = 0;
        for (std::size_t k = 1; k < em.posterior[r].size(); ++k) {
            if (em.posterior[r][k] > em.posterior[r][best]) {
                best = k;
            }
        }
        o.bins = em.keys[r][best];
        o.posterior = em.posterior[r][best];
        if (o.posterior > opt.threshold) {
            o.status = "allocated";
            o.chosen = true;
            first_row(tables.multi[r].read, o.bins, o);
        } else {
            o.status = "ambiguous";
        }
    }
    // table of allocations
    {
        std::string text = "qname\tkind\tvalid_candidates\tbin_pairs\tstatus\tchrom1\tbin1\tchrom2\tbin2\tposterior\tcand_mate1\tcand_mate2";
        if (has_regions) {
            text += "\tin_region";
        }
        if (has_problem) {
            text += "\tin_problem_region";
        }
        text += '\n';
        for (const PairInfo& info : multi_pairs) {
            const Outcome& o = outcome.at(info.ordinal);
            ++counters[std::string("status_") + o.status];
            if (info.kind == Kind::AnchorMulti) {
                ++counters[std::string("anchor_multi_") + o.status];
            }
            text += multi_names.at(info.ordinal) + '\t' + kind_name(info.kind) + '\t' + std::to_string(info.valid) + '\t' +
                    std::to_string(o.n_bin_pairs) + '\t' + o.status;
            if (o.n_bin_pairs > 0) {
                char buffer[64];
                std::snprintf(buffer, sizeof(buffer), "%.6f", o.posterior);
                text += '\t' + names[static_cast<std::size_t>(o.bins.chrom1)] + '\t' + std::to_string(o.bins.bin1) + '\t' +
                        names[static_cast<std::size_t>(o.bins.chrom2)] + '\t' + std::to_string(o.bins.bin2) + '\t' + buffer;
                text += '\t' + (o.chosen ? std::to_string(o.cand1) : std::string("-")) + '\t' +
                        (o.chosen ? std::to_string(o.cand2) : std::string("-"));
            } else {
                text += "\t-\t-\t-\t-\t-\t-\t-";
            }
            if (has_regions) {
                text += info.in_region ? "\t1" : "\t0";
            }
            if (has_problem) {
                text += info.in_problem_region ? "\t1" : "\t0";
            }
            text += '\n';
        }
        if (!opt.out_prefix.empty()) {
            std::ofstream(opt.out_prefix + ".allocations.tsv", std::ios::binary) << text;
        }
    }

    // ---- BAM files ---------------------------------------------------------------------------------------------
    if (opt.write_bam && !opt.out_prefix.empty()) {
        std::unordered_map<std::uint32_t, Decision> decisions;
        for (const auto& [read, o] : outcome) {
            if (o.chosen) {
                decisions.emplace(read, Decision{o.cand1, o.cand2, o.posterior});
            }
        }
        GroupReader in1(opt.mate1, opt.threads);
        GroupReader in2(opt.mate2, opt.threads);
        BamWriterOptions wo;
        wo.threads = opt.threads;
        wo.program_name = "hicAllocateMultimappers";
        wo.program_version = hicx::kVersion;
        BamWriter out1(opt.out_prefix + ".mate1.bam", in1.reader(), wo);
        BamWriter out2(opt.out_prefix + ".mate2.bam", in2.reader(), wo);
        std::uint32_t k = 0;
        std::int64_t moved = 0;
        std::int64_t failed = 0;
        std::int64_t in_place = 0;
        std::int64_t unallocated = 0;
        std::vector<BamRecord> h1;
        std::vector<BamRecord> h2;
        Scratch sc;
        while (in1.next(h1) && in2.next(h2)) {
            const auto dec = decisions.find(k);
            if (dec != decisions.end()) {
                for (int mate = 0; mate < 2; ++mate) {
                    std::vector<BamRecord>& group = mate == 0 ? h1 : h2;
                    const std::uint16_t cand = mate == 0 ? dec->second.cand1 : dec->second.cand2;
                    const std::size_t pi = primary_index(group);
                    if (pi >= group.size()) {
                        continue;
                    }
                    const Mate described = describe(group, (mate == 0 ? in1 : in2).reader(), sc);
                    if (cand == 0) {
                        // Allocated to the primary alignment: the mate stays where it is, a multimapping mate gets
                        // the mapping quality of an allocated mate and loses its alternative hits.
                        if (described.has_xa) {
                            set_allocated_in_place(group[pi], opt.allocated_mapq, dec->second.posterior);
                            ++in_place;
                        }
                        continue;
                    }
                    if (cand >= described.candidates.size()) {
                        ++failed;
                        continue;
                    }
                    BamRecord moved_record;
                    if (relocate(group[pi], described.candidates[cand], dec->second.posterior, opt.allocated_mapq,
                                 (mate == 0 ? in1 : in2).reader(), moved_record)) {
                        group[pi] = std::move(moved_record);
                        ++moved;
                    } else {
                        ++failed;
                    }
                }
            } else if (opt.unallocated_mapq >= 0) {
                for (int mate = 0; mate < 2; ++mate) {
                    std::vector<BamRecord>& group = mate == 0 ? h1 : h2;
                    const std::size_t pi = primary_index(group);
                    if (pi < group.size() && bam_aux_get(group[pi].handle(), "XA") != nullptr) {
                        group[pi].handle()->core.qual = static_cast<std::uint8_t>(opt.unallocated_mapq);
                        ++unallocated;
                    }
                }
            }
            for (const BamRecord& r : h1) {
                out1.write(r);
            }
            for (const BamRecord& r : h2) {
                out2.write(r);
            }
            ++k;
        }
        out1.close();
        out2.close();
        counters["mates_moved"] = moved;
        counters["mates_not_moved_cigar_mismatch"] = failed;
        counters["mates_allocated_in_place"] = in_place;
        counters["mates_unallocated_mapq_set"] = unallocated;
    }

    for (const auto& [key, value] : counters) {
        result.summary += key + '\t' + std::to_string(value) + '\n';
    }
    if (!opt.out_prefix.empty()) {
        std::ofstream(opt.out_prefix + ".summary.tsv", std::ios::binary) << result.summary;
    }
    return result;
}

}  // namespace hicx::sv
