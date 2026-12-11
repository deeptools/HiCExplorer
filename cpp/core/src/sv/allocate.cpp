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
#include <string_view>
#include <unordered_map>

#include "hicx/bam_file.hpp"
#include "hicx/gz_text.hpp"
#include "hicx/mhic.hpp"
#include "hicx/sv/alignment.hpp"
#include "hicx/sv/region_search.hpp"
#include "hicx/sv/segments.hpp"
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

enum class Kind : std::uint8_t { UniUni, AnchorMulti, MultiMulti, Segment };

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

// ---- molecule walks (--walks) ------------------------------------------------------------------

struct WalkSegment {
    std::int32_t tid = -1;       // -1: unplaced or a chromosome that is not in the BAM header
    std::int64_t start = 0;
    std::int64_t end = 0;
    char strand = '+';
    std::int32_t seg_index = 0;
    std::uint8_t part = 2;       // 0 m1, 1 m2, 2 read
    std::uint8_t status = 0;     // 0 unique, 1 multi, 2 unplaced
    std::string alt;             // XA text or empty
};

struct WalkMolecule {
    std::int64_t id = 0;
    std::string name;
    std::size_t first = 0;
    std::size_t last = 0;        // one past
};

struct WalkTable {
    std::string source;
    std::vector<WalkSegment> segments;
    std::vector<WalkMolecule> molecules;
};

std::vector<std::string_view> split_tabs(const std::string& line) {
    std::vector<std::string_view> out;
    std::size_t begin = 0;
    for (;;) {
        const std::size_t tab = line.find('\t', begin);
        if (tab == std::string::npos) {
            out.emplace_back(line.data() + begin, line.size() - begin);
            return out;
        }
        out.emplace_back(line.data() + begin, tab - begin);
        begin = tab + 1;
    }
}

std::int64_t walk_int(std::string_view text, const char* what) {
    try {
        return std::stoll(std::string(text));
    } catch (const std::exception&) {
        throw std::runtime_error(std::string("--walks: cannot read ") + what + " '" + std::string(text) + "'");
    }
}

WalkTable read_walks(const std::string& path, const std::unordered_map<std::string, std::int32_t>& ids,
                     std::map<std::string, std::int64_t>& counters) {
    WalkTable table;
    text::LineReader lines(path);
    std::string line;
    bool have_header = false;
    std::int64_t last_molecule = -1;
    while (lines.next(line)) {
        if (line.empty()) {
            continue;
        }
        if (line[0] == '#') {
            if (!have_header) {
                if (line.rfind("#format=hicexplorer-walks", 0) != 0) {
                    throw std::runtime_error("--walks: the first line is not '#format=hicexplorer-walks version=1 ...'");
                }
                if (line.find("version=1") == std::string::npos) {
                    throw std::runtime_error("--walks: only version 1 of the walk table is supported");
                }
                const std::size_t at = line.find("source=");
                if (at != std::string::npos) {
                    const std::size_t stop = line.find_first_of(" \t", at);
                    table.source = line.substr(at + 7, stop == std::string::npos ? std::string::npos : stop - at - 7);
                }
                have_header = true;
            }
            continue;
        }
        if (!have_header) {
            throw std::runtime_error("--walks: missing the '#format=hicexplorer-walks' line");
        }
        const std::vector<std::string_view> f = split_tabs(line);
        if (f.size() < 16) {
            throw std::runtime_error("--walks: a row has " + std::to_string(f.size()) + " columns, 16 are required");
        }
        WalkSegment seg;
        const std::int64_t molecule = walk_int(f[0], "molecule_id");
        seg.seg_index = static_cast<std::int32_t>(walk_int(f[2], "seg_index"));
        seg.part = f[3] == "m1" ? 0 : (f[3] == "m2" ? 1 : 2);
        seg.status = f[4] == "unique" ? 0 : (f[4] == "multi" ? 1 : 2);
        if (seg.status != 2) {
            const auto it = ids.find(std::string(f[5]));
            if (it == ids.end()) {
                if (!ids.empty()) {
                    ++counters["walks_segments_unknown_chromosome"];
                }
            } else {
                seg.tid = it->second;
            }
            seg.start = walk_int(f[6], "start");
            seg.end = walk_int(f[7], "end");
        }
        seg.strand = f[8].empty() ? '+' : (f[8][0] == '-' ? '-' : '+');
        if (f[12] != ".") {
            seg.alt = std::string(f[12]);
        }
        if (table.molecules.empty() || molecule != last_molecule) {
            WalkMolecule m;
            m.id = molecule;
            m.name = std::string(f[1]);
            m.first = table.segments.size();
            if (!table.molecules.empty()) {
                table.molecules.back().last = table.segments.size();
            }
            table.molecules.push_back(std::move(m));
            last_molecule = molecule;
        }
        table.segments.push_back(std::move(seg));
    }
    if (!have_header) {
        throw std::runtime_error("--walks: '" + path + "' is empty or not a walk table");
    }
    if (!table.molecules.empty()) {
        table.molecules.back().last = table.segments.size();
    }
    counters["walks_molecules"] = static_cast<std::int64_t>(table.molecules.size());
    counters["walks_segments"] = static_cast<std::int64_t>(table.segments.size());
    for (const WalkSegment& s : table.segments) {
        if (s.status == 0) {
            ++counters[s.alt.empty() ? "walks_segments_unique" : "walks_segments_unique_with_alt"];
        } else if (s.status == 1) {
            ++counters["walks_segments_multi"];
            if (!s.alt.empty()) {
                ++counters["walks_segments_multi_with_alt"];
            }
        } else {
            ++counters["walks_segments_unplaced"];
        }
    }
    return table;
}

// Anchor: a unique segment without alternative placements (the mate rule of the pair model).
bool is_anchor(const WalkSegment& s) { return s.status == 0 && s.alt.empty() && s.tid >= 0; }
// Allocatable: a placed segment with alternative placements.
bool is_allocatable(const WalkSegment& s) { return s.status != 2 && !s.alt.empty() && s.tid >= 0; }

// The primary placement and the XA hits of a segment, in the order of Mate::candidates.
std::vector<Candidate> segment_candidates(const WalkSegment& seg, const std::unordered_map<std::string, std::int32_t>& ids,
                                          Scratch& scratch) {
    std::vector<Candidate> out;
    Candidate c;
    c.tid = seg.tid;
    c.pos = seg.start;
    c.alen = seg.end - seg.start;
    c.reverse = seg.strand == '-';
    out.push_back(c);
    parse_xa(seg.alt, scratch.xa);
    for (const XaHit& hit : scratch.xa) {
        const auto it = ids.find(std::string(hit.chrom));
        if (it == ids.end()) {
            continue;
        }
        parse_cigar_text(hit.cigar, scratch.cigar);
        Candidate h;
        h.tid = it->second;
        h.pos = hit.pos;
        h.alen = cigar_extent(scratch.cigar).reference_length;
        h.reverse = hit.strand == '-';
        h.nm = hit.nm;
        out.push_back(std::move(h));
    }
    return out;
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
        case Kind::Segment:
            return "segment";
        default:
            return "multi_multi";
    }
}


// ---- duplicated or inserted segments (--segments) ---------------------------------------------------------------

enum class SegmentPairType : std::uint8_t { Contact, Within };

// A uniquely mapped read pair with a mate in a segment.
struct SegmentPair {
    std::uint32_t ordinal = 0;
    std::string name;
    std::uint32_t segment = 0;
    SegmentPairType type = SegmentPairType::Contact;
    int mate = 0;                 // 0: mate 1 lies in the segment, 1: mate 2; Within: both
    std::int64_t center = 0;      // reference position of the mate in the segment
    std::int32_t y_tid = -1;      // the other mate
    std::int64_t y_center = 0;
    int anchored = -1;
};

struct SegmentDecision {
    std::uint32_t segment = 0;
    int copy = 0;
    int mate = 0;
    std::int64_t frame_shift = 0;
    double posterior = 1.0;
    bool within = false;
};

// A copy of the record's anchor: the mate lies at the edge of the segment and its supplementary alignment at the
// site of a copy (a read that crosses the junction of that copy). Returns the copy, -1 for none.
int anchored_copy(const BamRecord& record, const BamReader& reader, const Candidate& primary, const DuplicatedSegment& segment,
                  std::int64_t tolerance) {
    const std::string sa = record.tag_string("SA");
    if (sa.empty()) {
        return -1;
    }
    std::vector<SaHit> hits;
    parse_sa(sa, hits);
    std::vector<CigarElement> cigar;
    const std::int64_t primary_end = primary.pos + primary.alen;
    const bool near_start = std::llabs(primary.pos - segment.start) <= tolerance;
    const bool near_end = std::llabs(primary_end - segment.end) <= tolerance;
    for (const SaHit& hit : hits) {
        const std::int32_t tid = reader.tid_of(std::string(hit.chrom));
        if (tid < 0) {
            continue;
        }
        parse_cigar_text(hit.cigar, cigar);
        const std::int64_t hit_end = hit.pos + cigar_extent(cigar).reference_length;
        for (std::size_t c = 1; c < segment.copies.size(); ++c) {
            const SegmentCopy& copy = segment.copies[c];
            if (copy.tid != tid) {
                continue;
            }
            const bool left = hit_end >= copy.cut - tolerance && hit_end <= copy.cut + tolerance;
            const bool right = hit.pos >= copy.cut - tolerance && hit.pos <= copy.cut + tolerance;
            const bool ok = copy.reverse ? ((left && near_end) || (right && near_start)) : ((left && near_start) || (right && near_end));
            if (ok) {
                return static_cast<int>(c);
            }
        }
    }
    return -1;
}

double unit_hash(const std::string& text) {
    std::uint64_t h = 1469598103934665603ULL;
    for (const unsigned char c : text) {
        h ^= c;
        h *= 1099511628211ULL;
    }
    h ^= h >> 33;
    h *= 0xff51afd7ed558ccdULL;
    h ^= h >> 33;
    return static_cast<double>(h >> 11) * (1.0 / 9007199254740992.0);
}

std::size_t draw_copy(const std::vector<double>& probability, const std::string& name) {
    const double u = unit_hash(name);
    double cumulative = 0.0;
    for (std::size_t c = 0; c < probability.size(); ++c) {
        cumulative += probability[c];
        if (u < cumulative) {
            return c;
        }
    }
    return probability.size() - 1;
}

std::string fixed(double value, int digits) {
    char buffer[64];
    std::snprintf(buffer, sizeof(buffer), "%.*f", digits, value);
    return buffer;
}

// A mate of a segment pair placed in the copy: the record at the position of the copy on the derivative
// chromosome, written in the reference frame of the other mate. Returns 1 when moved, 0 when it stays, -1 when it
// cannot be written.
int move_to_copy(const BamRecord& source, const SegmentDecision& dec, const SegmentTable& table, const DerivativeFrame& frame,
                 const std::vector<std::int64_t>& lengths, const BamReader& reader, BamRecord& out) {
    bam1_t* src = source.handle();
    std::vector<CigarElement> cigar;
    source.cigar_into(cigar);
    const std::int64_t alen = cigar_extent(cigar).reference_length;
    const DuplicatedSegment& segment = table.segments[dec.segment];
    const std::size_t copy = static_cast<std::size_t>(dec.copy);
    std::int32_t tid = -1;
    const std::int64_t left = frame.place_interval(dec.segment, copy, src->core.pos, alen, &tid);
    const std::int64_t new_pos = left - dec.frame_shift;
    const bool mirrored = copy > 0 && segment.copies[copy].reverse;
    if (tid == src->core.tid && new_pos == src->core.pos && !mirrored) {
        return 0;
    }
    if (new_pos < 0 || tid < 0 || static_cast<std::size_t>(tid) >= lengths.size() || new_pos + alen > lengths[static_cast<std::size_t>(tid)]) {
        return -1;
    }
    Candidate cand;
    cand.tid = tid;
    cand.pos = new_pos;
    cand.alen = alen;
    cand.reverse = ((src->core.flag & BAM_FREVERSE) != 0) != mirrored;
    std::int64_t nm_tag = 0;
    if (source.tag_int("NM", nm_tag)) {
        cand.nm = static_cast<std::int32_t>(nm_tag);
    }
    if (mirrored) {
        std::reverse(cigar.begin(), cigar.end());
    }
    for (const CigarElement& e : cigar) {
        cand.cigar += std::to_string(e.length);
        cand.cigar += e.op;
    }
    return relocate(source, cand, dec.posterior, src->core.qual, reader, out) ? 1 : -1;
}

}  // namespace

AllocateResult allocate_multimappers(const AllocateOptions& opt) {
    AllocateResult result;
    auto& counters = result.counters;
    if (opt.bin_size <= 0) {
        throw std::runtime_error("--binSize must be positive");
    }
    const std::int64_t min_distance = opt.min_distance >= 0 ? opt.min_distance : 2 * opt.bin_size;

    const bool use_walks = !opt.walks.empty();
    if (opt.mate1.empty() || opt.mate2.empty()) {
        if (!use_walks) {
            throw std::runtime_error("--samFiles is required");
        }
        // Walks without mate files: only the survey of the segments is possible.
        std::map<std::string, std::int64_t> survey;
        const WalkTable only = read_walks(opt.walks, {}, survey);
        std::string text;
        for (const auto& [key, value] : survey) {
            text += key + '\t' + std::to_string(value) + '\n';
        }
        if (!opt.out_prefix.empty()) {
            std::ofstream(opt.out_prefix + ".summary.tsv", std::ios::binary) << text;
        }
        throw std::runtime_error("--walks of source '" + only.source + "' without --samFiles: the allocation uses the Hi-C mate files; " +
                                 std::to_string(survey["walks_segments_multi_with_alt"]) + " of " +
                                 std::to_string(survey["walks_segments_multi"]) + " multi segments carry alternative placements");
    }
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
    RegionSearch search;  // hicx/sv/region_search.hpp: the resolution and the checks every tool shares
    search.select(opt.selection, opt.regions_mode, static_cast<std::int32_t>(opt.region_min_support), opt.drop_problem_regions,
                  false, names, reader1.reader().lengths());
    const SelectedResources& selected = search.selected;
    result.messages = selected.messages;
    if (!selected.sequences.empty() || !selected.classification.empty()) {
        throw std::runtime_error("sequence resources are not used by this tool: the allocation works on the alignments "
                                 "of the aligner (give region resources or BED files)");
    }
    const bool has_regions = search.regions;
    const bool has_problem = search.problem;
    const bool restrict_to_regions = search.restrict;
    const RegionsByTid region_index(selected.regions, names);
    const RegionsByTid problem_index(selected.problem, names);
    if (has_regions) {
        counters["region_intervals"] = static_cast<std::int64_t>(selected.regions.size());
    }
    if (has_problem) {
        counters["problem_intervals"] = static_cast<std::int64_t>(selected.problem.size());
    }

    WalkTable walk;
    struct WalkCursor {
        std::vector<std::size_t> molecules;
        std::size_t used = 0;
    };
    std::unordered_map<std::string, WalkCursor> walk_by_name;
    std::vector<char> handled;  // per walk segment: allocated as the multimapping mate of a read pair
    if (use_walks) {
        walk = read_walks(opt.walks, ids, counters);
        if (walk.source != "hic") {
            std::string text;
            for (const auto& [key, value] : counters) {
                text += key + '\t' + std::to_string(value) + '\n';
            }
            if (!opt.out_prefix.empty()) {
                std::ofstream(opt.out_prefix + ".summary.tsv", std::ios::binary) << text;
            }
            throw std::runtime_error("--walks of source '" + walk.source + "': " +
                                     std::to_string(counters["walks_segments_multi_with_alt"]) + " of " +
                                     std::to_string(counters["walks_segments_multi"]) +
                                     " multi segments carry alternative placements (XA); the allocation of long-read walks is not available");
        }
        handled.assign(walk.segments.size(), 0);
        for (std::size_t i = 0; i < walk.molecules.size(); ++i) {
            walk_by_name[walk.molecules[i].name].molecules.push_back(i);
        }
    }
    struct ExtraAnchor {
        std::int32_t tid;
        std::int64_t pos2;  // start + end
        std::int64_t bin;
    };
    std::unordered_map<std::uint32_t, std::vector<std::pair<BinPair, std::vector<BinPair>>>> row_extras;
    std::unordered_map<std::uint32_t, std::size_t> extra_anchor_count;  // read pair ordinal -> further anchors

    // The intervals decide which multimapping pairs and walk segments are allocated: nullptr, or the status of an
    // item that is left out of the model. A position is the start of the alignment plus half its aligned length.
    const auto region_status = [&](const std::vector<PairRow>& candidates, bool& in_region, bool& in_problem) -> const char* {
        in_region = false;
        in_problem = false;
        if (!has_regions && !has_problem) {
            return nullptr;
        }
        for (const PairRow& r : candidates) {
            in_region = in_region || (has_regions && (region_index.contains(r.chrom1, r.pos1x2 / 2) ||
                                                      region_index.contains(r.chrom2, r.pos2x2 / 2)));
            in_problem = in_problem || (has_problem && (problem_index.contains(r.chrom1, r.pos1x2 / 2) ||
                                                        problem_index.contains(r.chrom2, r.pos2x2 / 2)));
        }
        if (candidates.empty()) {
            return nullptr;  // no valid candidate: nothing to allocate, the status stays no_valid_candidate
        }
        if (restrict_to_regions && !in_region) {
            return "outside_regions";
        }
        if (opt.drop_problem_regions && in_problem) {
            return "problem_region";
        }
        return nullptr;
    };

    // ---- segments: the segments and their copies (--segments, --segmentsFromJunctions) ------------------
    SegmentTable segment_table;
    if (!opt.segments.empty()) {
        segment_table = load_segments(opt.segments, ids);
        for (DuplicatedSegment& seg : segment_table.segments) {
            seg.copies[0].label = names[static_cast<std::size_t>(seg.tid)] + ":" + std::to_string(seg.start) + "-" +
                                  std::to_string(seg.end) + " original";
        }
    }
    if (opt.segments_from_junctions) {
        if (opt.junctions.empty()) {
            throw std::runtime_error("--segmentsFromJunctions needs --junctions");
        }
        DeriveOptions derive;
        derive.min_length = opt.segment_min_length;
        derive.max_length = opt.segment_max_length;
        derive.site_tolerance = opt.segment_site_tolerance;
        SegmentTable derived = derive_segments(mhic::load_junctions(opt.junctions, ids, opt.min_support), names, derive);
        for (DuplicatedSegment& seg : derived.segments) {
            segment_table.segments.push_back(std::move(seg));
        }
    }
    const bool use_segments = !segment_table.empty();
    if (!opt.segments.empty() || opt.segments_from_junctions) {
        counters["segments"] = static_cast<std::int64_t>(segment_table.segments.size());
        std::int64_t sites = 0;
        for (const DuplicatedSegment& seg : segment_table.segments) {
            sites += static_cast<std::int64_t>(seg.copies.size()) - 1;
        }
        counters["segment_copies"] = sites;
    }
    const DerivativeFrame frame(segment_table);
    const SegmentIndex segment_index(segment_table);
    std::vector<SegmentPair> segment_pairs;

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
        std::size_t molecule = walk.molecules.size();
        if (use_walks) {
            const auto found = walk_by_name.find(name1);
            if (found != walk_by_name.end() && found->second.used < found->second.molecules.size()) {
                molecule = found->second.molecules[found->second.used++];
            }
        }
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
        // Walks: the unique segments of the molecule other than the unique mate are further anchors of the
        // multimapping mate.
        std::vector<ExtraAnchor> extras;
        int multi_mate = -1;
        if (use_walks && kind != Kind::UniUni) {
            if (molecule == walk.molecules.size()) {
                ++counters["pairs_without_walk"];
            } else {
                const WalkMolecule& wm = walk.molecules[molecule];
                const auto matches = [&](const WalkSegment& g, int part, const Candidate& c) {
                    return g.part == part && g.tid == c.tid && g.start == c.pos;
                };
                multi_mate = kind == Kind::AnchorMulti ? (m1.has_xa ? 0 : 1) : -1;
                bool found_multi = false;
                std::size_t multi_at = wm.last;  // walk position of the multimapping mate of an anchor_multi pair
                for (std::size_t g = wm.first; g < wm.last; ++g) {
                    const WalkSegment& seg = walk.segments[g];
                    if (m1.has_xa && matches(seg, 0, m1.candidates[0])) {
                        handled[g] = 1;
                        found_multi = true;
                        multi_at = g;
                    }
                    if (m2.has_xa && matches(seg, 1, m2.candidates[0])) {
                        handled[g] = 1;
                        found_multi = true;
                        multi_at = g;
                    }
                }
                if (!found_multi) {
                    ++counters["pairs_multi_segment_not_in_walk"];
                }
                if (kind == Kind::AnchorMulti) {
                    const Candidate& unique_primary = (multi_mate == 0 ? m2 : m1).candidates[0];
                    const int unique_part = multi_mate == 0 ? 1 : 0;
                    std::size_t left = wm.last;
                    std::size_t right = wm.last;
                    if (opt.walk_adjacent_anchors) {
                        for (std::size_t g = wm.first; g < multi_at && multi_at < wm.last; ++g) {
                            if (is_anchor(walk.segments[g])) {
                                left = g;
                            }
                        }
                        for (std::size_t g = wm.last; g-- > multi_at + 1 && multi_at < wm.last;) {
                            if (is_anchor(walk.segments[g])) {
                                right = g;
                            }
                        }
                    }
                    for (std::size_t g = wm.first; g < wm.last; ++g) {
                        const WalkSegment& seg = walk.segments[g];
                        if (!is_anchor(seg) || matches(seg, unique_part, unique_primary)) {
                            continue;
                        }
                        if (opt.walk_adjacent_anchors && g != left && g != right) {
                            continue;
                        }
                        const std::int64_t pos2 = seg.start + seg.end;
                        extras.push_back({seg.tid, pos2, bin_mid(pos2, opt.bin_size)});
                    }
                    if (!extras.empty()) {
                        ++counters["pairs_anchor_multi_with_further_anchors"];
                        extra_anchor_count[this_ordinal] = extras.size();
                    }
                }
            }
        }
        std::vector<std::vector<BinPair>> pair_extra;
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
                std::vector<BinPair> row_extra;
                if (!extras.empty()) {
                    const Candidate& moved = multi_mate == 0 ? a : b;
                    const std::int64_t pc = multi_mate == 0 ? pa : pb;
                    const std::int64_t mc = multi_mate == 0 ? ma : mb;
                    // The distance floor of the pair applies to the two mates only: a further anchor close to a
                    // candidate is evidence for it, and its factor is the prior at the smallest modelled distance.
                    for (const ExtraAnchor& e : extras) {
                        const bool c_first = (moved.tid == e.tid) ? (pc < e.pos2) : (moved.tid < e.tid);
                        row_extra.push_back(c_first ? BinPair{moved.tid, mc, e.tid, e.bin} : BinPair{e.tid, e.bin, moved.tid, mc});
                    }
                }
                const bool a_first = (a.tid == b.tid) ? (pa < pb) : (a.tid < b.tid);
                pair_extra.push_back(std::move(row_extra));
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
        if (use_segments && kind == Kind::UniUni && pair_rows.size() == 1) {
            const Candidate& ca = m1.candidates[0];
            const Candidate& cb = m2.candidates[0];
            const std::int64_t center1 = (2 * ca.pos + ca.alen) / 2;
            const std::int64_t center2 = (2 * cb.pos + cb.alen) / 2;
            const int s1 = segment_index.find(ca.tid, center1);
            const int s2 = segment_index.find(cb.tid, center2);
            if (s1 >= 0 && s2 >= 0 && s1 != s2) {
                ++counters["segment_pairs_between_two_segments_left_in_place"];
            } else if (s1 >= 0 || s2 >= 0) {
                SegmentPair sp;
                sp.ordinal = this_ordinal;
                sp.name = name1;
                if (s1 >= 0 && s2 >= 0) {
                    sp.type = SegmentPairType::Within;
                    sp.mate = 2;
                    sp.segment = static_cast<std::uint32_t>(s1);
                    sp.center = center1;
                } else {
                    const bool first = s1 >= 0;
                    sp.segment = static_cast<std::uint32_t>(first ? s1 : s2);
                    sp.mate = first ? 0 : 1;
                    sp.center = first ? center1 : center2;
                    sp.y_tid = first ? cb.tid : ca.tid;
                    sp.y_center = first ? center2 : center1;
                    const BamRecord* record = first ? p1 : p2;
                    if (record != nullptr && opt.segment_allocation != "uniform") {
                        sp.anchored = anchored_copy(*record, (first ? reader1 : reader2).reader(), first ? ca : cb,
                                                    segment_table.segments[sp.segment], opt.anchor_tolerance);
                    }
                }
                segment_pairs.push_back(std::move(sp));
                ++counters["segment_pairs"];
                continue;
            }
        }
        bool pair_in_region = false;
        bool pair_in_problem = false;
        const char* skipped = nullptr;
        if (kind != Kind::UniUni) {
            skipped = region_status(pair_rows, pair_in_region, pair_in_problem);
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
        for (std::size_t k = 0; k < pair_rows.size(); ++k) {
            PairRow& r = pair_rows[k];
            r.uni = unique_row;
            rows.push_back(r);
            if (!pair_extra[k].empty()) {
                row_extras[this_ordinal].emplace_back(BinPair{r.chrom1, r.bin1, r.chrom2, r.bin2}, std::move(pair_extra[k]));
            }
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

    // ---- walks: the multimapping segments that are not the multimapping mate of a read pair -------------
    // (pieces of a mate after a ligation, segments of molecules without a matching read pair). Their anchors
    // are all unique segments of the molecule.
    struct SegmentItem {
        std::uint32_t ordinal;
        std::size_t molecule;
        std::size_t segment;
        std::size_t n_anchors;
        std::vector<Candidate> candidates;
    };
    std::vector<SegmentItem> segment_items;
    struct SegmentSkipped {
        std::size_t molecule;
        std::size_t segment;
        const char* status;
        std::size_t n_anchors;
        std::size_t n_candidates;
    };
    std::vector<SegmentSkipped> segments_skipped;
    if (use_walks) {
        for (std::size_t mi = 0; mi < walk.molecules.size(); ++mi) {
            const WalkMolecule& wm = walk.molecules[mi];
            std::vector<std::size_t> all_anchors;
            for (std::size_t g = wm.first; g < wm.last; ++g) {
                if (is_anchor(walk.segments[g])) {
                    all_anchors.push_back(g);
                }
            }
            for (std::size_t g = wm.first; g < wm.last; ++g) {
                const WalkSegment& seg = walk.segments[g];
                if (!is_allocatable(seg) || handled[g] != 0) {
                    continue;
                }
                ++counters["walk_segments_allocatable"];
                std::vector<std::size_t> anchors;
                if (opt.walk_adjacent_anchors) {
                    // the nearest unique segment on each side in the walk
                    for (const std::size_t a : all_anchors) {
                        if (a < g) {
                            anchors.assign(1, a);
                        }
                    }
                    for (const std::size_t a : all_anchors) {
                        if (a > g) {
                            anchors.push_back(a);
                            break;
                        }
                    }
                } else {
                    anchors = all_anchors;
                }
                if (anchors.empty()) {
                    ++counters["walk_segments_without_anchor"];
                    segments_skipped.push_back({mi, g, "no_anchor", 0, 0});
                    continue;
                }
                // main anchor: the nearest unique segment in the walk (the earlier one on a tie)
                std::size_t main = anchors.front();
                for (const std::size_t a : anchors) {
                    const auto gap = [&](std::size_t x) { return x > g ? x - g : g - x; };
                    if (gap(a) < gap(main)) {
                        main = a;
                    }
                }
                std::vector<Candidate> cands = segment_candidates(seg, ids, scratch);
                const std::uint32_t this_ordinal = ordinal++;
                pair_rows.clear();
                std::vector<std::vector<BinPair>> pair_extra;
                for (std::size_t ci = 0; ci < cands.size(); ++ci) {
                    const Candidate& c = cands[ci];
                    const std::int64_t pc = 2 * c.pos + c.alen;
                    const std::int64_t mc = bin_mid(pc, opt.bin_size);
                    std::vector<BinPair> row_extra;
                    BinPair main_pair;
                    for (const std::size_t a : anchors) {
                        const WalkSegment& as = walk.segments[a];
                        const std::int64_t pe = as.start + as.end;
                        const std::int64_t me = bin_mid(pe, opt.bin_size);
                        const bool c_first = (c.tid == as.tid) ? (pc < pe) : (c.tid < as.tid);
                        const BinPair bp = c_first ? BinPair{c.tid, mc, as.tid, me} : BinPair{as.tid, me, c.tid, mc};
                        if (a == main) {
                            main_pair = bp;
                        } else {
                            row_extra.push_back(bp);
                        }
                    }
                    const WalkSegment& ms = walk.segments[main];
                    PairRow r;
                    r.read = this_ordinal;
                    r.cand1 = static_cast<std::uint16_t>(ci);
                    r.cand2 = 0;
                    r.chrom1 = main_pair.chrom1;
                    r.chrom2 = main_pair.chrom2;
                    r.bin1 = main_pair.bin1;
                    r.bin2 = main_pair.bin2;
                    const bool c_first = (c.tid == ms.tid) ? (pc < ms.start + ms.end) : (c.tid < ms.tid);
                    r.pos1x2 = c_first ? pc : ms.start + ms.end;
                    r.pos2x2 = c_first ? ms.start + ms.end : pc;
                    r.strand1 = c_first ? (c.reverse ? '-' : '+') : ms.strand;
                    r.strand2 = c_first ? ms.strand : (c.reverse ? '-' : '+');
                    pair_rows.push_back(r);
                    pair_extra.push_back(std::move(row_extra));
                }
                const std::string item_name = wm.name + "#seg" + std::to_string(seg.seg_index);
                multi_names.emplace(this_ordinal, item_name);
                bool segment_in_region = false;
                bool segment_in_problem = false;
                const char* segment_skipped = region_status(pair_rows, segment_in_region, segment_in_problem);
                multi_pairs.push_back({this_ordinal, Kind::Segment, static_cast<std::uint16_t>(std::min<std::size_t>(pair_rows.size(), 65535)),
                                       segment_in_region, segment_in_problem, segment_skipped});
                segment_items.push_back({this_ordinal, mi, g, anchors.size(), std::move(cands)});
                if (pair_rows.empty()) {
                    ++counters["walk_segments_without_valid_candidate"];
                } else if (pair_rows.size() == 1) {
                    ++counters["walk_segments_single_valid_candidate"];
                } else {
                    ++counters["walk_segments_several_valid_candidates"];
                }
                const bool unique_row = pair_rows.size() == 1;
                for (std::size_t k = 0; k < pair_rows.size(); ++k) {
                    PairRow& r = pair_rows[k];
                    r.uni = unique_row;
                    rows.push_back(r);
                    if (!pair_extra[k].empty()) {
                        row_extras[this_ordinal].emplace_back(BinPair{r.chrom1, r.bin1, r.chrom2, r.bin2}, std::move(pair_extra[k]));
                    }
                }
                if (!opt.mhic_dir.empty()) {
                    if (dump_names.size() <= this_ordinal) {
                        dump_names.resize(this_ordinal + 1);
                    }
                    dump_names[this_ordinal] = item_name;
                }
            }
        }
    }

    // ---- step 4 ---------------------------------------------------------------------------------
    mhic::TableInput input;
    input.rows = &rows;
    input.chrom_names = &names;
    input.read_names = &multi_names;
    input.allowed_chroms = allowed;
    mhic::Tables tables = mhic::build_tables(input);
    if (!row_extras.empty()) {
        // Candidates of walk molecules with further anchors.
        for (mhic::MultiRead& read : tables.multi) {
            const auto it = row_extras.find(read.read);
            if (it == row_extras.end()) {
                continue;
            }
            read.extra.assign(read.pairs.size(), {});
            for (std::size_t k = 0; k < read.pairs.size(); ++k) {
                for (const auto& [bins, list] : it->second) {
                    if (bins == read.pairs[k]) {
                        read.extra[k] = list;
                        break;
                    }
                }
            }
        }
    }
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

    // ---- segments: EM over the copies --------------------------------------------------------------------
    std::unordered_map<std::uint32_t, SegmentDecision> segment_decisions;
    if (use_segments) {
        const std::size_t n_segments = segment_table.segments.size();
        std::vector<SegmentPairData> data;
        std::vector<std::size_t> data_of_pair(segment_pairs.size(), 0);
        const bool uniform = opt.segment_allocation == "uniform";
        for (std::size_t i = 0; i < segment_pairs.size(); ++i) {
            const SegmentPair& sp = segment_pairs[i];
            if (sp.type == SegmentPairType::Within) {
                continue;
            }
            SegmentPairData d;
            d.segment = sp.segment;
            d.anchored = sp.anchored;
            const DuplicatedSegment& seg = segment_table.segments[sp.segment];
            d.likelihood.resize(seg.copies.size());
            for (std::size_t c = 0; c < seg.copies.size(); ++c) {
                d.likelihood[c] = uniform ? 1.0
                                          : mhic::prior_at_distance(prior, frame.distance(sp.segment, c, sp.center, sp.y_tid, sp.y_center));
            }
            data_of_pair[i] = data.size();
            data.push_back(std::move(d));
        }
        const SegmentEmResult seg_em = segment_em(data, segment_table, uniform);
        counters["segment_em_iterations"] = seg_em.iterations;

        std::vector<std::vector<std::int64_t>> assigned(n_segments);
        std::vector<std::vector<std::int64_t>> anchored_count(n_segments);
        std::vector<std::int64_t> within_count(n_segments, 0);
        for (std::size_t g = 0; g < n_segments; ++g) {
            assigned[g].assign(segment_table.segments[g].copies.size(), 0);
            anchored_count[g].assign(segment_table.segments[g].copies.size(), 0);
        }
        std::string pair_text = "qname\tsegment\ttype\tcopy\tcopy_label\tposterior\tanchored\tposterior_by_copy\n";
        for (std::size_t i = 0; i < segment_pairs.size(); ++i) {
            const SegmentPair& sp = segment_pairs[i];
            const DuplicatedSegment& seg = segment_table.segments[sp.segment];
            SegmentDecision dec;
            dec.segment = sp.segment;
            dec.mate = sp.mate;
            std::string by_copy;
            std::string type_name;
            if (sp.type == SegmentPairType::Within) {
                // both mates in the segment: no partner outside to tell the copies apart, the copy is drawn with the weights
                const std::vector<double>& w = seg_em.weights[sp.segment];
                dec.copy = static_cast<int>(draw_copy(w, sp.name));
                dec.posterior = w[static_cast<std::size_t>(dec.copy)];
                dec.within = true;
                // the frame of the original locus is its own (the mates stay), the frame of a copy is that of its left flank
                dec.frame_shift = dec.copy == 0 ? frame.shift(seg.tid, sp.center) : frame.site_shift(sp.segment, static_cast<std::size_t>(dec.copy));
                type_name = "within_segment";
                ++within_count[sp.segment];
                for (std::size_t c = 0; c < w.size(); ++c) {
                    by_copy += (c ? "," : "") + fixed(w[c], 4);
                }
                ++counters["segment_pairs_within_segment"];
            } else {
                const std::vector<double>& post = seg_em.posterior[data_of_pair[i]];
                std::size_t best = 0;
                for (std::size_t c = 1; c < post.size(); ++c) {
                    if (post[c] > post[best]) {
                        best = c;
                    }
                }
                if (sp.anchored >= 0) {
                    type_name = "anchored";
                    ++anchored_count[sp.segment][static_cast<std::size_t>(sp.anchored)];
                    ++counters["segment_pairs_anchored"];
                    dec.copy = sp.anchored;
                    dec.posterior = 1.0;
                } else if (post[best] > opt.threshold) {
                    type_name = "allocated";
                    ++counters["segment_pairs_allocated"];
                    dec.copy = static_cast<int>(best);
                    dec.posterior = post[best];
                } else {
                    type_name = "drawn";
                    ++counters["segment_pairs_drawn"];
                    dec.copy = static_cast<int>(draw_copy(post, sp.name));
                    dec.posterior = post[static_cast<std::size_t>(dec.copy)];
                }
                dec.frame_shift = frame.shift(sp.y_tid, sp.y_center);
                for (std::size_t c = 0; c < post.size(); ++c) {
                    by_copy += (c ? "," : "") + fixed(post[c], 4);
                }
            }
            ++assigned[sp.segment][static_cast<std::size_t>(dec.copy)];
            segment_decisions.emplace(sp.ordinal, dec);
            pair_text += sp.name + '\t' + seg.name + '\t' + type_name + '\t' + std::to_string(dec.copy) + '\t' +
                         seg.copies[static_cast<std::size_t>(dec.copy)].label + '\t' + fixed(dec.posterior, 4) + '\t' +
                         std::to_string(sp.anchored) + '\t' + by_copy + '\n';
        }

        // presence test: partners of the segment mates near a site against windows that cannot hold a copy
        const std::vector<std::int64_t>& chrom_lengths = reader1.reader().lengths();
        std::string share_text =
            "segment\tcopy\tlabel\tchrom\tposition\torientation\tpairs_contact\tpairs_anchored\tpairs_assigned\tweight\tratio_to_original\t"
            "estimated_copies\tpairs_near_site\texpected_near_site\tlog10_p\tcall\n";
        const std::int64_t window = opt.segment_test_window;
        for (std::size_t g = 0; g < n_segments; ++g) {
            const DuplicatedSegment& seg = segment_table.segments[g];
            const std::vector<double>& w = seg_em.weights[g];
            std::int64_t n_contact = 0;
            std::vector<std::pair<std::int32_t, std::int64_t>> partners;
            for (const SegmentPair& sp : segment_pairs) {
                if (sp.segment == g && sp.type == SegmentPairType::Contact) {
                    ++n_contact;
                    partners.emplace_back(sp.y_tid, sp.y_center);
                }
            }
            for (std::size_t c = 0; c < seg.copies.size(); ++c) {
                const SegmentCopy& copy = seg.copies[c];
                std::int64_t observed = 0;
                double expected = 0.0;
                double log_p = 0.0;
                const char* call = "-";
                if (c > 0) {
                    const auto count_in = [&](std::int64_t centre) {
                        std::int64_t n = 0;
                        for (const auto& [tid, pos] : partners) {
                            if (tid == copy.tid && pos >= centre - window && pos < centre + window) {
                                ++n;
                            }
                        }
                        return n;
                    };
                    observed = count_in(copy.cut);
                    const std::int64_t chrom_length = chrom_lengths[static_cast<std::size_t>(copy.tid)];
                    std::vector<std::int64_t> centres;
                    const bool same_chrom = copy.tid == seg.tid;
                    const std::int64_t segment_mid = (seg.start + seg.end) / 2;
                    const std::int64_t site_distance = std::llabs(copy.cut - segment_mid);
                    // controls tile the chromosome in steps of the window; on the chromosome of the segment only windows at
                    // 0.5 to 2 times the distance of the site to the segment, because the contacts of the segment decay
                    std::vector<std::pair<std::int64_t, std::int64_t>> ranked;
                    for (std::int64_t centre = window; centre + window <= chrom_length; centre += 2 * window) {
                        if (std::llabs(centre - copy.cut) < 2 * window) {
                            continue;
                        }
                        if (same_chrom) {
                            const std::int64_t d = std::llabs(centre - segment_mid);
                            if (2 * d < site_distance || d > 2 * site_distance) {
                                continue;
                            }
                            ranked.emplace_back(std::llabs(d - site_distance), centre);
                        } else {
                            ranked.emplace_back(std::llabs(centre - copy.cut), centre);
                        }
                    }
                    std::sort(ranked.begin(), ranked.end());
                    for (std::size_t i = 0; i < ranked.size() && centres.size() < 20; ++i) {
                        centres.push_back(ranked[i].second);
                    }
                    std::int64_t total = 0;
                    std::int64_t used = 0;
                    for (const std::int64_t centre : centres) {
                        bool blocked = false;
                        for (const DuplicatedSegment& other : segment_table.segments) {
                            for (const SegmentCopy& oc : other.copies) {
                                if (oc.tid == copy.tid && !oc.original && std::llabs(oc.cut - centre) < 2 * window) {
                                    blocked = true;
                                }
                            }
                            if (other.tid == copy.tid && other.start < centre + window && other.end > centre - window) {
                                blocked = true;
                            }
                        }
                        if (blocked) {
                            continue;
                        }
                        total += count_in(centre);
                        ++used;
                    }
                    expected = used > 0 ? static_cast<double>(total) / static_cast<double>(used) : 0.0;
                    log_p = used > 0 ? poisson_log10_upper_tail(observed, std::max(expected, 0.5)) : 0.0;
                    call = used == 0 ? "no_control" : (log_p < -3.0 && static_cast<double>(observed) >= 2.0 * expected ? "present" : "not_supported");
                }
                const double ratio = w[0] > 0.0 ? w[c] / w[0] : 0.0;
                share_text += seg.name + '\t' + std::to_string(c) + '\t' + copy.label + '\t' + names[static_cast<std::size_t>(copy.tid)] + '\t' +
                              std::to_string(copy.cut) + '\t' + (copy.original ? "." : (copy.reverse ? "-" : "+")) + '\t' +
                              std::to_string(n_contact) + '\t' + std::to_string(anchored_count[g][c]) + '\t' +
                              std::to_string(assigned[g][c]) + '\t' + fixed(w[c], 6) + '\t' + fixed(ratio, 4) + '\t' +
                              fixed(opt.original_copies * ratio, 3) + '\t' + (c > 0 ? std::to_string(observed) : std::string("-")) + '\t' +
                              (c > 0 ? fixed(expected, 2) : std::string("-")) + '\t' + (c > 0 ? fixed(log_p, 2) : std::string("-")) + '\t' + call + '\n';
            }
        }
        if (!opt.out_prefix.empty()) {
            std::ofstream(opt.out_prefix + ".segments.tsv", std::ios::binary) << format_segments(segment_table, names);
            std::ofstream(opt.out_prefix + ".segmentShares.tsv", std::ios::binary) << share_text;
            std::ofstream(opt.out_prefix + ".segmentPairs.tsv", std::ios::binary) << pair_text;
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
            if (info.kind == Kind::Segment) {
                ++counters[std::string("walk_segment_") + o.status];
                continue;
            }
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

    // read pairs whose multimapping mate had further anchors
    if (use_walks && !opt.out_prefix.empty()) {
        std::string text = "qname\tfurther_anchors\n";
        for (const PairInfo& info : multi_pairs) {
            const auto it = extra_anchor_count.find(info.ordinal);
            if (it != extra_anchor_count.end()) {
                text += multi_names.at(info.ordinal) + '\t' + std::to_string(it->second) + '\n';
            }
        }
        std::ofstream(opt.out_prefix + ".walk_pair_anchors.tsv", std::ios::binary) << text;
    }
    // table of the allocations of the walk segments that are not the multimapping mate of a read pair
    if (use_walks) {
        std::string text =
            "molecule_id\tread_name\tseg_index\tstatus\tn_candidates\tn_anchors\tchosen_candidate\tchrom\tstart\tend\tposterior\n";
        const auto emit = [&](std::size_t molecule, std::size_t segment, const char* status, std::size_t n_anchors,
                              std::size_t n_candidates, const Outcome* o, const std::vector<Candidate>* cands) {
            const WalkMolecule& wm = walk.molecules[molecule];
            text += std::to_string(wm.id) + '\t' + wm.name + '\t' + std::to_string(walk.segments[segment].seg_index) + '\t' +
                    status + '\t' + std::to_string(n_candidates) + '\t' + std::to_string(n_anchors);
            if (o != nullptr && o->chosen && cands != nullptr && o->cand1 < cands->size()) {
                const Candidate& c = (*cands)[o->cand1];
                char buffer[64];
                std::snprintf(buffer, sizeof(buffer), "%.6f", o->posterior);
                text += '\t' + std::to_string(o->cand1) + '\t' + names[static_cast<std::size_t>(c.tid)] + '\t' +
                        std::to_string(c.pos) + '\t' + std::to_string(c.pos + c.alen) + '\t' + buffer;
            } else {
                text += "\t-\t-\t-\t-\t-";
            }
            text += '\n';
        };
        // in molecule order: merge the skipped segments and the items by segment index
        std::vector<std::pair<std::size_t, std::size_t>> order;  // (segment, 0 item / 1 skipped), index in the vectors
        std::vector<std::size_t> item_of(walk.segments.size(), static_cast<std::size_t>(-1));
        std::vector<std::size_t> skip_of(walk.segments.size(), static_cast<std::size_t>(-1));
        for (std::size_t i = 0; i < segment_items.size(); ++i) {
            item_of[segment_items[i].segment] = i;
        }
        for (std::size_t i = 0; i < segments_skipped.size(); ++i) {
            skip_of[segments_skipped[i].segment] = i;
        }
        for (std::size_t g = 0; g < walk.segments.size(); ++g) {
            if (item_of[g] != static_cast<std::size_t>(-1)) {
                const SegmentItem& it = segment_items[item_of[g]];
                const Outcome& o = outcome.at(it.ordinal);
                emit(it.molecule, g, o.status, it.n_anchors, it.candidates.size(), &o, &it.candidates);
            } else if (skip_of[g] != static_cast<std::size_t>(-1)) {
                const SegmentSkipped& sk = segments_skipped[skip_of[g]];
                emit(sk.molecule, g, sk.status, sk.n_anchors, sk.n_candidates, nullptr, nullptr);
            }
        }
        if (!opt.out_prefix.empty()) {
            std::ofstream(opt.out_prefix + ".walk_allocations.tsv", std::ios::binary) << text;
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
        std::int64_t segment_moved = 0;
        std::int64_t segment_failed = 0;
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
            } else if (const auto sdec = segment_decisions.find(k); sdec != segment_decisions.end()) {
                for (int mate = 0; mate < 2; ++mate) {
                    if (sdec->second.mate != 2 && sdec->second.mate != mate) {
                        continue;
                    }
                    std::vector<BamRecord>& group = mate == 0 ? h1 : h2;
                    const std::size_t pi = primary_index(group);
                    if (pi >= group.size()) {
                        continue;
                    }
                    BamRecord moved_record;
                    const int status = move_to_copy(group[pi], sdec->second, segment_table, frame, reader1.reader().lengths(),
                                                    (mate == 0 ? in1 : in2).reader(), moved_record);
                    if (status > 0) {
                        group[pi] = std::move(moved_record);
                        ++segment_moved;
                    } else if (status < 0) {
                        ++segment_failed;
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
        if (use_segments) {
            counters["segment_mates_moved"] = segment_moved;
            counters["segment_mates_not_moved_out_of_range"] = segment_failed;
        }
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
