#include "hicx/sv/chain.hpp"

#include <algorithm>
#include <cctype>
#include <cstdio>
#include <cstdlib>
#include <map>
#include <set>
#include <stdexcept>
#include <tuple>
#include <unordered_map>
#include <unordered_set>

#include "hicx/bam_file.hpp"
#include "hicx/gz_text.hpp"
#include "hicx/parallel.hpp"
#include "hicx/sv/phase.hpp"

namespace hicx::sv {
namespace {

constexpr std::int64_t kWin = 50'000;
constexpr int kShifts[6] = {-4, -3, -2, 2, 3, 4};
constexpr std::int32_t kContactMapq = 30;

struct Breakend {
    std::string chrom;
    std::int64_t pos = 0;
    char side = 'L';
    friend bool operator<(const Breakend& a, const Breakend& b) {
        return std::tie(a.chrom, a.pos, a.side) < std::tie(b.chrom, b.pos, b.side);
    }
    friend bool operator==(const Breakend& a, const Breakend& b) {
        return a.chrom == b.chrom && a.pos == b.pos && a.side == b.side;
    }
};

struct Junction {
    Breakend a;
    Breakend b;
    std::int64_t support = 0;
    [[nodiscard]] const Breakend& end(int e) const { return e == 0 ? a : b; }
};

using EndRef = std::pair<std::size_t, int>;  // (junction, end)

struct End {
    std::int64_t pos;
    char side;
    std::size_t junction;
    int end;
    friend bool operator<(const End& a, const End& b) {
        return std::tie(a.pos, a.side, a.junction, a.end) < std::tie(b.pos, b.side, b.junction, b.end);
    }
};

struct Candidate {
    std::string chrom;
    std::int64_t pr = 0;
    std::int64_t pl = 0;
    EndRef je1;
    EndRef je2;
    Breakend A;
    Breakend B;
};

struct Scored {
    double enrich = 0;
    std::int64_t rr = 0;
    double ctrl = 0;
    Candidate c;
    std::int64_t expected = 0;
    std::int64_t molecules = 0;
    std::int64_t molecule_bp = 0;
    bool molecule_ok = false;
};

std::vector<std::string> split_tab(const std::string& line) {
    std::vector<std::string> f;
    std::size_t start = 0;
    for (;;) {
        const std::size_t at = line.find('\t', start);
        if (at == std::string::npos) {
            f.push_back(line.substr(start));
            return f;
        }
        f.push_back(line.substr(start, at - start));
        start = at + 1;
    }
}

std::int64_t to_int(const std::string& text, const std::string& path) {
    try {
        std::size_t used = 0;
        const std::int64_t v = std::stoll(text, &used);
        if (used != text.size()) {
            throw std::invalid_argument("trailing");
        }
        return v;
    } catch (const std::exception&) {
        throw std::runtime_error("not an integer: '" + text + "' in " + path);
    }
}

bool all_digits(const std::string& s) {
    return !s.empty() && std::all_of(s.begin(), s.end(), [](unsigned char c) { return std::isdigit(c) != 0; });
}

std::vector<Junction> load_calls(const std::vector<std::string>& paths, std::int32_t min_support,
                                 const RegionSet* regions = nullptr, std::int32_t lowered_support = 0) {
    std::vector<Junction> js;
    for (const std::string& path : paths) {
        text::LineReader lines(path);
        std::string line;
        while (lines.next(line)) {
            if (line.empty() || line[0] == '#' || line.rfind("chrom1", 0) == 0) {
                continue;
            }
            const std::vector<std::string> f = split_tab(line);
            if (f.size() < 8) {
                throw std::runtime_error("junction table '" + path + "': a line has fewer than 8 columns");
            }
            std::int32_t threshold = min_support;
            if (regions != nullptr && lowered_support > 0 &&
                (regions->contains(f[0], to_int(f[1], path)) || regions->contains(f[3], to_int(f[4], path)))) {
                threshold = std::min(threshold, lowered_support);
            }
            if (to_int(f[7], path) < threshold) {
                continue;
            }
            if (f.size() > 11 && all_digits(f[10]) && (to_int(f[10], path) > 3 || to_int(f[11], path) > 3)) {
                continue;  // hub breakend (ligation / repeat)
            }
            Junction j;
            j.a = Breakend{f[0], to_int(f[1], path), f[2].empty() ? 'L' : f[2][0]};
            j.b = Breakend{f[3], to_int(f[4], path), f[5].empty() ? 'L' : f[5][0]};
            j.support = to_int(f[7], path);
            bool duplicate = false;
            const std::size_t from = js.size() > 50 ? js.size() - 50 : 0;
            for (std::size_t k = from; k < js.size() && !duplicate; ++k) {
                const Junction& x = js[k];
                duplicate = std::llabs(j.a.pos - x.a.pos) < 20 && std::llabs(j.b.pos - x.b.pos) < 20 &&
                            j.a.chrom == x.a.chrom && j.b.chrom == x.b.chrom;
            }
            if (!duplicate) {
                js.push_back(std::move(j));
            }
        }
    }
    return js;
}

// Mate positions of the reads in one window, per mate chromosome, sorted.
struct Mates {
    std::vector<std::vector<std::int64_t>> pos;  // by tid

    [[nodiscard]] std::int64_t count(std::int32_t tid, std::int64_t lo, std::int64_t hi) const {
        if (tid < 0) {
            return 0;
        }
        const auto& v = pos[static_cast<std::size_t>(tid)];
        return std::lower_bound(v.begin(), v.end(), hi) - std::lower_bound(v.begin(), v.end(), lo);
    }
};

std::pair<std::int64_t, std::int64_t> retained(std::int64_t pos, char side) {
    return side == 'L' ? std::make_pair(pos - kWin, pos + 1) : std::make_pair(pos, pos + kWin);
}

bool informative(const Candidate& c) {
    return !(c.A.chrom == c.B.chrom && std::llabs(c.A.pos - c.B.pos) < 4 * kWin);
}


// ---- Molecule evidence -------------------------------------------------------------------

constexpr std::uint32_t kNoCall = 0xFFFFFFFFu;

// One observation of two calls on one molecule (walk table).
struct WalkObs {
    std::uint32_t source = 0;
    std::int64_t molecule = 0;
    std::uint32_t first = kNoCall;  // call met first in walk order
    std::int32_t segments = 0;      // segments between the two junction edges
    std::int64_t bp = 0;            // aligned bases of those segments
    std::string chrom;              // segments == 1 only
    std::int64_t start = 0;
    std::int64_t end = 0;
    char strand = '.';
};

// A line of junction_pairs.tsv.
struct AggObs {
    std::uint32_t source = 0;
    std::int64_t molecules = 0;
    std::int64_t segments = 0;
    std::int64_t bp = 0;
};

struct MoleculeEvidence {
    std::unordered_map<std::uint64_t, std::vector<WalkObs>> walk;
    std::unordered_map<std::uint64_t, std::vector<AggObs>> agg;
    std::size_t sources = 0;
    [[nodiscard]] bool any() const { return sources != 0; }
};

std::uint64_t pair_key(std::size_t a, std::size_t b) {
    if (a > b) {
        std::swap(a, b);
    }
    return (static_cast<std::uint64_t>(a) << 32) | static_cast<std::uint64_t>(b);
}

bool ends_with(const std::string& s, const std::string& suffix) {
    return s.size() >= suffix.size() && s.compare(s.size() - suffix.size(), suffix.size(), suffix) == 0;
}

// PREFIX.junctions.tsv next to PREFIX.junction_pairs.tsv / PREFIX.walks.tsv[.gz].
std::string sibling_junctions(const std::string& path) {
    for (const char* suffix : {".junction_pairs.tsv", ".walks.tsv.gz", ".walks.tsv"}) {
        if (ends_with(path, suffix)) {
            return path.substr(0, path.size() - std::string(suffix).size()) + ".junctions.tsv";
        }
    }
    throw std::runtime_error("cannot derive the junction table of '" + path +
                             "'; pass --moleculeJunctions (one table per --junctionPairs / --walks input)");
}

struct CallEnd {
    std::int64_t pos;
    char side;
    std::size_t call;
    int end;
};

// Calls by breakend, per chromosome sorted by position, to match the junctions of hicMoleculeWalks.
using CallIndex = std::map<std::string, std::vector<CallEnd>>;

CallIndex index_calls(const std::vector<Junction>& js) {
    CallIndex index;
    for (std::size_t i = 0; i < js.size(); ++i) {
        for (int e = 0; e < 2; ++e) {
            index[js[i].end(e).chrom].push_back(CallEnd{js[i].end(e).pos, js[i].end(e).side, i, e});
        }
    }
    for (auto& [chrom, v] : index) {
        std::sort(v.begin(), v.end(), [](const CallEnd& a, const CallEnd& b) {
            return std::tie(a.pos, a.side, a.call, a.end) < std::tie(b.pos, b.side, b.call, b.end);
        });
    }
    return index;
}

// Junction id of hicMoleculeWalks -> index of the call whose two breakends lie within `tolerance` bp,
// on the same sides (in either order). The nearest call wins; -1 (kNoCall) without a match.
std::unordered_map<std::string, std::uint32_t> match_junctions(const std::string& path, const std::vector<Junction>& js,
                                                               const CallIndex& index, std::int64_t tolerance) {
    std::unordered_map<std::string, std::uint32_t> call_of;
    text::LineReader lines(path);
    std::string line;
    std::size_t id_column = 12;
    while (lines.next(line)) {
        if (line.empty() || line[0] == '#') {
            continue;
        }
        const std::vector<std::string> f = split_tab(line);
        if (f[0] == "chrom1") {
            for (std::size_t k = 0; k < f.size(); ++k) {
                if (f[k] == "id") {
                    id_column = k;
                }
            }
            continue;
        }
        if (f.size() <= id_column || f.size() < 6) {
            throw std::runtime_error("junction table '" + path + "': a line has no id column");
        }
        const std::int64_t p1 = to_int(f[1], path);
        const std::int64_t p2 = to_int(f[4], path);
        const char s1 = f[2].empty() ? 'L' : f[2][0];
        const char s2 = f[5].empty() ? 'L' : f[5][0];
        const auto it = index.find(f[0]);
        if (it == index.end()) {
            continue;
        }
        std::uint32_t best = kNoCall;
        std::int64_t best_distance = 0;
        const std::vector<CallEnd>& v = it->second;
        auto from = std::lower_bound(v.begin(), v.end(), p1 - tolerance,
                                     [](const CallEnd& e, std::int64_t p) { return e.pos < p; });
        for (; from != v.end() && from->pos <= p1 + tolerance; ++from) {
            if (from->side != s1) {
                continue;
            }
            const Junction& j = js[from->call];
            const Breakend& other = j.end(1 - from->end);
            if (other.chrom != f[3] || other.side != s2 || std::llabs(other.pos - p2) > tolerance) {
                continue;
            }
            const std::int64_t distance = std::llabs(from->pos - p1) + std::llabs(other.pos - p2);
            if (best == kNoCall || distance < best_distance) {
                best = static_cast<std::uint32_t>(from->call);
                best_distance = distance;
            }
        }
        if (best != kNoCall) {
            call_of.emplace(f[id_column], best);
        }
    }
    return call_of;
}

void read_pairs(const std::string& path, std::uint32_t source,
                const std::unordered_map<std::string, std::uint32_t>& call_of, MoleculeEvidence& evidence) {
    text::LineReader lines(path);
    std::string line;
    while (lines.next(line)) {
        if (line.empty() || line[0] == '#' || line.rfind("id1", 0) == 0) {
            continue;
        }
        const std::vector<std::string> f = split_tab(line);
        if (f.size() < 5) {
            throw std::runtime_error("junction pairs '" + path + "': a line has fewer than 5 columns");
        }
        const auto a = call_of.find(f[0]);
        const auto b = call_of.find(f[1]);
        if (a == call_of.end() || b == call_of.end() || a->second == b->second) {
            continue;
        }
        evidence.agg[pair_key(a->second, b->second)].push_back(
            AggObs{source, to_int(f[2], path), to_int(f[3], path), to_int(f[4], path)});
    }
}

struct WalkRow {
    std::string chrom;
    std::int64_t start = 0;
    std::int64_t end = 0;
    char strand = '.';
    bool placed = false;
    std::uint32_t junction = kNoCall;  // call on the edge to the next segment
};

void flush_molecule(std::int64_t molecule, const std::vector<WalkRow>& rows, std::uint32_t source,
                    MoleculeEvidence& evidence) {
    std::vector<std::size_t> at;
    for (std::size_t i = 0; i < rows.size(); ++i) {
        if (rows[i].junction != kNoCall) {
            at.push_back(i);
        }
    }
    // Consecutive called junctions only, as in junction_pairs.tsv: a junction further along the walk is
    // separated from the first by another junction, which would link through that one.
    for (std::size_t p = 0; p + 1 < at.size(); ++p) {
        const std::size_t q = p + 1;
        const std::uint32_t c1 = rows[at[p]].junction;
        const std::uint32_t c2 = rows[at[q]].junction;
        if (c1 == c2) {
            continue;
        }
        WalkObs o;
        o.source = source;
        o.molecule = molecule;
        o.first = c1;
        o.segments = static_cast<std::int32_t>(at[q] - at[p]);
        for (std::size_t s = at[p] + 1; s <= at[q]; ++s) {
            if (rows[s].placed) {
                o.bp += rows[s].end - rows[s].start;
            }
        }
        if (o.segments == 1 && rows[at[p] + 1].placed) {
            const WalkRow& r = rows[at[p] + 1];
            o.chrom = r.chrom;
            o.start = r.start;
            o.end = r.end;
            o.strand = r.strand;
        }
        evidence.walk[pair_key(c1, c2)].push_back(std::move(o));
    }
}

void read_walks(const std::string& path, std::uint32_t source,
                const std::unordered_map<std::string, std::uint32_t>& call_of, MoleculeEvidence& evidence) {
    text::LineReader lines(path);
    std::string line;
    std::vector<WalkRow> rows;
    std::int64_t current = -1;
    bool header_seen = false;
    std::size_t line_number = 0;
    while (lines.next(line)) {
        ++line_number;
        if (line.empty()) {
            continue;
        }
        if (line[0] == '#') {
            if (!header_seen && line.rfind("#format=hicexplorer-walks", 0) == 0) {
                if (line.find("version=1") == std::string::npos) {
                    throw std::runtime_error("walk table '" + path + "': unsupported version (expected version=1)");
                }
                header_seen = true;
            }
            continue;
        }
        if (!header_seen) {
            throw std::runtime_error("walk table '" + path + "': the first line is not '#format=hicexplorer-walks'");
        }
        const std::vector<std::string> f = split_tab(line);
        if (f.size() < 15) {
            throw std::runtime_error("walk table '" + path + "' line " + std::to_string(line_number) +
                                     ": fewer than 15 columns");
        }
        const std::int64_t molecule = to_int(f[0], path);
        if (molecule != current) {
            if (current >= 0) {
                flush_molecule(current, rows, source, evidence);
            }
            rows.clear();
            current = molecule;
        }
        WalkRow row;
        row.placed = f[4] != "unplaced";
        if (row.placed) {
            row.chrom = f[5];
            row.start = to_int(f[6], path);
            row.end = to_int(f[7], path);
            row.strand = f[8].empty() ? '.' : f[8][0];
        }
        if (f[14] != ".") {
            const auto it = call_of.find(f[14]);
            if (it != call_of.end()) {
                row.junction = it->second;
            }
        }
        rows.push_back(std::move(row));
    }
    if (current >= 0) {
        flush_molecule(current, rows, source, evidence);
    }
}

MoleculeEvidence load_evidence(const ChainOptions& options, const std::vector<Junction>& js) {
    MoleculeEvidence evidence;
    const std::size_t inputs = options.junction_pairs.size() + options.walks.size();
    if (inputs == 0) {
        return evidence;
    }
    if (!options.molecule_junctions.empty() && options.molecule_junctions.size() != inputs) {
        throw std::runtime_error("--moleculeJunctions needs one table per --junctionPairs and --walks input (" +
                                 std::to_string(inputs) + ")");
    }
    const CallIndex index = index_calls(js);
    std::map<std::string, std::uint32_t> source_of;  // junction table -> source
    std::vector<std::unordered_map<std::string, std::uint32_t>> matches;
    const auto source_for = [&](std::size_t input, const std::string& input_path) {
        const std::string table =
            options.molecule_junctions.empty() ? sibling_junctions(input_path) : options.molecule_junctions[input];
        const auto [it, added] = source_of.try_emplace(table, static_cast<std::uint32_t>(source_of.size()));
        if (added) {
            matches.push_back(match_junctions(table, js, index, options.match_tolerance));
        }
        return it->second;
    };
    std::size_t input = 0;
    for (const std::string& path : options.junction_pairs) {
        const std::uint32_t s = source_for(input++, path);
        read_pairs(path, s, matches[s], evidence);
    }
    for (const std::string& path : options.walks) {
        const std::uint32_t s = source_for(input++, path);
        read_walks(path, s, matches[s], evidence);
    }
    evidence.sources = source_of.size();
    return evidence;
}

// Molecules that show the candidate: the calls J1 (right-facing breakend at pr) and J2 (left-facing at pl) on
// one molecule with the segment between them inside [pr, pl] (+- tolerance). Walk tables count distinct
// molecules; a junction_pairs line counts its molecules when its median span fits the segment. When the same
// run is given as pairs and walks the larger count is used; different runs add.
void molecule_support(const MoleculeEvidence& evidence, const Candidate& c, std::int64_t tolerance, Scored& s) {
    const std::uint64_t key = pair_key(c.je1.first, c.je2.first);
    const std::int64_t length = c.pl - c.pr;
    std::vector<std::int64_t> walk_count(evidence.sources, 0);
    std::vector<std::int64_t> agg_count(evidence.sources, 0);
    std::vector<std::int64_t> bps;
    const auto walks = evidence.walk.find(key);
    if (walks != evidence.walk.end()) {
        std::vector<std::unordered_set<std::int64_t>> seen(evidence.sources);
        for (const WalkObs& o : walks->second) {
            if (o.segments == 1) {
                if (o.chrom.empty() || o.chrom != c.chrom || o.start < c.pr - tolerance || o.end > c.pl + tolerance) {
                    continue;
                }
                const char expected = o.first == c.je1.first ? '+' : '-';
                if (o.strand != '.' && o.strand != expected) {
                    continue;
                }
            }
            if (seen[o.source].insert(o.molecule).second) {
                ++walk_count[o.source];
                bps.push_back(o.bp);
            }
        }
    }
    const auto aggs = evidence.agg.find(key);
    if (aggs != evidence.agg.end()) {
        for (const AggObs& o : aggs->second) {
            if (o.bp > length + tolerance) {
                continue;
            }
            agg_count[o.source] += o.molecules;
            bps.push_back(o.bp);
        }
    }
    s.molecules = 0;
    for (std::size_t k = 0; k < evidence.sources; ++k) {
        s.molecules += std::max(walk_count[k], agg_count[k]);
    }
    if (!bps.empty()) {
        std::sort(bps.begin(), bps.end());
        s.molecule_bp = bps[bps.size() / 2];
    }
}

}  // namespace

ChainResult chain_junctions(const ChainOptions& options) {
    const bool have_bam = !options.contact_bam.empty();
    const bool molecule_inputs = !options.junction_pairs.empty() || !options.walks.empty();
    if (!have_bam && !molecule_inputs) {
        throw std::runtime_error("--contactBam, --junctionPairs or --walks is required");
    }
    // The header of the contact BAM: the references and lengths for the intervals.
    std::string bam_path = options.contact_bam;
    std::vector<std::string> references;
    SelectedResources selected;
    const SelectionRequest& wanted = options.selection;
    const bool wants_selection = !wanted.region_files.empty() || !wanted.problem_files.empty() ||
                                 !wanted.resources.empty() || !wanted.species.empty();
    if (have_bam) {
        BamReader header(bam_path);
        header.load_index();
        references = header.references();
        if (wants_selection) {
            selected = select_resources(wanted, header.references(), header.lengths());
        }
    } else if (wants_selection) {
        throw std::runtime_error("intervals and resources need --contactBam: the header of the BAM gives the chromosome names "
                                 "and lengths that the intervals are checked against");
    }
    if (options.region_min_support > 0 && !selected.has_regions) {
        throw std::runtime_error("--regionMinSupport needs intervals (--regionsFile or a region resource)");
    }
    if (!selected.sequences.empty() || !selected.classification.empty()) {
        throw std::runtime_error("hicChainStructuralVariants takes region resources only; a sequence resource was given");
    }
    const RegionSet* region_set = selected.has_regions ? &selected.regions : nullptr;
    const RegionSet* problem_set = selected.has_problem ? &selected.problem : nullptr;
    const std::vector<Junction> js = load_calls(options.calls, options.min_support, region_set, options.region_min_support);
    const auto touches = [](const RegionSet* set, const Junction& j) {
        return set != nullptr && (set->contains(j.a.chrom, j.a.pos) || set->contains(j.b.chrom, j.b.pos));
    };
    std::vector<char> junction_in_region(js.size(), 0);
    std::vector<char> junction_in_problem(js.size(), 0);
    for (std::size_t i = 0; i < js.size(); ++i) {
        junction_in_region[i] = touches(region_set, js[i]) ? 1 : 0;
        junction_in_problem[i] = touches(problem_set, js[i]) ? 1 : 0;
    }
    const MoleculeEvidence evidence = load_evidence(options, js);

    // Breakends per chromosome (in order of first appearance), sorted.
    std::vector<std::string> chrom_order;
    std::map<std::string, std::vector<End>> ends;
    for (std::size_t i = 0; i < js.size(); ++i) {
        for (int e = 0; e < 2; ++e) {
            const Breakend& b = js[i].end(e);
            if (ends.find(b.chrom) == ends.end()) {
                chrom_order.push_back(b.chrom);
            }
            ends[b.chrom].push_back(End{b.pos, b.side, i, e});
        }
    }
    std::vector<Candidate> cands;
    for (const std::string& chrom : chrom_order) {
        std::vector<End>& v = ends[chrom];
        std::sort(v.begin(), v.end());
        std::vector<End> rs;
        std::vector<End> ls;
        for (const End& e : v) {
            (e.side == 'R' ? rs : ls).push_back(e);
        }
        for (const End& r : rs) {
            std::size_t k = static_cast<std::size_t>(
                std::upper_bound(ls.begin(), ls.end(), r.pos, [](std::int64_t p, const End& e) { return p < e.pos; }) -
                ls.begin());
            while (k < ls.size() && ls[k].pos - r.pos <= options.max_segment) {
                const End& l = ls[k];
                if (l.junction != r.junction) {
                    Candidate c;
                    c.chrom = chrom;
                    c.pr = r.pos;
                    c.pl = l.pos;
                    c.je1 = {r.junction, r.end};
                    c.je2 = {l.junction, l.end};
                    c.A = js[r.junction].end(1 - r.end);
                    c.B = js[l.junction].end(1 - l.end);
                    cands.push_back(std::move(c));
                }
                ++k;
            }
        }
    }

    // Candidates grouped by their outer breakend A, in order of first appearance.
    std::vector<std::vector<std::size_t>> groups;
    {
        std::map<Breakend, std::size_t> group_of;
        for (std::size_t i = 0; i < cands.size(); ++i) {
            const auto [it, added] = group_of.try_emplace(cands[i].A, groups.size());
            if (added) {
                groups.emplace_back();
            }
            groups[it->second].push_back(i);
        }
    }
    std::vector<std::vector<Scored>> scored_groups(groups.size());
    std::unordered_map<std::string, std::int32_t> tid_of;
    for (std::size_t i = 0; i < references.size(); ++i) {
        tid_of.emplace(references[i], static_cast<std::int32_t>(i));
    }
    const auto tid_for = [&](const std::string& name) {
        const auto it = tid_of.find(name);
        return it == tid_of.end() ? -1 : it->second;
    };
    if (!have_bam) {
        for (std::size_t g = 0; g < groups.size(); ++g) {
            for (const std::size_t ci : groups[g]) {
                Scored s;
                s.c = cands[ci];
                scored_groups[g].push_back(std::move(s));
            }
        }
    }
    parallel_for(have_bam ? groups.size() : 0, std::max(1U, options.threads), [&](std::size_t g) {
        BamReader& bam = thread_bam_reader(bam_path);
        const Breakend& A = cands[groups[g].front()].A;
        const std::int32_t a_tid = tid_for(A.chrom);
        if (a_tid < 0) {
            throw std::runtime_error("'" + A.chrom + "' is not a reference of " + bam_path);
        }
        const auto [lo, hi] = retained(A.pos, A.side);
        Mates m;
        m.pos.resize(references.size());
        bam.fetch(a_tid, std::max<std::int64_t>(0, lo), hi);
        BamRecord record;
        while (bam.read(record)) {
            const std::uint16_t flag = record.flag();
            if ((flag & (0x100 | 0x800 | 0x400)) != 0 || record.mapq() < kContactMapq || (flag & 0x1) == 0 ||
                (flag & 0x8) != 0 || record.pos() < lo) {
                continue;
            }
            std::int64_t mq = 0;
            if (record.tag_int("MQ", mq) && mq < kContactMapq) {
                continue;
            }
            if (record.mate_tid() < 0) {
                continue;
            }
            m.pos[static_cast<std::size_t>(record.mate_tid())].push_back(record.mate_pos());
        }
        for (auto& v : m.pos) {
            std::sort(v.begin(), v.end());
        }
        for (const std::size_t ci : groups[g]) {
            const Candidate& c = cands[ci];
            const std::int32_t b_tid = tid_for(c.B.chrom);
            const auto [blo, bhi] = retained(c.B.pos, c.B.side);
            Scored s;
            s.c = c;
            s.rr = m.count(b_tid, blo, bhi);
            std::int64_t shifted = 0;
            for (const int k : kShifts) {
                shifted += m.count(b_tid, blo + k * kWin, bhi + k * kWin);
            }
            s.ctrl = static_cast<double>(shifted) / 6.0;
            s.enrich = (static_cast<double>(s.rr) + 1.0) / (s.ctrl + 1.0);
            const std::int64_t seg = c.pl - c.pr;
            s.expected = A.side == 'L' ? m.count(a_tid, A.pos + seg, A.pos + seg + kWin)
                                       : m.count(a_tid, A.pos - seg - kWin, A.pos - seg);
            scored_groups[g].push_back(std::move(s));
        }
    });
    if (have_bam) {
        release_thread_bam_reader();
    }

    std::vector<Scored> scored;
    for (auto& g : scored_groups) {
        for (Scored& s : g) {
            scored.push_back(std::move(s));
        }
    }
    if (evidence.any()) {
        for (Scored& s : scored) {
            molecule_support(evidence, s.c, options.match_tolerance, s);
            std::int64_t min_molecules = options.min_pair_molecules;
            if (options.region_min_support > 0 &&
                (junction_in_region[s.c.je1.first] != 0 || junction_in_region[s.c.je2.first] != 0)) {
                min_molecules = std::min<std::int64_t>(min_molecules, options.region_min_support);
            }
            s.molecule_ok = s.molecules >= min_molecules;
        }
    }
    std::stable_sort(scored.begin(), scored.end(), [](const Scored& x, const Scored& y) {
        if (x.molecule_ok != y.molecule_ok) {
            return x.molecule_ok;
        }
        if (x.molecule_ok && x.molecules != y.molecules) {
            return x.molecules > y.molecules;
        }
        const bool ix = informative(x.c);
        const bool iy = informative(y.c);
        if (ix != iy) {
            return ix;
        }
        return x.enrich > y.enrich;
    });

    std::set<EndRef> used;
    std::vector<const Scored*> links;
    std::vector<const char*> link_evidence;
    ChainResult result;
    result.molecule_evidence = evidence.any();
    for (const Scored& s : scored) {
        const Candidate& c = s.c;
        if (used.count(c.je1) != 0 || used.count(c.je2) != 0) {
            continue;
        }
        const char* kind = "contacts";
        if (!have_bam && !s.molecule_ok) {  // no contacts to judge, no molecules: nothing shows the link
            continue;
        }
        std::int64_t min_contacts = options.min_contacts;
        if (options.region_min_support > 0 && (junction_in_region[c.je1.first] != 0 || junction_in_region[c.je2.first] != 0)) {
            min_contacts = std::min<std::int64_t>(min_contacts, options.region_min_support);
        }
        if (informative(c)) {
            const bool contacts_ok =
                have_bam && !(s.enrich < options.min_enrich || s.rr < min_contacts ||
                              static_cast<double>(s.rr) < options.min_expected * static_cast<double>(s.expected));
            if (!contacts_ok && !s.molecule_ok) {
                continue;
            }
            kind = contacts_ok ? (s.molecule_ok ? "both" : "contacts") : "molecules";
        } else {
            if (!s.molecule_ok && c.pl - c.pr < 50) {  // reciprocal overlap, not a segment
                continue;
            }
            kind = s.molecule_ok ? "molecules" : "uninformative";
        }
        used.insert(c.je1);
        used.insert(c.je2);
        links.push_back(&s);
        link_evidence.push_back(kind);
        const std::string k = kind;
        ++(k == "contacts" ? result.links_contacts
                           : k == "molecules" ? result.links_molecules
                                              : k == "both" ? result.links_both : result.links_uninformative);
    }

    result.junctions = js.size();
    result.candidates = cands.size();
    std::string& lt = result.links_table;
    lt = "outer_A\tsegment\tsegment_len\touter_B\tclass\tsupport_A\tsupport_B\trr\tctrl\tenrich\texpected";
    if (selected.has_regions) {
        lt += "\tin_region";
    }
    if (selected.has_problem) {
        lt += "\tin_problem_region";
    }
    lt += evidence.any() ? "\tevidence\tmolecules\tmedian_bp_between\n" : "\n";
    std::vector<std::string> link_rows;  // one per link, in order: the columns up to expected
    std::vector<std::string> link_tails;  // one per link: the columns of the molecule evidence, with the line end
    for (std::size_t li = 0; li < links.size(); ++li) {
        const Scored* sp = links[li];
        const Scored& s = *sp;
        const Candidate& c = s.c;
        std::string cls;
        if (c.A.chrom == c.chrom && c.chrom == c.B.chrom && c.A.pos < c.pr && c.B.pos > c.pl && c.A.side == 'L' &&
            c.B.side == 'R') {
            cls = "adjacent_deletions";
        } else {
            cls = c.pl - c.pr <= options.templated ? "templated_insertion" : "segment_link";
        }
        if (c.A.chrom == c.B.chrom && std::llabs(c.A.pos - c.B.pos) < 4 * kWin) {
            cls += "(contacts_uninformative)";
        }
        char num[64];
        std::string ctrl;
        std::snprintf(num, sizeof num, "%.1f", s.ctrl);
        ctrl = num;
        std::snprintf(num, sizeof num, "%.2f", s.enrich);
        const std::string enrich = num;
        const bool na = !have_bam;
        std::string row = c.A.chrom + ":" + std::to_string(c.A.pos) + c.A.side + "\t" + c.chrom + ":" + std::to_string(c.pr) + "-" +
              std::to_string(c.pl) + "\t" + std::to_string(c.pl - c.pr) + "\t" + c.B.chrom + ":" +
              std::to_string(c.B.pos) + c.B.side + "\t" + cls + "\t" + std::to_string(js[c.je1.first].support) + "\t" +
              std::to_string(js[c.je2.first].support) + "\t" + (na ? "NA" : std::to_string(s.rr)) + "\t" +
              (na ? "NA" : ctrl) + "\t" + (na ? "NA" : enrich) + "\t" + (na ? "NA" : std::to_string(s.expected));
        std::string tail;
        if (evidence.any()) {
            tail = std::string("\t") + link_evidence[li] + "\t" + std::to_string(s.molecules) + "\t" +
                   (s.molecules > 0 ? std::to_string(s.molecule_bp) : std::string("NA"));
        }
        link_rows.push_back(std::move(row));
        link_tails.push_back(std::move(tail) + "\n");
    }

    // Chains: junctions are nodes, links are edges.
    std::vector<std::size_t> adj_order;
    std::map<std::size_t, std::vector<std::pair<std::size_t, std::string>>> adj;
    const auto add = [&](std::size_t from, std::size_t to, const std::string& seg) {
        if (adj.find(from) == adj.end()) {
            adj_order.push_back(from);
        }
        adj[from].emplace_back(to, seg);
    };
    for (const Scored* sp : links) {
        const Candidate& c = sp->c;
        const std::string seg = c.chrom + ":" + std::to_string(c.pr) + "-" + std::to_string(c.pl);
        add(c.je1.first, c.je2.first, seg);
        add(c.je2.first, c.je1.first, seg);
    }
    std::set<std::size_t> seen;
    std::vector<std::pair<std::vector<std::size_t>, std::vector<std::string>>> chains;
    const auto walk = [&](std::size_t start) {
        std::vector<std::size_t> path{start};
        std::vector<std::string> segs;
        std::size_t cur = start;
        bool has_prev = false;
        std::size_t prev = 0;
        seen.insert(start);
        for (;;) {
            const std::pair<std::size_t, std::string>* next = nullptr;
            for (const auto& edge : adj[cur]) {
                if ((!has_prev || edge.first != prev) && seen.count(edge.first) == 0) {
                    next = &edge;
                    break;
                }
            }
            if (next == nullptr) {
                break;
            }
            segs.push_back(next->second);
            path.push_back(next->first);
            seen.insert(next->first);
            prev = cur;
            has_prev = true;
            cur = next->first;
        }
        chains.emplace_back(std::move(path), std::move(segs));
    };
    std::vector<std::size_t> by_degree = adj_order;
    std::stable_sort(by_degree.begin(), by_degree.end(),
                     [&](std::size_t x, std::size_t y) { return adj[x].size() < adj[y].size(); });
    for (const std::size_t start : by_degree) {
        if (seen.count(start) != 0 || adj[start].size() > 1) {
            continue;
        }
        walk(start);
    }
    for (const std::size_t i : adj_order) {  // cycles
        if (seen.count(i) == 0) {
            walk(i);
        }
    }
    std::stable_sort(chains.begin(), chains.end(),
                     [](const auto& x, const auto& y) { return x.first.size() > y.first.size(); });
    // Chains and links of the intervals: in restrict mode a chain is kept, with its links, when one of
    // its junctions has a breakend in an interval.
    const bool restrict_chains = selected.has_regions && options.regions_mode != "relax";
    std::vector<char> keep_chain(chains.size(), 1);
    std::vector<std::size_t> chain_of(js.size(), 0);
    for (std::size_t k = 0; k < chains.size(); ++k) {
        bool any = false;
        for (const std::size_t j : chains[k].first) {
            chain_of[j] = k;
            any = any || junction_in_region[j] != 0;
        }
        if (restrict_chains && !any) {
            keep_chain[k] = 0;
            ++result.chains_outside;
        }
    }
    for (std::size_t i = 0; i < links.size(); ++i) {
        const Candidate& c = links[i]->c;
        if (keep_chain[chain_of[c.je1.first]] == 0) {
            continue;
        }
        lt += link_rows[i];
        if (selected.has_regions) {
            lt += (junction_in_region[c.je1.first] != 0 || junction_in_region[c.je2.first] != 0) ? "\t1" : "\t0";
        }
        if (selected.has_problem) {
            lt += (junction_in_problem[c.je1.first] != 0 || junction_in_problem[c.je2.first] != 0) ? "\t1" : "\t0";
        }
        lt += link_tails[i];
        ++result.links;
    }
    result.region_column = selected.has_regions;
    result.problem_column = selected.has_problem;
    result.messages = selected.messages;
    result.chains = chains.size() - result.chains_outside;
    std::string& ct = result.chains_table;
    ct = "chain\tn_junctions\tjunctions\tsegments";
    if (selected.has_regions) {
        ct += "\tin_region";
    }
    if (selected.has_problem) {
        ct += "\tin_problem_region";
    }
    ct += "\n";
    for (std::size_t k = 0; k < chains.size(); ++k) {
        if (keep_chain[k] == 0) {
            continue;
        }
        std::string jt;
        for (std::size_t n = 0; n < chains[k].first.size(); ++n) {
            const Junction& j = js[chains[k].first[n]];
            if (n != 0) {
                jt += ';';
            }
            jt += j.a.chrom + ":" + std::to_string(j.a.pos) + j.a.side + "|" + j.b.chrom + ":" +
                  std::to_string(j.b.pos) + j.b.side;
        }
        std::string segs;
        for (std::size_t n = 0; n < chains[k].second.size(); ++n) {
            if (n != 0) {
                segs += ';';
            }
            segs += chains[k].second[n];
        }
        ct += "C" + std::to_string(k + 1) + "\t" + std::to_string(chains[k].first.size()) + "\t" + jt + "\t" + segs;
        const auto any_of = [&](const std::vector<char>& flags) {
            return std::any_of(chains[k].first.begin(), chains[k].first.end(),
                               [&](std::size_t j) { return flags[j] != 0; });
        };
        if (selected.has_regions) {
            ct += any_of(junction_in_region) ? "\t1" : "\t0";
        }
        if (selected.has_problem) {
            ct += any_of(junction_in_problem) ? "\t1" : "\t0";
        }
        ct += "\n";
    }
    return result;
}

}  // namespace hicx::sv
