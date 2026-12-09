#include "hicx/sv/walk_evidence.hpp"

#include <algorithm>
#include <cctype>
#include <charconv>
#include <stdexcept>
#include <string_view>

#include "hicx/gz_text.hpp"
#include "hicx/sv/alignment.hpp"

namespace hicx::sv {
namespace {

struct WalkSegment {
    char part = 'r';  // '1' mate 1, '2' mate 2, 'r' long read
    char status = 'u';
    std::int32_t chrom = -1;
    std::int64_t start = -1;
    std::int64_t end = -1;
    char strand = '.';
    bool anchor = false;  // unique, no alternative placement, known chromosome
    char edge_next = '-';
    std::string seq;
};

constexpr std::size_t kColumns = 16;

std::int64_t parse_int(std::string_view text, const std::string& path, std::size_t line) {
    std::int64_t value = 0;
    const auto result = std::from_chars(text.data(), text.data() + text.size(), value);
    if (result.ec != std::errc() || result.ptr != text.data() + text.size()) {
        throw std::runtime_error(path + ": line " + std::to_string(line) + ": '" + std::string(text) +
                                 "' is not an integer");
    }
    return value;
}

char part_code(std::string_view text) {
    if (text == "m1") {
        return '1';
    }
    if (text == "m2") {
        return '2';
    }
    return 'r';
}

WalkJunction make_junction(const WalkSegment& flank, char side) {
    WalkJunction j;
    j.chrom = flank.chrom;
    j.side = side;
    j.pos = static_cast<std::int32_t>(side == 'L' ? flank.end - 1 : flank.start);
    // The strand of the dedup key is that of the segment as sequenced: mate 2 is reversed in the walk.
    Segment s;
    s.chrom = flank.chrom;
    s.rs = flank.start;
    s.re = flank.end;
    const bool plus = flank.strand == '+';
    s.same_strand = flank.part == '2' ? !plus : plus;
    j.dedup = molecule_ends({s});
    return j;
}

std::string oriented(const std::string& seq, char flank_strand) {
    return flank_strand == '-' ? reverse_complement_acgtn(seq) : seq;
}

class MoleculeEvaluator {
  public:
    MoleculeEvaluator(std::int32_t window, std::int32_t min_length,
                      const std::function<bool(std::int32_t, std::int64_t)>& in_region, WalkStats& stats,
                      std::vector<WalkCandidate>& out)
        : window_(window), min_length_(min_length), in_region_(in_region), stats_(stats), out_(out) {}

    void evaluate(std::int64_t molecule, const std::vector<WalkSegment>& segs) {
        ++stats_.molecules;
        for (std::size_t i = 0; i < segs.size(); ++i) {
            const WalkSegment& u = segs[i];
            if (u.status != 'p' || u.seq.size() < static_cast<std::size_t>(min_length_)) {
                continue;
            }
            ++stats_.unplaced_segments;
            const WalkSegment* prev = (i > 0 && segs[i - 1].part == u.part && segs[i - 1].anchor) ? &segs[i - 1] : nullptr;
            const WalkSegment* next =
                (i + 1 < segs.size() && segs[i + 1].part == u.part && segs[i + 1].anchor) ? &segs[i + 1] : nullptr;
            if (prev != nullptr && next != nullptr && prev->chrom == next->chrom && prev->strand == next->strand) {
                // Reference order of the flanks: walk order for +, reversed for -.
                const WalkSegment& left = prev->strand == '+' ? *prev : *next;
                const WalkSegment& right = prev->strand == '+' ? *next : *prev;
                const std::int64_t gap = right.start - left.end;
                if (gap >= -static_cast<std::int64_t>(window_) && gap <= window_ && right.start > left.start &&
                    right.end > left.end) {
                    WalkCandidate c;
                    c.molecule = molecule;
                    c.full_span = true;
                    c.seq = oriented(u.seq, prev->strand);
                    c.junctions.push_back(make_junction(left, 'L'));
                    c.junctions.push_back(make_junction(right, 'R'));
                    push(std::move(c));
                    ++stats_.full_span;
                    continue;
                }
            }
            if (prev != nullptr && prev->edge_next == '=') {
                partial(molecule, u, *prev, prev->strand == '+' ? 'L' : 'R');
            }
            if (next != nullptr && u.edge_next == '=') {
                partial(molecule, u, *next, next->strand == '+' ? 'R' : 'L');
            }
        }
    }

  private:
    void partial(std::int64_t molecule, const WalkSegment& u, const WalkSegment& flank, char side) {
        WalkCandidate c;
        c.molecule = molecule;
        c.seq = oriented(u.seq, flank.strand);
        c.junctions.push_back(make_junction(flank, side));
        push(std::move(c));
        ++stats_.partial;
    }

    void push(WalkCandidate c) {
        for (const WalkJunction& j : c.junctions) {
            if (!in_region_(j.chrom, j.pos)) {
                return;
            }
        }
        out_.push_back(std::move(c));
    }

    std::int32_t window_;
    std::int32_t min_length_;
    const std::function<bool(std::int32_t, std::int64_t)>& in_region_;
    WalkStats& stats_;
    std::vector<WalkCandidate>& out_;
};

}  // namespace

std::vector<WalkCandidate> read_walk_candidates(const std::string& path, const ChromTable& chroms, std::int32_t window,
                                                std::int32_t min_length,
                                                const std::function<bool(std::int32_t, std::int64_t)>& in_region,
                                                WalkStats& stats) {
    text::LineReader reader(path);
    std::string line;
    if (!reader.next(line) || line.rfind("#format=hicexplorer-walks version=1", 0) != 0) {
        throw std::runtime_error(path + ": not a hicexplorer-walks version 1 table");
    }
    if (!reader.next(line) || line.rfind("#molecule_id\t", 0) != 0) {
        throw std::runtime_error(path + ": the column header line is missing");
    }
    std::vector<WalkCandidate> out;
    std::vector<WalkSegment> segs;
    MoleculeEvaluator evaluator(window, min_length, in_region, stats, out);
    std::int64_t current = -1;
    std::size_t line_number = 2;
    while (reader.next(line)) {
        ++line_number;
        if (line.empty() || line[0] == '#') {
            continue;
        }
        std::string_view fields[kColumns];
        std::size_t n = 0;
        std::size_t begin = 0;
        const std::string_view view(line);
        while (n < kColumns) {
            const std::size_t tab = view.find('\t', begin);
            if (tab == std::string_view::npos) {
                fields[n++] = view.substr(begin);
                begin = view.size() + 1;
                break;
            }
            fields[n++] = view.substr(begin, tab - begin);
            begin = tab + 1;
        }
        if (n < kColumns) {
            throw std::runtime_error(path + ": line " + std::to_string(line_number) + " has fewer than 16 columns");
        }
        const std::int64_t molecule = parse_int(fields[0], path, line_number);
        if (molecule != current) {
            if (current >= 0) {
                evaluator.evaluate(current, segs);
            }
            segs.clear();
            current = molecule;
        }
        WalkSegment s;
        s.part = part_code(fields[3]);
        s.status = fields[4] == "unique" ? 'u' : (fields[4] == "multi" ? 'm' : (fields[4] == "unplaced" ? 'p' : '?'));
        if (s.status == '?') {
            throw std::runtime_error(path + ": line " + std::to_string(line_number) + ": unknown status '" +
                                     std::string(fields[4]) + "'");
        }
        s.strand = fields[8].empty() ? '.' : fields[8][0];
        s.edge_next = fields[13].empty() ? '-' : fields[13][0];
        if (s.status == 'u') {
            s.chrom = chroms.id(fields[5]);
            s.start = parse_int(fields[6], path, line_number);
            s.end = parse_int(fields[7], path, line_number);
            s.anchor = s.chrom >= 0 && fields[12] == "." && (s.strand == '+' || s.strand == '-') && s.end > s.start;
        } else if (s.status == 'p' && fields[15] != ".") {
            s.seq.reserve(fields[15].size());
            for (const char c : fields[15]) {
                s.seq.push_back(static_cast<char>(std::toupper(static_cast<unsigned char>(c))));
            }
        }
        segs.push_back(std::move(s));
    }
    if (current >= 0) {
        evaluator.evaluate(current, segs);
    }
    return out;
}

}  // namespace hicx::sv
