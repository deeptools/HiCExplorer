#include "hicx/sv/alignment.hpp"

#include <algorithm>
#include <charconv>
#include <stdexcept>

namespace hicx::sv {
namespace {

bool is_cigar_op(char c) {
    switch (c) {
        case 'M': case 'I': case 'D': case 'N': case 'S': case 'H': case 'P': case '=': case 'X':
            return true;
        default:
            return false;
    }
}

[[noreturn]] void bad(const char* what, std::string_view text) {
    throw std::runtime_error(std::string(what) + ": '" + std::string(text) + "'");
}

std::int64_t to_int(std::string_view text, const char* what) {
    std::int64_t value = 0;
    if (!text.empty() && text.front() == '+') {
        text.remove_prefix(1);
    }
    const auto result = std::from_chars(text.data(), text.data() + text.size(), value);
    if (result.ec != std::errc() || result.ptr != text.data() + text.size()) {
        bad(what, text);
    }
    return value;
}

// Splits on a separator into at most `max_parts` views; false when the text has
// a different number of fields than `exact`.
bool split_exact(std::string_view text, char separator, std::string_view* parts, int exact) {
    int count = 0;
    std::size_t begin = 0;
    while (true) {
        const std::size_t end = text.find(separator, begin);
        if (count >= exact) {
            return false;
        }
        parts[count++] = text.substr(begin, end == std::string_view::npos ? std::string_view::npos
                                                                          : end - begin);
        if (end == std::string_view::npos) {
            break;
        }
        begin = end + 1;
    }
    return count == exact;
}

// Calls visit(hit_text) for every non-empty ';' separated entry, after the
// trailing ';' were removed (Python rstrip(";").split(";")).
template <class Visit>
void for_each_entry(std::string_view text, Visit&& visit) {
    while (!text.empty() && text.back() == ';') {
        text.remove_suffix(1);
    }
    std::size_t begin = 0;
    while (begin <= text.size()) {
        const std::size_t end = text.find(';', begin);
        const std::string_view entry =
            text.substr(begin, end == std::string_view::npos ? std::string_view::npos : end - begin);
        if (!entry.empty()) {
            visit(entry);
        }
        if (end == std::string_view::npos) {
            break;
        }
        begin = end + 1;
    }
}

}  // namespace

CigarExtent cigar_extent(const std::vector<CigarElement>& cigar) {
    CigarExtent out;
    if (cigar.empty()) {
        throw std::runtime_error("record without a CIGAR in the junction caller");
    }
    if (cigar.front().op == 'S' || cigar.front().op == 'H') {
        out.lead = static_cast<std::int32_t>(cigar.front().length);
    }
    for (const CigarElement& e : cigar) {
        switch (e.op) {
            case 'M': case '=': case 'X':
                out.query_length += e.length;
                out.reference_length += e.length;
                break;
            case 'I':
                out.query_length += e.length;
                break;
            case 'D': case 'N':
                out.reference_length += e.length;
                break;
            default:
                break;
        }
    }
    return out;
}

void parse_cigar_text(std::string_view text, std::vector<CigarElement>& out) {
    out.clear();
    std::size_t i = 0;
    while (i < text.size()) {
        std::size_t j = i;
        while (j < text.size() && text[j] >= '0' && text[j] <= '9') {
            ++j;
        }
        if (j > i && j < text.size() && is_cigar_op(text[j])) {
            out.push_back(CigarElement{text[j], static_cast<std::uint32_t>(
                                                    to_int(text.substr(i, j - i), "CIGAR length"))});
            i = j + 1;
        } else {
            i = (j > i ? j : i + 1);
        }
    }
    if (out.empty()) {
        bad("CIGAR without an operation", text);
    }
}

void parse_sa(std::string_view sa, std::vector<SaHit>& out) {
    out.clear();
    for_each_entry(sa, [&](std::string_view entry) {
        std::string_view f[6];
        if (!split_exact(entry, ',', f, 6)) {
            bad("malformed SA hit", entry);
        }
        SaHit hit;
        hit.chrom = f[0];
        hit.pos = to_int(f[1], "SA position") - 1;
        hit.strand = f[2].size() == 1 ? f[2][0] : '?';
        hit.cigar = f[3];
        hit.mapq = static_cast<std::int32_t>(to_int(f[4], "SA mapping quality"));
        out.push_back(hit);
    });
}

void parse_xa(std::string_view xa, std::vector<XaHit>& out) {
    out.clear();
    for_each_entry(xa, [&](std::string_view entry) {
        std::string_view f[4];
        if (!split_exact(entry, ',', f, 4) || f[1].empty()) {
            bad("malformed XA hit", entry);
        }
        XaHit hit;
        hit.chrom = f[0];
        hit.strand = f[1][0];
        hit.pos = to_int(f[1].substr(1), "XA position") - 1;
        hit.cigar = f[2];
        hit.nm = static_cast<std::int32_t>(to_int(f[3], "XA edit distance"));
        out.push_back(hit);
    });
}

void read_segments(const PrimaryAlignment& primary, std::string_view sa, const ChromTable& chroms,
                   std::vector<Segment>& out, std::vector<SaHit>& sa_scratch,
                   std::vector<CigarElement>& cigar_scratch, bool sort) {
    out.clear();
    const CigarExtent main = cigar_extent(*primary.cigar);
    Segment first;
    first.qs = main.lead;
    first.qe = static_cast<std::int32_t>(main.lead + main.query_length);
    first.chrom = primary.chrom;
    first.rs = primary.pos;
    first.re = primary.pos + main.reference_length;
    first.same_strand = true;
    first.mapq = primary.mapq;
    out.push_back(first);
    if (!sa.empty()) {
        parse_sa(sa, sa_scratch);
        const char primary_strand = primary.reverse ? '-' : '+';
        for (const SaHit& hit : sa_scratch) {
            parse_cigar_text(hit.cigar, cigar_scratch);
            const CigarExtent e = cigar_extent(cigar_scratch);
            const std::int32_t chrom = chroms.id(hit.chrom);
            if (chrom < 0) {
                bad("SA tag names a reference that is not in the BAM header", hit.chrom);
            }
            Segment piece;
            piece.qs = e.lead;
            piece.qe = static_cast<std::int32_t>(e.lead + e.query_length);
            piece.same_strand = hit.strand == primary_strand;
            if (!piece.same_strand) {
                const std::int32_t qs = primary.seq_length - piece.qe;
                const std::int32_t qe = primary.seq_length - piece.qs;
                piece.qs = qs;
                piece.qe = qe;
            }
            piece.chrom = chrom;
            piece.rs = hit.pos;
            piece.re = hit.pos + e.reference_length;
            piece.mapq = hit.mapq;
            out.push_back(piece);
        }
    }
    if (sort) {
        std::sort(out.begin(), out.end());
    }
}

std::string reverse_complement_acgtn(std::string_view text) {
    std::string out(text.rbegin(), text.rend());
    for (char& c : out) {
        switch (c) {
            case 'A': c = 'T'; break;
            case 'C': c = 'G'; break;
            case 'G': c = 'C'; break;
            case 'T': c = 'A'; break;
            default: break;  // N and every other letter stay
        }
    }
    return out;
}

}  // namespace hicx::sv
