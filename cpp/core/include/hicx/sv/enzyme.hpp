// Ligation motifs and restriction sites per Hi-C enzyme, and the two tests
// that tell a Hi-C ligation from a genomic junction.
//
// A split point of a read is a ligation, not a rearrangement, when
//   (a) a ligation motif lies within +-kMotifWindow bp of the split point in
//       the READ (the cut ends of two fragments joined: for MboI/DpnII
//       GATC + GATC = GATCGATC), or
//   (b) the reference has a restriction site within kSiteTolerance bp of BOTH
//       breakends (the motif was clipped or mismatched in the read).
// Patterns are written with '.' for any base, as in a regular expression, and
// searched anywhere in the text.
//
// The enzymes arima, arima4 (^GATC G^ANTC C^TNAG T^TAA), mboi, dpnii, nlaiii, hindiii and none (Micro-C / Omni-C:
// no motif exists, both tests are off) are available.

#ifndef HICX_SV_ENZYME_HPP
#define HICX_SV_ENZYME_HPP

#include <cstdint>
#include <string>
#include <string_view>
#include <vector>

#include "hicx/sv/chrom_table.hpp"

namespace hicx::sv {

inline constexpr int kMotifWindow = 10;
inline constexpr int kSiteTolerance = 4;

struct Enzyme {
    std::string name;
    std::vector<std::string> ligation;  // empty: test off
    std::vector<std::string> site;      // empty: test off
};

// The names accepted by enzyme_by_name, in documentation order.
[[nodiscard]] const std::vector<std::string>& enzyme_names();
// Throws std::runtime_error for an unknown name.
[[nodiscard]] const Enzyme& enzyme_by_name(const std::string& name);

// True when any pattern ('.' = any base) occurs in text.
[[nodiscard]] bool contains_motif(std::string_view text, const std::vector<std::string>& patterns);

// The split point of two consecutive pieces of a read: floor((a_qe + b_qs) / 2),
// the middle of the gap (or of the overlap) between the end of the first piece
// and the start of the second, as Python's // computes it.
[[nodiscard]] inline std::int64_t split_point(std::int64_t a_qe, std::int64_t b_qs) noexcept {
    const std::int64_t sum = a_qe + b_qs;
    return sum >= 0 ? sum / 2 : -((-sum + 1) / 2);
}

// The read window around a split point: seq[max(0, cut - kMotifWindow) : cut + kMotifWindow].
[[nodiscard]] std::string_view motif_window(std::string_view seq, std::int64_t cut);

// Ligation test (a) at the split point `cut` of a read.
[[nodiscard]] bool has_ligation_motif(const Enzyme& enzyme, std::string_view seq, std::int64_t cut);

// True when `text` is exactly a rotation of a restriction site fill-in of the
// 4 bp ends GATC (MboI, DpnII, Arima) or GANTC (the HinfI part of Arima):
// GATC, ATCG, TCGA, CGAT, GA.T or A.TC ('.' = any base). A 4 bp insertion that
// matches is probably the duplicated end of a ligation, not a variant.
[[nodiscard]] bool is_fill_in_rotation(std::string_view text);

}  // namespace hicx::sv

#endif  // HICX_SV_ENZYME_HPP
