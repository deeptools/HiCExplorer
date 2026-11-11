// Small indels and tandem duplications (about 3 bp to 1 kb) from Hi-C reads
// (hicFindSmallVariants).
//
// Below the size where the aligner splits a read (SA tag), an event appears as
//   * an insertion or deletion inside one alignment (CIGAR I / D), or
//   * a soft clip at the event boundary whose bases continue elsewhere in the
//     local reference: after a gap (deletion) or before the clip point (tandem
//     duplication, ITD). A clip whose bases match nothing nearby is an
//     insertion of unknown sequence (type INS?).
// Clips at a Hi-C ligation junction (a ligation motif within +-10 bp of the
// clip point in the read) are skipped. Events are keyed by (type, start,
// length), the supporting molecules are collapsed by their outer read ends, and
// the allele fraction is the share of molecules whose read contains the
// mutant junction 20-mer among those that contain the mutant or the reference
// 20-mer around the event.
//
// The BAM must be coordinate sorted and indexed. The work is cut into tasks of
// at most chunk_bp reference bases per region and merged in region and
// position order, so the output is byte-identical for every thread count.

#ifndef HICX_SV_SMALL_VARIANTS_HPP
#define HICX_SV_SMALL_VARIANTS_HPP

#include <cstdint>
#include <string>
#include <vector>

namespace hicx::sv {

struct SmallVariantOptions {
    std::string bam;
    std::string reference;             // indexed FASTA
    std::string enzyme = "arima";
    std::vector<std::string> regions;  // samtools syntax; empty: every reference of the header
    std::int32_t min_length = 3;
    std::int32_t min_support = 2;      // distinct molecules
    unsigned int threads = 4;
    std::int64_t chunk_bp = 8'000'000;
};

struct SmallVariantCall {
    std::string chrom;
    std::int64_t start = 0;  // 0-based
    std::string type;        // DEL, DUP, INS, INS?
    std::int64_t length = 0;
    std::string ins_seq;     // INS only
    std::int64_t support = 0;
    std::int64_t cigar_reads = 0;
    std::int64_t clip_reads = 0;
    std::int64_t ref_reads = 0;  // molecules with the reference 20-mer
    std::int64_t mut_reads = 0;  // molecules with the mutant 20-mer
    std::string flag;            // "ligation_fillin?" or empty
};

struct SmallVariantResult {
    std::vector<SmallVariantCall> calls;  // by decreasing support, ties in order of first appearance
};

[[nodiscard]] SmallVariantResult call_small_variants(const SmallVariantOptions& options);

// Header line and one tab separated line per call.
[[nodiscard]] std::string format_small_variant_table(const SmallVariantResult& result);

}  // namespace hicx::sv

#endif  // HICX_SV_SMALL_VARIANTS_HPP
