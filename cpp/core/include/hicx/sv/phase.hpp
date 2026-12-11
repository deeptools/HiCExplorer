// Phased single nucleotide variants and the haplotype votes of Hi-C reads
// (shared by hicStructuralVariantHaplotype and hicHaplotypeContacts).
//
// The phase comes from outside (HapCUT2 with --hic 1 or WhatsHap): a VCF whose
// first sample carries a phased genotype a|b and a phase set PS. A read votes
// for the haplotype whose allele it carries at a phased site; haplotype 1 is the
// allele of the first GT field, haplotype 2 that of the second. Phase sets are
// per chromosome.
//
// In Hi-C the mate is a ligation partner that can lie megabases away, so the
// vote of a read pair reaches phased sites far beyond the read itself.

#ifndef HICX_SV_PHASE_HPP
#define HICX_SV_PHASE_HPP

#include <cstdint>
#include <map>
#include <string>
#include <utility>
#include <vector>

#include "hicx/bam_file.hpp"

namespace hicx::sv {

inline constexpr std::int32_t kMinMapq = 20;

struct PhasedSite {
    std::int64_t pos = 0;  // 0-based
    std::string h1;        // allele on haplotype 1
    std::string h2;
    std::int64_t ps = 0;   // phase set
};

class PhasedSites {
  public:
    // Phased heterozygous SNV records of the first sample (reference and first
    // alternative of one base, a|b with a != b, a PS value). A later record at
    // the same position replaces an earlier one. Records that cannot be used are
    // skipped; skipped() counts those with a genotype of one allele.
    static PhasedSites load(const std::string& vcf_path);

    // Sites of a chromosome sorted by position, nullptr when there are none.
    [[nodiscard]] const std::vector<PhasedSite>* chromosome(const std::string& name) const;
    // First and last site position of a phase set; false when the set is unknown.
    [[nodiscard]] bool span(const std::string& chrom, std::int64_t ps, std::int64_t& lo,
                            std::int64_t& hi) const;
    // Removes the site at a position (the holdout test).
    void erase(const std::string& chrom, std::int64_t pos);
    [[nodiscard]] std::size_t skipped() const noexcept { return skipped_; }
    [[nodiscard]] std::size_t size() const noexcept;

    // The site lists in BAM reference order (nullptr for chromosomes without a
    // site), for lookup by tid.
    [[nodiscard]] std::vector<const std::vector<PhasedSite>*> by_tid(
        const std::vector<std::string>& references) const;

  private:
    std::map<std::string, std::vector<PhasedSite>> sites_;
    std::map<std::pair<std::string, std::int64_t>, std::pair<std::int64_t, std::int64_t>> spans_;
    std::size_t skipped_ = 0;
};

// An alignment record decoded to what the vote code reads.
struct DecodedRead {
    std::int32_t tid = -1;
    std::int64_t start = 0;  // pysam reference_start
    std::int64_t end = 0;    // pysam reference_end
    std::uint16_t flag = 0;
    std::uint8_t mapq = 0;
    std::vector<CigarElement> cigar;
    std::string seq;
    std::vector<std::uint8_t> qual;
    bool has_qual = false;

    void decode(const BamRecord& record);
};

// One vote of a read at a phased site.
struct SiteVote {
    std::int32_t tid = -1;
    std::int64_t ps = 0;
    int hap = 0;  // 1 or 2
    std::int64_t pos = 0;
};

// Votes of the phased sites covered by an aligned base (CIGAR M, = or X) with a
// base quality of at least min_bq (read_votes of the prototype); appended to out.
void read_votes(const DecodedRead& read, const std::vector<PhasedSite>* sites, std::int32_t min_bq,
                std::vector<SiteVote>& out);

// The records the haplotype code uses: primary, mapped, not a duplicate, not
// QC-failed, mapping quality >= 20.
[[nodiscard]] bool usable_read(std::uint16_t flag, std::uint8_t mapq);

// A region such as chr1:1,000-2,000 as the prototype parses it: the numbers
// are used as given (no coordinate shift). Throws std::runtime_error.
struct PlainRegion {
    std::string chrom;
    std::int64_t start = 0;
    std::int64_t end = 0;
};
[[nodiscard]] PlainRegion parse_plain_region(const std::string& text);

// The reader of the current thread for a BAM path (opened with its index on first
// use). Worker threads of parallel_for each get their own handle.
[[nodiscard]] BamReader& thread_bam_reader(const std::string& path);
// Closes the reader of the calling thread.
void release_thread_bam_reader();

}  // namespace hicx::sv

#endif  // HICX_SV_PHASE_HPP
