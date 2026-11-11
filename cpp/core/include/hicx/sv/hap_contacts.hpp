// Haplotype resolved Hi-C contacts (hicHaplotypeContacts).
//
// Every read pair with both mates in the given regions is labelled by the phased
// SNV alleles it carries (both mates, majority per phase block). A pair whose
// votes fall in one block gets the label "PS:h"; a pair with votes in two blocks
// (the two chromosomes of a translocation) gets "PSa:h|PSb:h". Unlabelled pairs
// are "NA". Contacts are counted in bins of a fixed size, per label, and every
// label with enough pairs is written as its own cool file.

#ifndef HICX_SV_HAP_CONTACTS_HPP
#define HICX_SV_HAP_CONTACTS_HPP

#include <cstdint>
#include <string>
#include <utility>
#include <vector>

namespace hicx::sv {

struct HapContactsOptions {
    std::string bam;  // paired Hi-C BAM with mate fields, indexed
    std::string phased_vcf;
    std::string prefix;
    std::vector<std::string> regions;  // chr:start-end, as given
    std::int64_t resolution = 10000;
    std::vector<std::pair<std::string, std::string>> links;  // region pairs counted per label
    std::int32_t min_bq = 20;
    std::int64_t min_cool = 1000;  // pairs a label needs for its cool file
    std::int64_t chunk_bp = 4'000'000;
    unsigned int threads = 1;
};

struct HapContactsResult {
    // Pairs per label in order of first appearance.
    std::vector<std::pair<std::string, std::int64_t>> totals;
    std::vector<std::string> cool_files;
};

// Writes PREFIX.pixels.tsv, PREFIX.links.tsv and PREFIX.<label>.cool.
HapContactsResult hap_contacts(const HapContactsOptions& options);

}  // namespace hicx::sv

#endif  // HICX_SV_HAP_CONTACTS_HPP
