// VCF and BCF input through htslib, the counterpart of pysam.VariantFile for the
// fields the haplotype tools read: position, alleles, and the genotype and an
// integer FORMAT field (PS) of the first sample.
//
// A reader holds one record at a time. The text or compressed forms (.vcf,
// .vcf.gz, .bcf) are recognised by htslib.

#ifndef HICX_VCF_FILE_HPP
#define HICX_VCF_FILE_HPP

#include <cstdint>
#include <string>
#include <vector>

struct bcf1_t;     // htslib
struct bcf_hdr_t;  // htslib
struct htsFile;    // htslib

namespace hicx {

struct VcfRecord {
    std::string chrom;
    std::int64_t pos = 0;  // 1-based, as in the file
    std::string id;        // empty for "."
    std::string ref;
    std::vector<std::string> alts;  // empty for ALT "."
};

// The genotype of one sample. alleles holds the allele indexes (-1 for a missing
// allele). phased follows pysam's VariantRecordSample.phased: every allele but
// the first carries the phase bit ("a|b"); a haploid call is phased.
struct Genotype {
    std::vector<int> alleles;
    bool phased = false;
};

class VcfReader {
  public:
    // Throws std::runtime_error when the file cannot be opened.
    explicit VcfReader(const std::string& path);
    ~VcfReader();
    VcfReader(const VcfReader&) = delete;
    VcfReader& operator=(const VcfReader&) = delete;

    // Next record; false at the end of the file. Throws on a malformed record.
    bool read(VcfRecord& record);

    // GT of the first sample of the current record. False when the file has no
    // sample or the record no GT.
    bool first_sample_genotype(Genotype& out);
    // An integer FORMAT field of the first sample of the current record. False
    // when the field is absent or missing ("."); throws when the header declares
    // it with another type.
    bool first_sample_int(const char* tag, std::int64_t& out);

  private:
    htsFile* file_ = nullptr;
    bcf_hdr_t* header_ = nullptr;
    bcf1_t* record_ = nullptr;
    std::string path_;
    std::vector<std::int32_t> buffer_;
};

}  // namespace hicx

#endif  // HICX_VCF_FILE_HPP
