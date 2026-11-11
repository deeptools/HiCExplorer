#include "hicx/vcf_file.hpp"

#include <htslib/hts.h>
#include <htslib/vcf.h>

#include <cstdlib>
#include <stdexcept>

namespace hicx {

VcfReader::VcfReader(const std::string& path) : path_(path) {
    file_ = hts_open(path.c_str(), "r");
    if (file_ == nullptr) {
        throw std::runtime_error("cannot open VCF '" + path + "'");
    }
    header_ = bcf_hdr_read(file_);
    if (header_ == nullptr) {
        hts_close(file_);
        file_ = nullptr;
        throw std::runtime_error("cannot read the VCF header of '" + path + "'");
    }
    record_ = bcf_init();
}

VcfReader::~VcfReader() {
    if (record_ != nullptr) {
        bcf_destroy(record_);
    }
    if (header_ != nullptr) {
        bcf_hdr_destroy(header_);
    }
    if (file_ != nullptr) {
        hts_close(file_);
    }
}

bool VcfReader::read(VcfRecord& record) {
    const int status = bcf_read(file_, header_, record_);
    if (status == -1) {
        return false;
    }
    if (status < 0) {
        throw std::runtime_error("malformed record in VCF '" + path_ + "'");
    }
    bcf_unpack(record_, BCF_UN_STR);
    record.chrom = bcf_hdr_id2name(header_, record_->rid);
    record.pos = record_->pos + 1;
    record.id = std::string(record_->d.id != nullptr ? record_->d.id : ".");
    if (record.id == ".") {
        record.id.clear();
    }
    record.ref = record_->d.allele[0];
    record.alts.clear();
    for (int i = 1; i < record_->n_allele; ++i) {
        record.alts.emplace_back(record_->d.allele[i]);
    }
    return true;
}

bool VcfReader::first_sample_genotype(Genotype& out) {
    out.alleles.clear();
    out.phased = false;
    if (bcf_hdr_nsamples(header_) < 1) {
        return false;
    }
    bcf_unpack(record_, BCF_UN_FMT);
    int* data = nullptr;
    int capacity = 0;
    const int total = bcf_get_genotypes(header_, record_, &data, &capacity);
    if (total <= 0) {
        std::free(data);
        return false;
    }
    const int ploidy = total / bcf_hdr_nsamples(header_);
    bool phased = true;
    for (int i = 0; i < ploidy; ++i) {
        const int value = data[i];
        if (value == bcf_int32_vector_end) {
            break;
        }
        out.alleles.push_back(bcf_gt_is_missing(value) ? -1 : bcf_gt_allele(value));
        if (i >= 1 && !bcf_gt_is_phased(value)) {
            phased = false;
        }
    }
    out.phased = phased && !out.alleles.empty();
    std::free(data);
    return !out.alleles.empty();
}

bool VcfReader::first_sample_int(const char* tag, std::int64_t& out) {
    if (bcf_hdr_nsamples(header_) < 1) {
        return false;
    }
    const int id = bcf_hdr_id2int(header_, BCF_DT_ID, tag);
    if (id < 0 || !bcf_hdr_idinfo_exists(header_, BCF_HL_FMT, id)) {
        return false;
    }
    if (bcf_hdr_id2type(header_, BCF_HL_FMT, id) != BCF_HT_INT) {
        throw std::runtime_error(std::string("FORMAT field ") + tag + " of '" + path_ +
                                 "' is not declared as Integer");
    }
    bcf_unpack(record_, BCF_UN_FMT);
    int* data = nullptr;
    int capacity = 0;
    const int total = bcf_get_format_int32(header_, record_, tag, &data, &capacity);
    bool found = false;
    if (total > 0) {
        const int per_sample = total / bcf_hdr_nsamples(header_);
        if (per_sample >= 1 && data[0] != bcf_int32_missing && data[0] != bcf_int32_vector_end) {
            out = data[0];
            found = true;
        }
    }
    std::free(data);
    return found;
}

}  // namespace hicx
