#include "hicx/sv/reference.hpp"

#include <htslib/faidx.h>

#include <algorithm>
#include <cctype>
#include <cstdlib>
#include <stdexcept>

namespace hicx::sv {


ReferenceFasta::ReferenceFasta(const std::string& path) : path_(path) {
    index_ = fai_load(path.c_str());
    if (index_ == nullptr) {
        throw std::runtime_error("could not open the reference FASTA (or build its .fai): " + path);
    }
}

ReferenceFasta::~ReferenceFasta() {
    if (index_ != nullptr) {
        fai_destroy(static_cast<faidx_t*>(index_));
    }
}

bool ReferenceFasta::has(const std::string& name) const {
    return faidx_has_seq(static_cast<faidx_t*>(index_), name.c_str()) != 0;
}

std::int64_t ReferenceFasta::length(const std::string& name) const {
    if (!has(name)) {
        return -1;
    }
    return static_cast<std::int64_t>(faidx_seq_len64(static_cast<faidx_t*>(index_), name.c_str()));
}

void ReferenceFasta::fetch_upper(const std::string& name, std::int64_t start, std::int64_t end,
                                 std::string& out) const {
    out.clear();
    const std::int64_t size = length(name);
    if (size < 0) {
        throw std::runtime_error("reference sequence '" + name + "' is not in " + path_);
    }
    start = std::max<std::int64_t>(start, 0);
    end = std::min(end, size);
    if (start >= end) {
        return;
    }
    hts_pos_t got = 0;
    char* text = faidx_fetch_seq64(static_cast<faidx_t*>(index_), name.c_str(), start, end - 1, &got);
    if (text == nullptr || got < 0) {
        std::free(text);
        throw std::runtime_error("failure when retrieving sequence '" + name + "' from " + path_);
    }
    out.assign(text, static_cast<std::size_t>(got));
    std::free(text);
    for (char& c : out) {
        c = (c >= 'a' && c <= 'z') ? static_cast<char>(c - ('a' - 'A')) : c;  // ASCII upper()
    }
}

ReferenceFasta::Block ReferenceFasta::block_containing(const std::string& name, std::int64_t start,
                                                       std::int64_t end) {
    constexpr std::int64_t kBoundary = 1'000'000;
    constexpr std::int64_t kBlock = 4'000'000;
    const std::int64_t size = length(name);
    if (size < 0) {
        throw std::runtime_error("reference sequence '" + name + "' is not in " + path_);
    }
    start = std::max<std::int64_t>(start, 0);
    end = std::min(end, size);
    const std::int64_t block_end = block_start_ + static_cast<std::int64_t>(block_.size());
    if (name != block_name_ || start < block_start_ || end > block_end || generation_ == 0) {
        std::int64_t from = start;
        std::int64_t to = end;
        if (end - start <= kBlock - kBoundary) {
            from = (start / kBoundary) * kBoundary;
            to = from + kBlock;
        }
        fetch_upper(name, from, to, block_);
        block_name_ = name;
        block_start_ = from;
        ++generation_;
    }
    return Block{std::string_view(block_), block_start_, generation_};
}

std::string_view ReferenceFasta::view_upper(const std::string& name, std::int64_t start, std::int64_t end) {
    const std::int64_t size = length(name);
    if (size < 0) {
        throw std::runtime_error("reference sequence '" + name + "' is not in " + path_);
    }
    start = std::max<std::int64_t>(start, 0);
    end = std::min(end, size);
    if (start >= end) {
        return {};
    }
    const Block block = block_containing(name, start, end);
    return block.text.substr(static_cast<std::size_t>(start - block.start),
                             static_cast<std::size_t>(end - start));
}

bool SiteTest::near(const std::string& chrom, std::int64_t pos) {
    if (reference_ == nullptr) {
        return false;
    }
    reference_->fetch_upper(chrom, std::max<std::int64_t>(0, pos - tolerance_ - 5),
                            pos + tolerance_ + 6, buffer_);
    return contains_motif(buffer_, *patterns_);
}

}  // namespace hicx::sv
