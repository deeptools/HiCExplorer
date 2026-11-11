// A paired, mate-fixed, coordinate sorted and duplicate marked BAM from the two
// per-mate BAM files of a Hi-C library, for variant calling (hicPrepareVariantBam).
//
// Hi-C mates are mapped separately (the two files hold the same reads in the
// same order). The tool walks both files together and writes, per read name, the
// records of mate 1 and then mate 2 with the paired flags set (0x1, 0x40 / 0x80;
// 0x2, 0x8 and 0x20 cleared), so that fixing the mate information, sorting and
// duplicate marking treat the two mates of a read as a pair, also for contacts
// between chromosomes. Every aligned base within `mask` bases of a soft clip gets
// base quality 2, because the bases next to a Hi-C ligation junction are
// unreliable (the aligner extends a few bases across the junction and fill-in
// duplicates bases at it).
//
// Then, in this order and with the semantics of samtools 1.21 (MIT licence,
// see THIRD_PARTY_NOTICES.md): `samtools fixmate -m` (mate coordinates, flags,
// MQ, MC and ms tags, the default sanitising of the records), `samtools sort`
// (stable, by reference, position and strand) and `samtools markdup -s` (pair
// mode, window 300). The records are those the prototype pipeline
// hic_pairs_for_calling.py | fixmate -m | sort | markdup produces.

#ifndef HICX_SV_VARIANT_BAM_HPP
#define HICX_SV_VARIANT_BAM_HPP

#include <cstdint>
#include <string>

namespace hicx::sv {

struct VariantBamOptions {
    std::string mate1;
    std::string mate2;
    std::string output;
    std::int32_t mask = 5;                  // bases next to a soft clip set to quality 2; 0: off
    std::int32_t duplicate_window = 300;    // markdup -l
    std::string metrics;                    // markdup -s statistics (file); empty: none
    std::string tmp_dir;                    // sort spill files; empty: next to the output
    std::int64_t sort_memory = 4LL << 30;   // bytes of records held before a sorted run is spilled
    unsigned int threads = 4;               // BGZF threads (the output does not depend on them)
    bool index = true;                      // write a BAM index next to the output
    std::string command_line;               // for the @PG line
};

struct VariantBamCounts {
    std::int64_t pairs = 0;
    std::int64_t clip_ends_masked = 0;
    std::int64_t read = 0;        // markdup counters
    std::int64_t written = 0;
    std::int64_t excluded = 0;
    std::int64_t examined = 0;
    std::int64_t paired = 0;
    std::int64_t single = 0;
    std::int64_t duplicate_pair = 0;
    std::int64_t duplicate_single = 0;
};

// Throws std::runtime_error (mate files out of step, unreadable files, ...).
VariantBamCounts prepare_variant_bam(const VariantBamOptions& options);

}  // namespace hicx::sv

#endif  // HICX_SV_VARIANT_BAM_HPP
