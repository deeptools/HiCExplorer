// BAM input and output, the htslib replacement for pysam.
//
// hicBuildMatrix and hicBuildMatrixMicroC are the only tools in the suite that
// read alignments. They use pysam for exactly five things, and nothing else:
//
//   1. pysam.Samfile(path, 'rb') and iteration over it, which is sam_open,
//      sam_hdr_read and sam_read1.
//   2. the reference name and length lists, which are the @SQ lines.
//   3. six fields per record: flag, reference id, position, mapping quality,
//      the CIGAR, and the query sequence.
//   4. two derived quantities: pysam's `qlen` (the aligned length of the
//      query, soft clips excluded) and `len(read.seq)` (the full SEQ length).
//   5. the SA auxiliary tag, to find supplementary alignments.
//
// plus, on the --outBam path, writing records back out with the template
// header and four patched fields.
//
// htslib is not visible in this header. bam1_t is forward declared so that a
// BamRecord can hold one; every accessor is defined in bam_file.cpp. That
// keeps the include of htslib/sam.h in one translation unit and lets the tool
// and the tests be compiled without the htslib include path.
//
// Memory note (cpp/PLAN.md 4.4 rule 8). The Python buffers up to
// --inputBufferSize whole pysam AlignedSegment objects per worker process,
// then forks, so the buffer is resident once per worker. The port buffers a
// PairedReadFields per read, which is 40 bytes and holds only what the
// classification actually reads, and it keeps the full BamRecord only when
// --outBam asks for the records back.

#ifndef HICX_BAM_FILE_HPP
#define HICX_BAM_FILE_HPP

#include <cstdint>
#include <memory>
#include <string>
#include <vector>

struct bam1_t;  // htslib

namespace hicx {

// The longest dangling sequence the classification ever compares against. Only
// the first and last kDanglingProbe bases of a read are needed, so the buffered
// form of a read never stores the sequence itself. HindIII's AGCT is 4 long,
// the longest restriction site in the corpus is AAGCTT at 6.
inline constexpr int kDanglingProbe = 16;

// Everything the read pair classification of buildMatrixMethods.process_data
// reads off one alignment, in a form that costs no allocation.
struct ReadFields {
    std::int32_t tid = -1;
    std::int32_t pos = -1;
    std::uint16_t flag = 0;
    std::uint8_t mapq = 0;
    // pysam AlignedSegment.qlen, that is query_alignment_length: the SEQ
    // length minus the leading and trailing soft clips. A record without a
    // CIGAR reports the full SEQ length, which is what pysam does as well.
    std::int32_t qlen = 0;
    // len(read.seq).
    std::int32_t seq_len = 0;
    // The first and last kDanglingProbe bases of SEQ, uppercase, unpadded.
    // check_dangling_end only ever asks for a prefix or a suffix.
    char head[kDanglingProbe] = {};
    char tail[kDanglingProbe] = {};

    [[nodiscard]] bool is_reverse() const noexcept { return (flag & 0x10) != 0; }
    [[nodiscard]] bool is_unmapped() const noexcept { return (flag & 0x4) != 0; }
    [[nodiscard]] bool is_secondary() const noexcept { return (flag & 0x100) != 0; }
};

// One CIGAR element in SAM text form: the operation letter (MIDNSHP=X) and its
// length. Used by the read level structural variant code (hicx::sv), which
// works from the CIGAR of a record and of the SA tag alike.
struct CigarElement {
    char op = 'M';
    std::uint32_t length = 0;
};

// One alignment record, owning its htslib bam1_t.
class BamRecord {
  public:
    BamRecord();
    ~BamRecord();
    BamRecord(BamRecord&& other) noexcept;
    BamRecord& operator=(BamRecord&& other) noexcept;
    BamRecord(const BamRecord& other);
    BamRecord& operator=(const BamRecord& other);

    [[nodiscard]] bam1_t* handle() const noexcept { return record_; }

    [[nodiscard]] std::string qname() const;
    // The read name in place (NUL terminated), valid until the record is overwritten.
    [[nodiscard]] const char* qname_cstr() const;
    [[nodiscard]] std::uint16_t flag() const;
    [[nodiscard]] std::int32_t tid() const;
    [[nodiscard]] std::int32_t pos() const;
    [[nodiscard]] std::uint8_t mapq() const;
    // The mate fields (RNEXT, PNEXT), -1 when absent.
    [[nodiscard]] std::int32_t mate_tid() const;
    [[nodiscard]] std::int32_t mate_pos() const;
    // pysam's reference_end: pos plus the reference length of the CIGAR (pos + 1
    // when the CIGAR consumes no reference), 0-based half open.
    [[nodiscard]] std::int64_t end_pos() const;
    // Base qualities into a caller owned vector (Phred, no offset). False, with
    // the vector emptied, when the record stores none (first byte 0xff), which
    // pysam reports as query_qualities None.
    bool qualities_into(std::vector<std::uint8_t>& out) const;
    // An integer tag (any of c C s S i I); false when absent or not an integer.
    bool tag_int(const char* tag, std::int64_t& value) const;
    [[nodiscard]] bool has_tag(const char* tag) const;
    [[nodiscard]] std::string tag_string(const char* tag) const;

    // The CIGAR as SAM letters, into a caller owned vector (cleared first).
    void cigar_into(std::vector<CigarElement>& out) const;
    // SEQ as SAM text (uppercase IUPAC letters), into a caller owned string;
    // empty when the record has no sequence.
    void sequence_into(std::string& out) const;
    [[nodiscard]] std::int32_t sequence_length() const;
    // The bytes of a Z tag in place, nullptr when the tag is absent or not of
    // type Z. Valid until the record is overwritten.
    [[nodiscard]] const char* tag_z(const char* tag) const;

    // The plain fields the classification needs, filled in one pass.
    [[nodiscard]] ReadFields fields() const;

    // get_correct_map's per-read key: the number of query bases before the
    // first CIGAR M, with the CIGAR read backwards for a reverse read. A read
    // without a CIGAR contributes 0, as an empty Python cigartuples loop does.
    [[nodiscard]] std::int64_t leading_bases_before_match() const;

    // The patches buildMatrixMethods.createMatrix applies before writing a
    // pair to --outBam. The Python applied the one to isize in the worker
    // process, where it was lost; HiCExplorer 4 applies it too (Q5 of
    // hicBuildMatrix.cpp).
    void set_paired_flag_first();
    void set_paired_flag_second();
    void set_mate(std::int32_t mate_tid, std::int32_t mate_pos);
    void set_isize(std::int64_t isize);

  private:
    bam1_t* record_ = nullptr;
};

// sam_open plus sam_hdr_read, iterated with sam_read1.
class BamReader {
  public:
    explicit BamReader(const std::string& path);
    ~BamReader();
    BamReader(const BamReader&) = delete;
    BamReader& operator=(const BamReader&) = delete;

    // get_chrom_sizes: the @SQ names and lengths in file order.
    [[nodiscard]] const std::vector<std::string>& references() const noexcept {
        return references_;
    }
    [[nodiscard]] const std::vector<std::int64_t>& lengths() const noexcept {
        return lengths_;
    }

    // Reads the next record. False at end of file, which is Python's
    // StopIteration.
    bool read(BamRecord& record);

    // Random access for the tools that query regions (samtools view REGION).
    // load_index reads the .bai/.csi next to the file and throws when there is
    // none. After fetch(), read() returns only the records that overlap
    // [beg, end) of reference tid, in file order, as samtools view does; the
    // iterator ends at the last such record. fetch() may be called again for
    // the next region.
    void load_index();
    void fetch(std::int32_t tid, std::int64_t beg, std::int64_t end);
    // The records without a reference (the unmapped tail of a coordinate sorted
    // file, samtools view FILE '*'). Needs the index, like fetch().
    void fetch_unmapped();
    // samtools region syntax ("chr", "chr:1,000-2,000", "chr:5000"): false when
    // the reference is unknown or the text does not parse. end is clipped to
    // the reference length.
    [[nodiscard]] bool parse_region(const std::string& text, std::int32_t* tid,
                                    std::int64_t* beg, std::int64_t* end) const;
    // Reference id of a name, -1 when the header has no such reference.
    [[nodiscard]] std::int32_t tid_of(const std::string& name) const;

    // Opaque handle to the header, for BamWriter's template argument.
    [[nodiscard]] const void* header() const noexcept { return header_; }

    // pysam's AlignmentFile.mate(): the first record overlapping the mate
    // position of `record` (a 1 bp query, in file order) that has the other
    // READ1/READ2 flag and the same name, secondary and supplementary records
    // included. False when the record is unpaired, its mate is unmapped or no
    // such record exists. Resets the iterator, so call it between fetches only.
    bool mate(const BamRecord& record, BamRecord& out);

    // Threads of the BGZF decompression (htslib thread pool); 0 or 1 is none.
    void set_threads(unsigned int threads);

  private:
    void* file_ = nullptr;
    void* header_ = nullptr;
    void* index_ = nullptr;     // hts_idx_t*, set by load_index
    void* iterator_ = nullptr;  // hts_itr_t*, set by fetch
    std::vector<std::string> references_;
    std::vector<std::int64_t> lengths_;
    std::string path_;
};

// pysam.Samfile(name, 'wb', template=other): a BGZF compressed BAM whose
// header is a verbatim copy of the template's.
struct BamWriterOptions {
    int compression = -1;            // 0..9, -1: the htslib default
    unsigned int threads = 0;        // BGZF compression threads, 0 or 1: none
    std::string sort_order;          // when not empty: @HD SO:<value> (the header is created when missing)
    std::string program_name;        // when not empty: an @PG line is added
    std::string program_version;
    std::string command_line;
};

class BamWriter {
  public:
    BamWriter(const std::string& path, const BamReader& template_reader);
    BamWriter(const std::string& path, const BamReader& template_reader, const BamWriterOptions& options);
    ~BamWriter();
    BamWriter(const BamWriter&) = delete;
    BamWriter& operator=(const BamWriter&) = delete;

    void write(const BamRecord& record);
    void close();

  private:
    void* file_ = nullptr;
    void* header_ = nullptr;
    std::string path_;
};

// get_chrom_sizes: OrderedDict(zip(references, lengths)) then list(items()).
// A reference name that appears twice keeps its first position and its last
// length, which is what the OrderedDict does.
[[nodiscard]] std::vector<std::pair<std::string, std::int64_t>> chrom_sizes_of(
    const BamReader& reader);

}  // namespace hicx

#endif  // HICX_BAM_FILE_HPP
