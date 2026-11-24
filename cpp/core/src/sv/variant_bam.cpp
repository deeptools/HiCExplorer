// hicPrepareVariantBam. The pairing and the base quality masking port
// hic_pairs_for_calling.py; fixmate, the coordinate sort and the duplicate
// marking port the pair mode paths of samtools 1.21 bam_mate.c, bam_sort.c and
// bam_markdup.c (MIT licence, Copyright (C) Genome Research Ltd.; see
// THIRD_PARTY_NOTICES.md). Options of samtools that the prototype pipeline does
// not use (-r, -c, -p, supplementary and optical duplicate handling, barcodes,
// read groups) are not ported.

#include "hicx/sv/variant_bam.hpp"

#include <htslib/bgzf.h>
#include <htslib/sam.h>

#include <algorithm>
#include <cctype>
#include <cerrno>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <deque>
#include <functional>
#include <memory>
#include <queue>
#include <stdexcept>
#include <unordered_map>
#include <vector>

#include "hicx/bam_file.hpp"
#include "hicx/sv/region_search.hpp"
#include "hicx/version.hpp"

namespace hicx::sv {
namespace {

constexpr int kMinQuality = 15;  // samtools MD_MIN_QUALITY

const sam_hdr_t* as_header(const BamReader& r) { return static_cast<const sam_hdr_t*>(r.header()); }

// ---------------------------------------------------------------- pairing

struct GroupReader {
    explicit GroupReader(BamReader& reader) : reader_(reader) {}
    // The next run of records with one read name; false at the end of the file.
    bool next(std::vector<BamRecord>& group) {
        group.clear();
        if (!have_) {
            have_ = reader_.read(pending_);
            if (!have_) {
                return false;
            }
        }
        const std::string name = bam_get_qname(pending_.handle());
        group.push_back(std::move(pending_));
        pending_ = BamRecord();
        while (true) {
            have_ = reader_.read(pending_);
            if (!have_ || name != bam_get_qname(pending_.handle())) {
                break;
            }
            group.push_back(std::move(pending_));
            pending_ = BamRecord();
        }
        return true;
    }

  private:
    BamReader& reader_;
    BamRecord pending_;
    bool have_ = false;
};

// Aligned bases within n of a soft clip get quality 2; the number of clip ends
// that were masked (0 for an unmapped record and for one without qualities).
int mask_clip_ends(bam1_t* b, int n) {
    if ((b->core.flag & BAM_FUNMAP) != 0 || n <= 0 || b->core.n_cigar == 0) {
        return 0;
    }
    uint8_t* q = bam_get_qual(b);
    const std::int64_t length = b->core.l_qseq;
    if (length == 0 || q[0] == 0xff) {
        return 0;  // pysam: query_qualities is None
    }
    const uint32_t* cigar = bam_get_cigar(b);
    int hits = 0;
    if (bam_cigar_op(cigar[0]) == BAM_CSOFT_CLIP) {
        const std::int64_t s = bam_cigar_oplen(cigar[0]);
        for (std::int64_t i = s; i < std::min(length, s + n); ++i) {
            q[i] = 2;
        }
        ++hits;
    }
    if (bam_cigar_op(cigar[b->core.n_cigar - 1]) == BAM_CSOFT_CLIP) {
        const std::int64_t e = length - bam_cigar_oplen(cigar[b->core.n_cigar - 1]);
        for (std::int64_t i = std::max<std::int64_t>(0, e - n); i < e; ++i) {
            q[i] = 2;
        }
        ++hits;
    }
    return hits;
}

// Aligned bases inside problem regions get quality 2; the number of bases that were masked.
std::int64_t mask_problem_bases(bam1_t* b, const std::string& chrom, const RegionSet& problem) {
    if ((b->core.flag & BAM_FUNMAP) != 0 || b->core.n_cigar == 0 || b->core.l_qseq == 0) {
        return 0;
    }
    uint8_t* q = bam_get_qual(b);
    if (q[0] == 0xff) {
        return 0;
    }
    const uint32_t* cigar = bam_get_cigar(b);
    std::int64_t ref = b->core.pos;
    std::int64_t query = 0;
    std::int64_t masked = 0;
    for (std::uint32_t k = 0; k < b->core.n_cigar; ++k) {
        const int op = bam_cigar_op(cigar[k]);
        const std::int64_t len = bam_cigar_oplen(cigar[k]);
        const int type = bam_cigar_type(op);
        if ((type & 1) != 0 && (type & 2) != 0) {
            if (problem.overlaps(chrom, ref, ref + len)) {
                for (std::int64_t i = 0; i < len; ++i) {
                    if (query + i < b->core.l_qseq && q[query + i] != 2 && problem.contains(chrom, ref + i)) {
                        q[query + i] = 2;
                        ++masked;
                    }
                }
            }
        }
        if ((type & 1) != 0) {
            query += len;
        }
        if ((type & 2) != 0) {
            ref += len;
        }
    }
    return masked;
}

// ---------------------------------------------------------------- fixmate

// bam_trim: end the alignment on reference position `end`, the rest becomes a soft clip.
int trim_cigar(bam1_t* b, hts_pos_t end) {
    hts_pos_t pos = b->core.pos;
    const int n_cigar = static_cast<int>(b->core.n_cigar);
    std::vector<uint32_t> new_cigar(static_cast<std::size_t>(n_cigar) + 2);
    uint32_t* cigar = bam_get_cigar(b);
    int op = 0;
    int oplen = 0;
    int i = 0;
    for (; i < n_cigar; i++) {
        op = bam_cigar_op(cigar[i]);
        oplen = static_cast<int>(bam_cigar_oplen(cigar[i]));
        if (!(bam_cigar_type(op) & 2)) {
            continue;
        }
        pos += oplen;
        if (pos > end) {
            break;
        }
    }
    if (i == n_cigar) {
        return 0;
    }
    int old_i = i;
    int j = 0;
    if (pos - oplen < end) {
        cigar[old_i++] = bam_cigar_gen(static_cast<uint32_t>(end - (pos - oplen)), op);
        new_cigar[static_cast<std::size_t>(j++)] = bam_cigar_gen(static_cast<uint32_t>(pos - end), BAM_CSOFT_CLIP);
    } else if (pos > end) {
        b->core.flag |= BAM_FUNMAP;
        b->core.flag &= static_cast<uint16_t>(~BAM_FPROPER_PAIR);
    } else {
        new_cigar[static_cast<std::size_t>(j++)] = bam_cigar_gen(static_cast<uint32_t>(oplen), BAM_CSOFT_CLIP);
    }
    for (i++; i < n_cigar; i++) {
        op = bam_cigar_op(cigar[i]);
        oplen = static_cast<int>(bam_cigar_oplen(cigar[i]));
        if (op == BAM_CHARD_CLIP) {
            new_cigar[static_cast<std::size_t>(j++)] = cigar[i];
        } else {
            new_cigar[static_cast<std::size_t>(j - 1)] =
                bam_cigar_gen(bam_cigar_oplen(new_cigar[static_cast<std::size_t>(j - 1)]) + static_cast<uint32_t>(oplen),
                              BAM_CSOFT_CLIP);
        }
    }
    if (old_i + j == n_cigar) {
        std::memcpy(&cigar[old_i], new_cigar.data(), static_cast<std::size_t>(j) * 4);
    } else {
        uint8_t* seq_old = bam_get_seq(b);
        uint8_t* aux_end = b->data + b->l_data;
        int nshift;
        if (old_i + j < n_cigar) {
            nshift = -4 * (n_cigar - (old_i + j));
        } else {
            nshift = 4 * (old_i + j - n_cigar);
            if (b->l_data + nshift > static_cast<int>(b->m_data)) {
                const std::size_t offset_cigar = static_cast<std::size_t>(reinterpret_cast<uint8_t*>(cigar) - b->data);
                const std::size_t offset_seq = static_cast<std::size_t>(seq_old - b->data);
                uint8_t* grown = static_cast<uint8_t*>(std::realloc(b->data, static_cast<std::size_t>(b->l_data + nshift)));
                if (grown == nullptr) {
                    return -1;
                }
                b->m_data = static_cast<std::uint32_t>(b->l_data + nshift);
                b->data = grown;
                seq_old = grown + offset_seq;
                aux_end = grown + b->l_data;
                cigar = reinterpret_cast<uint32_t*>(grown + offset_cigar);
            }
        }
        std::memmove(seq_old + nshift, seq_old, static_cast<std::size_t>(aux_end - seq_old));
        b->l_data += nshift;
        std::memcpy(&cigar[old_i], new_cigar.data(), static_cast<std::size_t>(j) * 4);
        b->core.n_cigar = static_cast<std::uint32_t>(old_i + j);
    }
    return 0;
}

void clear_cigar(bam1_t* b) {
    std::memmove(bam_get_cigar(b), bam_get_seq(b), static_cast<std::size_t>(b->data + b->l_data - bam_get_seq(b)));
    b->l_data -= static_cast<int>(4 * b->core.n_cigar);
    b->core.n_cigar = 0;
}

// bam_sanitize with FIX_ALL (the fixmate default).
void sanitize(const sam_hdr_t* h, bam1_t* b) {
    if (b->core.tid < 0) {
        b->core.pos = -1;
        b->core.flag |= BAM_FUNMAP;
    }
    if (!(b->core.flag & BAM_FUNMAP)) {
        if (b->core.pos < 0) {
            b->core.flag |= BAM_FUNMAP;
        } else {
            const hts_pos_t rlen = sam_hdr_tid2len(h, b->core.tid);
            if (b->core.pos >= rlen) {
                b->core.flag |= BAM_FUNMAP;
                b->core.tid = -1;
                b->core.pos = -1;
            } else if (bam_endpos(b) > rlen) {
                if (trim_cigar(b, rlen) < 0) {
                    throw std::runtime_error("out of memory while trimming a CIGAR");
                }
            }
        }
    }
    if (b->core.flag & BAM_FUNMAP) {
        if (b->core.n_cigar > 0) {
            clear_cigar(b);
        }
        b->core.qual = 0;
        uint8_t* from = bam_aux_first(b);
        uint8_t* end = b->data + b->l_data;
        uint8_t* to = from != nullptr ? from - 2 : end;
        while (from != nullptr) {
            uint8_t* next = bam_aux_next(b, from);
            if (next == nullptr && errno != ENOENT) {
                throw std::runtime_error("malformed auxiliary data");
            }
            from -= 2;
            const std::string key(reinterpret_cast<const char*>(from), 2);
            if (key != "NM" && key != "MD" && key != "CG" && key != "SM") {
                const std::ptrdiff_t len = (next != nullptr ? next - 2 : end) - from;
                if (from != to) {
                    std::memmove(to, from, static_cast<std::size_t>(len));
                }
                to += len;
            }
            from = next;
        }
        b->l_data = static_cast<int>(to - b->data);
    }
}

void aux_set_int(bam1_t* b, const char* tag, std::uint32_t value) {
    uint8_t* old = bam_aux_get(b, tag);
    if (old != nullptr) {
        bam_aux_del(b, old);
    }
    if (bam_aux_append(b, tag, 'i', 4, reinterpret_cast<uint8_t*>(&value)) != 0) {
        throw std::runtime_error("could not append a tag");
    }
}

std::string cigar_text(const bam1_t* b) {
    if (b->core.n_cigar == 0) {
        return "*";
    }
    std::string out;
    const uint32_t* cigar = bam_get_cigar(b);
    for (uint32_t i = 0; i < b->core.n_cigar; ++i) {
        out += std::to_string(bam_cigar_oplen(cigar[i]));
        out += bam_cigar_opchr(cigar[i]);
    }
    return out;
}

void sync_unmapped_pos(const bam1_t* src, bam1_t* dest) {
    if ((dest->core.flag & BAM_FUNMAP) && !(src->core.flag & BAM_FUNMAP)) {
        dest->core.tid = src->core.tid;
        dest->core.pos = src->core.pos;
    }
}

void sync_mate_inner(const bam1_t* src, bam1_t* dest) {
    dest->core.mtid = src->core.tid;
    dest->core.mpos = src->core.pos;
    if (src->core.flag & BAM_FREVERSE) {
        dest->core.flag |= BAM_FMREVERSE;
    } else {
        dest->core.flag &= static_cast<uint16_t>(~BAM_FMREVERSE);
    }
    if (src->core.flag & BAM_FUNMAP) {
        dest->core.flag |= BAM_FMUNMAP;
    }
}

void sync_mq_mc(const bam1_t* src, bam1_t* dest) {
    if ((src->core.flag & BAM_FUNMAP) == 0) {
        aux_set_int(dest, "MQ", src->core.qual);
    }
    if ((src->core.flag & BAM_FUNMAP) == 0 || (dest->core.flag & BAM_FUNMAP) == 0) {
        uint8_t* old = bam_aux_get(dest, "MC");
        if (old != nullptr) {
            bam_aux_del(dest, old);
        }
        const std::string mc = cigar_text(src);
        if (bam_aux_append(dest, "MC", 'Z', static_cast<int>(mc.size() + 1), reinterpret_cast<const uint8_t*>(mc.c_str())) != 0) {
            throw std::runtime_error("could not append the MC tag");
        }
    }
}

std::uint32_t mate_score(const bam1_t* b) {
    std::uint32_t score = 0;
    const uint8_t* qual = bam_get_qual(b);
    for (int i = 0; i < b->core.l_qseq; i++) {
        if (qual[i] >= kMinQuality) {
            score += qual[i];
        }
    }
    return score;
}

// samtools fixmate -m for the records of one read name, in place (the order of the records is kept).
void fixmate_template(const sam_hdr_t* header, std::vector<BamRecord>& group) {
    for (BamRecord& r : group) {
        sanitize(header, r.handle());
    }
    bam1_t* pre = nullptr;
    bam1_t* cur = nullptr;
    hts_pos_t pre_end = 0;
    hts_pos_t cur_end = 0;
    for (BamRecord& rec : group) {
        bam1_t* b = rec.handle();
        if (b->core.flag & (BAM_FSECONDARY | BAM_FSUPPLEMENTARY)) {
            continue;
        }
        if (pre == nullptr) {
            pre = b;
            pre_end = (pre->core.flag & BAM_FUNMAP) == 0 ? bam_endpos(pre) : 0;
            continue;
        }
        cur = b;
        cur_end = (cur->core.flag & BAM_FUNMAP) == 0 ? bam_endpos(cur) : 0;
        pre->core.flag |= BAM_FPAIRED;
        cur->core.flag |= BAM_FPAIRED;
        // sync_mate(pre, cur)
        sync_unmapped_pos(pre, cur);
        sync_unmapped_pos(cur, pre);
        sync_mate_inner(pre, cur);
        sync_mate_inner(cur, pre);
        sync_mq_mc(pre, cur);
        sync_mq_mc(cur, pre);
        if (pre->core.tid == cur->core.tid && !(cur->core.flag & (BAM_FUNMAP | BAM_FMUNMAP)) &&
            !(pre->core.flag & (BAM_FUNMAP | BAM_FMUNMAP))) {
            const hts_pos_t cur5 = (cur->core.flag & BAM_FREVERSE) ? cur_end : cur->core.pos;
            const hts_pos_t pre5 = (pre->core.flag & BAM_FREVERSE) ? pre_end : pre->core.pos;
            cur->core.isize = pre5 - cur5;
            pre->core.isize = cur5 - pre5;
        } else {
            cur->core.isize = pre->core.isize = 0;
        }
        // The proper pair check of fixmate only clears 0x2, which is never set here.
        aux_set_int(cur, "ms", mate_score(pre));
        aux_set_int(pre, "ms", mate_score(cur));
    }
    if (cur == nullptr && pre != nullptr) {
        pre->core.mtid = -1;
        pre->core.mpos = -1;
        pre->core.isize = 0;
        pre->core.flag &= static_cast<uint16_t>(~(BAM_FMREVERSE | BAM_FPROPER_PAIR));
    }
}

// ------------------------------------------------------------------- sort

// Records held as raw bytes ([core][l_data][data]); stable order by (reference with
// unmapped last, position, strand), spilled in sorted runs and merged.
class RecordSorter {
  public:
    RecordSorter(std::int32_t n_ref, std::int64_t memory, std::string tmp_prefix)
        : n_ref_(n_ref), memory_(memory), prefix_(std::move(tmp_prefix)) {}
    ~RecordSorter() {
        for (const std::string& f : files_) {
            std::remove(f.c_str());
        }
    }

    void add(const bam1_t* b) {
        Entry e{};
        e.tid = b->core.tid == -1 ? static_cast<std::uint32_t>(n_ref_) : static_cast<std::uint32_t>(b->core.tid);
        e.pos = static_cast<std::uint64_t>(b->core.pos + 1);
        e.rev = (b->core.flag & BAM_FREVERSE) != 0 ? 1 : 0;
        e.offset = data_.size();
        const std::uint32_t total = static_cast<std::uint32_t>(sizeof(bam1_core_t) + sizeof(int) + b->l_data);
        const std::size_t at = data_.size();
        data_.resize(at + sizeof(std::uint32_t) + total);
        std::memcpy(&data_[at], &total, sizeof total);
        std::memcpy(&data_[at + 4], &b->core, sizeof(bam1_core_t));
        std::memcpy(&data_[at + 4 + sizeof(bam1_core_t)], &b->l_data, sizeof(int));
        std::memcpy(&data_[at + 4 + sizeof(bam1_core_t) + sizeof(int)], b->data, static_cast<std::size_t>(b->l_data));
        entries_.push_back(e);
        if (static_cast<std::int64_t>(data_.size() + entries_.size() * sizeof(Entry)) >= memory_) {
            spill();
        }
    }

    void finish() {
        if (files_.empty()) {
            sort_entries();
            return;
        }
        if (!entries_.empty()) {
            spill();
        }
        readers_.resize(files_.size());
        for (std::size_t i = 0; i < files_.size(); ++i) {
            readers_[i].fp = bgzf_open(files_[i].c_str(), "r");
            if (readers_[i].fp == nullptr) {
                throw std::runtime_error("cannot read " + files_[i]);
            }
            if (advance(i)) {
                heap_.push(i);
            }
        }
    }

    bool next(BamRecord& out) {
        if (files_.empty()) {
            if (cursor_ >= entries_.size()) {
                return false;
            }
            load(&data_[entries_[cursor_++].offset], out.handle());
            return true;
        }
        if (heap_.empty()) {
            return false;
        }
        const std::size_t i = heap_.top();
        heap_.pop();
        load(readers_[i].buffer.data(), out.handle());
        if (advance(i)) {
            heap_.push(i);
        }
        return true;
    }

  private:
    struct Entry {
        std::uint32_t tid;
        std::uint64_t pos;
        std::uint8_t rev;
        std::uint64_t offset;
    };
    struct Reader {
        BGZF* fp = nullptr;
        std::vector<std::uint8_t> buffer;  // record after the length prefix
        Entry key{};
        ~Reader() {
            if (fp != nullptr) {
                bgzf_close(fp);
            }
        }
        Reader() = default;
        Reader(Reader&& o) noexcept : fp(o.fp), buffer(std::move(o.buffer)), key(o.key) { o.fp = nullptr; }
        Reader& operator=(Reader&&) = delete;
    };
    struct HeapLess {
        const std::vector<Reader>* readers;
        // priority_queue: true when a comes after b
        bool operator()(std::size_t a, std::size_t b) const {
            const Entry& x = (*readers)[a].key;
            const Entry& y = (*readers)[b].key;
            if (x.tid != y.tid) return x.tid > y.tid;
            if (x.pos != y.pos) return x.pos > y.pos;
            if (x.rev != y.rev) return x.rev > y.rev;
            return a > b;  // earlier run first: the sort is stable
        }
    };

    static bool less(const Entry& a, const Entry& b) {
        if (a.tid != b.tid) return a.tid < b.tid;
        if (a.pos != b.pos) return a.pos < b.pos;
        if (a.rev != b.rev) return a.rev < b.rev;
        return a.offset < b.offset;
    }
    void sort_entries() { std::sort(entries_.begin(), entries_.end(), less); }

    void spill() {
        sort_entries();
        const std::string path = prefix_ + "." + std::to_string(files_.size()) + ".tmp";
        BGZF* fp = bgzf_open(path.c_str(), "w1");
        if (fp == nullptr) {
            throw std::runtime_error("cannot write " + path);
        }
        files_.push_back(path);
        for (const Entry& e : entries_) {
            std::uint32_t total;
            std::memcpy(&total, &data_[e.offset], sizeof total);
            if (bgzf_write(fp, &data_[e.offset], sizeof total + total) < 0) {
                bgzf_close(fp);
                throw std::runtime_error("cannot write " + path);
            }
        }
        if (bgzf_close(fp) != 0) {
            throw std::runtime_error("cannot write " + path);
        }
        entries_.clear();
        data_.clear();
        data_.shrink_to_fit();
    }

    bool advance(std::size_t i) {
        Reader& r = readers_[i];
        std::uint32_t total = 0;
        const ssize_t got = bgzf_read(r.fp, &total, sizeof total);
        if (got == 0) {
            return false;
        }
        if (got != static_cast<ssize_t>(sizeof total)) {
            throw std::runtime_error("truncated sort file " + files_[i]);
        }
        r.buffer.resize(total);
        if (bgzf_read(r.fp, r.buffer.data(), total) != static_cast<ssize_t>(total)) {
            throw std::runtime_error("truncated sort file " + files_[i]);
        }
        bam1_core_t core;
        std::memcpy(&core, r.buffer.data(), sizeof core);
        r.key.tid = core.tid == -1 ? static_cast<std::uint32_t>(n_ref_) : static_cast<std::uint32_t>(core.tid);
        r.key.pos = static_cast<std::uint64_t>(core.pos + 1);
        r.key.rev = (core.flag & BAM_FREVERSE) != 0 ? 1 : 0;
        return true;
    }

    // `p` points at [core][l_data][data] (in memory it follows a length prefix).
    void load(const std::uint8_t* p, bam1_t* b) {
        if (!files_.empty()) {
            // runs buffers start at the core; in memory entries start at the length prefix
        } else {
            p += sizeof(std::uint32_t);
        }
        std::memcpy(&b->core, p, sizeof(bam1_core_t));
        int l_data;
        std::memcpy(&l_data, p + sizeof(bam1_core_t), sizeof l_data);
        if (static_cast<int>(b->m_data) < l_data) {
            const std::uint32_t m = static_cast<std::uint32_t>(l_data) + 64;
            uint8_t* grown = static_cast<uint8_t*>(std::realloc(b->data, m));
            if (grown == nullptr) {
                throw std::runtime_error("out of memory");
            }
            b->data = grown;
            b->m_data = m;
        }
        std::memcpy(b->data, p + sizeof(bam1_core_t) + sizeof(int), static_cast<std::size_t>(l_data));
        b->l_data = l_data;
    }

    std::int32_t n_ref_;
    std::int64_t memory_;
    std::string prefix_;
    std::vector<std::uint8_t> data_;
    std::vector<Entry> entries_;
    std::size_t cursor_ = 0;
    std::vector<std::string> files_;
    std::vector<Reader> readers_;
    std::priority_queue<std::size_t, std::vector<std::size_t>, HeapLess> heap_{HeapLess{&readers_}};
};

// --------------------------------------------------------------- markdup

constexpr int O_FF = 2;
constexpr int O_RR = 3;
constexpr int O_FR = 5;
constexpr int O_RF = 7;
constexpr int R_LE = 11;
constexpr int R_RI = 13;

struct KeyData {
    hts_pos_t this_coord = 0;
    hts_pos_t other_coord = 0;
    std::int32_t this_ref = 0;
    std::int32_t other_ref = 0;
    std::int8_t single = 0;
    std::int8_t leftmost = 0;
    std::int8_t orientation = 0;
};

struct KeyEqual {
    bool operator()(const KeyData& a, const KeyData& b) const {
        if (a.this_coord != b.this_coord || a.orientation != b.orientation || a.this_ref != b.this_ref ||
            a.single != b.single) {
            return false;
        }
        if (!a.single) {
            return a.other_coord == b.other_coord && a.leftmost == b.leftmost && a.other_ref == b.other_ref;
        }
        return true;
    }
};

struct KeyHash {
    std::size_t operator()(const KeyData& k) const {
        std::uint64_t h = static_cast<std::uint64_t>(k.this_coord) * 0x9e3779b97f4a7c15ULL;
        h ^= (static_cast<std::uint64_t>(static_cast<std::uint32_t>(k.this_ref)) << 7) + (h << 6) + (h >> 2);
        h ^= static_cast<std::uint64_t>(k.orientation) * 0xc2b2ae3d27d4eb4fULL;
        if (!k.single) {
            h ^= static_cast<std::uint64_t>(k.other_coord) * 0x165667b19e3779f9ULL + (h << 6);
            h ^= (static_cast<std::uint64_t>(static_cast<std::uint32_t>(k.other_ref)) << 11) + (h >> 3);
            h ^= static_cast<std::uint64_t>(k.leftmost) * 0x27d4eb2f165667c5ULL;
        }
        return static_cast<std::size_t>(h);
    }
};

hts_pos_t unclipped_start(const bam1_t* b) {
    const uint32_t* cigar = bam_get_cigar(b);
    std::int64_t clipped = 0;
    for (uint32_t i = 0; i < b->core.n_cigar; i++) {
        const char c = bam_cigar_opchr(cigar[i]);
        if (c == 'S' || c == 'H') {
            clipped += bam_cigar_oplen(cigar[i]);
        } else {
            break;
        }
    }
    return b->core.pos - clipped + 1;
}

hts_pos_t unclipped_other_start(hts_pos_t op, const char* cigar) {
    const char* c = cigar;
    std::int64_t clipped = 0;
    while (*c && *c != '*') {
        long num = 0;
        char* end = nullptr;
        if (std::isdigit(static_cast<unsigned char>(*c))) {
            num = std::strtol(c, &end, 10);
            c = end;
        } else {
            num = 1;
        }
        if (*c == 'S' || *c == 'H') {
            clipped += num;
        } else {
            break;
        }
        c++;
    }
    return op - clipped + 1;
}

hts_pos_t unclipped_end(const bam1_t* b) {
    const uint32_t* cigar = bam_get_cigar(b);
    hts_pos_t clipped = 0;
    const hts_pos_t end_pos = bam_endpos(b);
    for (int i = static_cast<int>(b->core.n_cigar) - 1; i >= 0; i--) {
        const char c = bam_cigar_opchr(cigar[i]);
        if (c == 'S' || c == 'H') {
            clipped += bam_cigar_oplen(cigar[i]);
        } else {
            break;
        }
    }
    return end_pos + clipped;
}

hts_pos_t unclipped_other_end(std::int64_t op, const char* cigar) {
    const char* c = cigar;
    std::int64_t refpos = 0;
    int skip = 1;
    while (*c && *c != '*') {
        long num = 0;
        char* end = nullptr;
        if (std::isdigit(static_cast<unsigned char>(*c))) {
            num = std::strtol(c, &end, 10);
            c = end;
        } else {
            num = 1;
        }
        switch (*c) {
            case 'M': case 'D': case 'N': case '=': case 'X':
                refpos += num;
                skip = 0;
                break;
            case 'S': case 'H':
                if (!skip) {
                    refpos += num;
                }
                break;
            default:
                break;
        }
        c++;
    }
    return op + refpos;
}

std::int64_t calc_score(const bam1_t* b) {
    std::int64_t score = 0;
    const uint8_t* qual = bam_get_qual(b);
    for (int i = 0; i < b->core.l_qseq; i++) {
        if (qual[i] >= kMinQuality) {
            score += qual[i];
        }
    }
    return score;
}

std::int64_t get_mate_score(const bam1_t* b) {
    uint8_t* data = bam_aux_get(b, "ms");
    if (data == nullptr) {
        throw std::runtime_error("markdup: no ms score tag (the mate information was not fixed)");
    }
    return bam_aux2i(data);
}

KeyData make_pair_key(const bam1_t* bam) {
    KeyData key;
    const std::int32_t this_ref = bam->core.tid + 1;
    const std::int32_t other_ref = bam->core.mtid + 1;
    hts_pos_t this_coord = unclipped_start(bam);
    const hts_pos_t this_end = unclipped_end(bam);
    uint8_t* mc = bam_aux_get(bam, "MC");
    const char* cig = mc != nullptr ? bam_aux2Z(mc) : nullptr;
    if (cig == nullptr) {
        throw std::runtime_error("markdup: no MC tag (the mate information was not fixed)");
    }
    const hts_pos_t other_end = unclipped_other_end(bam->core.mpos, cig);
    hts_pos_t other_coord = unclipped_other_start(bam->core.mpos, cig);
    const bool rev = (bam->core.flag & BAM_FREVERSE) != 0;
    const bool mrev = (bam->core.flag & BAM_FMREVERSE) != 0;
    hts_pos_t leftmost;
    if (this_ref != other_ref) {
        leftmost = this_ref < other_ref;
    } else if (rev == mrev) {
        leftmost = !rev ? this_coord <= other_coord : this_end <= other_end;
    } else {
        leftmost = rev ? this_end <= other_coord : this_coord <= other_end;
    }
    int orientation;
    const bool read1 = (bam->core.flag & BAM_FREAD1) != 0;
    if (leftmost) {
        if (rev == mrev) {
            other_coord = other_end;
            if (!rev) {
                orientation = read1 ? O_FF : O_RR;
            } else {
                orientation = read1 ? O_RR : O_FF;
            }
        } else if (!rev) {
            orientation = O_FR;
            other_coord = other_end;
        } else {
            orientation = O_RF;
            this_coord = this_end;
        }
    } else {
        if (rev == mrev) {
            this_coord = this_end;
            if (!rev) {
                orientation = read1 ? O_RR : O_FF;
            } else {
                orientation = read1 ? O_FF : O_RR;
            }
        } else if (!rev) {
            orientation = O_RF;
            other_coord = other_end;
        } else {
            orientation = O_FR;
            this_coord = this_end;
        }
    }
    key.single = 0;
    key.this_ref = this_ref;
    key.this_coord = this_coord;
    key.other_ref = other_ref;
    key.other_coord = other_coord;
    key.leftmost = static_cast<std::int8_t>(!leftmost ? R_RI : R_LE);
    key.orientation = static_cast<std::int8_t>(orientation);
    return key;
}

KeyData make_single_key(const bam1_t* bam) {
    KeyData key;
    key.this_ref = bam->core.tid + 1;
    if (bam->core.flag & BAM_FREVERSE) {
        key.this_coord = unclipped_end(bam);
        key.orientation = O_RR;
    } else {
        key.this_coord = unclipped_start(bam);
        key.orientation = O_FF;
    }
    key.single = 1;
    return key;
}

double coverage_equation(double x, double c, double n) { return c / x - 1 + std::exp(-n / x); }

// Picard DuplicationMetrics.estimateLibrarySize, as in samtools markdup.
unsigned long estimate_library_size(unsigned long paired_reads, unsigned long paired_duplicate_reads,
                                    unsigned long optical) {
    unsigned long estimated_size = 0;
    const unsigned long non_optical_pairs = (paired_reads - optical) / 2;
    const unsigned long unique_pairs = (paired_reads - paired_duplicate_reads) / 2;
    const unsigned long duplicate_pairs = (paired_duplicate_reads - optical) / 2;
    if ((non_optical_pairs && duplicate_pairs && unique_pairs) && (non_optical_pairs > duplicate_pairs)) {
        double m = 1;
        double M = 100;
        if (coverage_equation(m * static_cast<double>(unique_pairs), static_cast<double>(unique_pairs),
                              static_cast<double>(non_optical_pairs)) < 0) {
            return estimated_size;
        }
        while (coverage_equation(M * static_cast<double>(unique_pairs), static_cast<double>(unique_pairs),
                                 static_cast<double>(non_optical_pairs)) > 0) {
            M *= 10;
        }
        for (int i = 0; i < 40; i++) {
            const double r = (m + M) / 2;
            const double u = coverage_equation(r * static_cast<double>(unique_pairs), static_cast<double>(unique_pairs),
                                               static_cast<double>(non_optical_pairs));
            if (u > 0) {
                m = r;
            } else if (u < 0) {
                M = r;
            } else {
                break;
            }
        }
        estimated_size = static_cast<unsigned long>(static_cast<double>(unique_pairs) * (m + M) / 2);
    }
    return estimated_size;
}

class DuplicateMarker {
  public:
    template <class Sink>
    DuplicateMarker(std::int32_t window, Sink sink) : window_(window), sink_(std::move(sink)) {}

    void push(BamRecord&& record) {
        queue_.emplace_back();
        Item* in_read = &queue_.back();
        in_read->b = std::move(record);
        bam1_t* b = in_read->b.handle();
        // coordinate order check
        if (b->core.tid >= 0) {
            if (b->core.tid < prev_tid_ || (b->core.tid == prev_tid_ && b->core.pos < prev_coord_)) {
                throw std::runtime_error("markdup: not in coordinate sorted order");
            }
        }
        prev_coord_ = in_read->pos = b->core.pos;
        prev_tid_ = b->core.tid;
        ++read_;
        constexpr int kExclude = BAM_FSECONDARY | BAM_FSUPPLEMENTARY | BAM_FUNMAP | BAM_FQCFAIL;
        if (!(b->core.flag & kExclude)) {
            ++examined_;
            if ((b->core.flag & BAM_FPAIRED) && !(b->core.flag & BAM_FMUNMAP)) {
                const KeyData pair_key = make_pair_key(b);
                const KeyData single_key = make_single_key(b);
                ++paired_;
                in_read->pos = single_key.this_coord;
                auto [sit, snew] = single_hash_.try_emplace(single_key, in_read);
                if (snew) {
                    in_read->single_key = single_key;
                } else {
                    Item*& p = sit->second;
                    if (!(p->b.handle()->core.flag & BAM_FPAIRED) || (p->b.handle()->core.flag & BAM_FMUNMAP)) {
                        bam1_t* dup = p->b.handle();
                        p = in_read;
                        dup->core.flag |= BAM_FDUP;
                        ++single_dup_;
                    }
                }
                auto [pit, pnew] = pair_hash_.try_emplace(pair_key, in_read);
                if (pnew) {
                    in_read->pair_key = pair_key;
                } else {
                    Item*& p = pit->second;
                    std::int64_t old_score;
                    std::int64_t new_score;
                    std::int64_t tie_add = 0;
                    if ((p->b.handle()->core.flag & BAM_FQCFAIL) != (b->core.flag & BAM_FQCFAIL)) {
                        if (p->b.handle()->core.flag & BAM_FQCFAIL) {
                            old_score = 0;
                            new_score = 1;
                        } else {
                            old_score = 1;
                            new_score = 0;
                        }
                    } else {
                        old_score = calc_score(p->b.handle()) + get_mate_score(p->b.handle());
                        new_score = calc_score(b) + get_mate_score(b);
                    }
                    if (new_score == old_score) {
                        tie_add = std::strcmp(bam_get_qname(b), bam_get_qname(p->b.handle())) < 0 ? 1 : -1;
                    }
                    bam1_t* dup;
                    if (new_score + tie_add > old_score) {
                        dup = p->b.handle();
                        p = in_read;
                    } else {
                        dup = b;
                    }
                    dup->core.flag |= BAM_FDUP;
                    ++duplicate_;
                }
            } else {
                const KeyData single_key = make_single_key(b);
                ++single_;
                in_read->pos = single_key.this_coord;
                auto [sit, snew] = single_hash_.try_emplace(single_key, in_read);
                if (snew) {
                    in_read->single_key = single_key;
                } else {
                    Item*& p = sit->second;
                    if ((p->b.handle()->core.flag & BAM_FPAIRED) && !(p->b.handle()->core.flag & BAM_FMUNMAP)) {
                        b->core.flag |= BAM_FDUP;
                    } else {
                        const std::int64_t old_score = calc_score(p->b.handle());
                        const std::int64_t new_score = calc_score(b);
                        bam1_t* dup;
                        if (new_score > old_score) {
                            dup = p->b.handle();
                            p = in_read;
                        } else {
                            dup = b;
                        }
                        dup->core.flag |= BAM_FDUP;
                    }
                    ++single_dup_;
                }
            }
        } else {
            ++excluded_;
        }
        // write the reads that can no longer be matched
        while (!queue_.empty()) {
            Item& front = queue_.front();
            if (front.pos + window_ > prev_coord_ && front.b.handle()->core.tid == prev_tid_ &&
                (prev_tid_ != -1 || prev_coord_ != -1)) {
                break;
            }
            release(front);
            queue_.pop_front();
        }
    }

    void finish() {
        while (!queue_.empty()) {
            sink_(queue_.front().b);
            ++written_;
            queue_.pop_front();
        }
    }

    void fill(VariantBamCounts& c) const {
        c.read = read_;
        c.written = written_;
        c.excluded = excluded_;
        c.examined = examined_;
        c.paired = paired_;
        c.single = single_;
        c.duplicate_pair = duplicate_;
        c.duplicate_single = single_dup_;
    }

  private:
    struct Item {
        BamRecord b;
        KeyData pair_key{};
        KeyData single_key{};
        hts_pos_t pos = 0;
        Item() {
            pair_key.single = 1;
            single_key.single = 0;
        }
    };

    void release(Item& item) {
        sink_(item.b);
        ++written_;
        if (item.pair_key.single == 0) {
            pair_hash_.erase(item.pair_key);
        }
        if (item.single_key.single == 1) {
            single_hash_.erase(item.single_key);
        }
    }

    std::int32_t window_;
    std::function<void(const BamRecord&)> sink_;
    std::deque<Item> queue_;
    std::unordered_map<KeyData, Item*, KeyHash, KeyEqual> pair_hash_;
    std::unordered_map<KeyData, Item*, KeyHash, KeyEqual> single_hash_;
    std::int32_t prev_tid_ = 0;
    hts_pos_t prev_coord_ = 0;
    std::int64_t read_ = 0, written_ = 0, excluded_ = 0, examined_ = 0, paired_ = 0, single_ = 0, duplicate_ = 0,
                 single_dup_ = 0;
};

void write_metrics(const std::string& path, const std::string& command, const VariantBamCounts& c) {
    std::FILE* fp = std::fopen(path.c_str(), "w");
    if (fp == nullptr) {
        throw std::runtime_error("cannot write " + path);
    }
    const unsigned long els = estimate_library_size(static_cast<unsigned long>(c.paired),
                                                    static_cast<unsigned long>(c.duplicate_pair), 0);
    std::fprintf(fp,
                 "COMMAND: %s\n"
                 "READ: %ld\n"
                 "WRITTEN: %ld\n"
                 "EXCLUDED: %ld\n"
                 "EXAMINED: %ld\n"
                 "PAIRED: %ld\n"
                 "SINGLE: %ld\n"
                 "DUPLICATE PAIR: %ld\n"
                 "DUPLICATE SINGLE: %ld\n"
                 "DUPLICATE PAIR OPTICAL: 0\n"
                 "DUPLICATE SINGLE OPTICAL: 0\n"
                 "DUPLICATE NON PRIMARY: 0\n"
                 "DUPLICATE NON PRIMARY OPTICAL: 0\n"
                 "DUPLICATE PRIMARY TOTAL: %ld\n"
                 "DUPLICATE TOTAL: %ld\n"
                 "ESTIMATED_LIBRARY_SIZE: %ld\n\n",
                 command.c_str(), static_cast<long>(c.read), static_cast<long>(c.written),
                 static_cast<long>(c.excluded), static_cast<long>(c.examined), static_cast<long>(c.paired),
                 static_cast<long>(c.single), static_cast<long>(c.duplicate_pair), static_cast<long>(c.duplicate_single),
                 static_cast<long>(c.duplicate_single + c.duplicate_pair),
                 static_cast<long>(c.duplicate_single + c.duplicate_pair), static_cast<long>(els));
    std::fclose(fp);
}

}  // namespace

VariantBamCounts prepare_variant_bam(const VariantBamOptions& options) {
    BamReader mate1(options.mate1);
    BamReader mate2(options.mate2);
    mate1.set_threads(std::max(1U, options.threads / 2));
    mate2.set_threads(std::max(1U, options.threads / 2));
    if (mate1.references() != mate2.references() || mate1.lengths() != mate2.lengths()) {
        throw std::runtime_error("the two mate BAM files have different reference sequences");
    }
    const sam_hdr_t* header = as_header(mate1);
    BamWriterOptions wo;
    wo.sort_order = "coordinate";
    wo.threads = options.threads;
    wo.program_name = "hicPrepareVariantBam";
    wo.program_version = hicx::kVersion;
    wo.command_line = options.command_line;
    const std::string tmp_prefix = (options.tmp_dir.empty() ? options.output : options.tmp_dir + "/hicPrepareVariantBam") + ".sorttmp";

    VariantBamCounts counts;
    RegionSearch search;
    search.select(options.selection, options.regions_mode, 0, false, false, mate1.references(), mate1.lengths());
    counts.messages = search.selected.messages;
    const std::vector<std::string>& names = mate1.references();
    // A pair is written when a mapped record of it overlaps an interval, or when no record of it is mapped
    // (the unplaced tail of the file is always written). An unmapped mate follows its mapped mate.
    const auto in_intervals = [&](const std::vector<BamRecord>& group, bool& any_mapped) {
        bool inside = false;
        for (const BamRecord& r : group) {
            const bam1_t* b = r.handle();
            if ((b->core.flag & BAM_FUNMAP) != 0 || b->core.tid < 0) {
                continue;
            }
            any_mapped = true;
            inside = inside ||
                     search.selected.regions.overlaps(names[static_cast<std::size_t>(b->core.tid)], b->core.pos, bam_endpos(b));
        }
        return inside;
    };
    RecordSorter sorter(static_cast<std::int32_t>(mate1.references().size()), options.sort_memory, tmp_prefix);
    {
        GroupReader g1(mate1);
        GroupReader g2(mate2);
        std::vector<BamRecord> group1;
        std::vector<BamRecord> group2;
        std::vector<BamRecord> templ;
        while (true) {
            const bool have1 = g1.next(group1);
            const bool have2 = g2.next(group2);
            if (!have1 || !have2) {
                if (have1 != have2) {
                    std::fprintf(stderr, "hicPrepareVariantBam: warning: the mate files have different numbers of reads; "
                                         "the surplus reads are ignored\n");
                }
                break;
            }
            const char* n1 = bam_get_qname(group1.front().handle());
            const char* n2 = bam_get_qname(group2.front().handle());
            if (std::strcmp(n1, n2) != 0) {
                throw std::runtime_error(std::string("mate files out of step: ") + n1 + " vs " + n2);
            }
            if (search.restrict) {
                bool any_mapped = false;
                const bool inside1 = in_intervals(group1, any_mapped);
                const bool inside2 = in_intervals(group2, any_mapped);
                if (any_mapped && !inside1 && !inside2) {
                    ++counts.pairs_outside;
                    continue;
                }
            }
            templ.clear();
            for (int mate = 0; mate < 2; ++mate) {
                for (BamRecord& r : (mate == 0 ? group1 : group2)) {
                    bam1_t* b = r.handle();
                    b->core.flag = static_cast<std::uint16_t>(
                        (b->core.flag & ~(BAM_FMUNMAP | BAM_FMREVERSE | BAM_FREAD2 | BAM_FREAD1 | BAM_FPROPER_PAIR)) |
                        BAM_FPAIRED | (mate == 0 ? BAM_FREAD1 : BAM_FREAD2));
                    counts.clip_ends_masked += mask_clip_ends(b, options.mask);
                    if (search.problem && b->core.tid >= 0) {
                        counts.problem_bases_masked +=
                            mask_problem_bases(b, names[static_cast<std::size_t>(b->core.tid)], search.selected.problem);
                    }
                    templ.push_back(std::move(r));
                }
            }
            fixmate_template(header, templ);
            for (BamRecord& r : templ) {
                sorter.add(r.handle());
            }
            ++counts.pairs;
        }
    }
    sorter.finish();

    BamWriter writer(options.output, mate1, wo);
    DuplicateMarker marker(options.duplicate_window, [&](const BamRecord& r) { writer.write(r); });
    BamRecord record;
    while (sorter.next(record)) {
        BamRecord moved = std::move(record);
        record = BamRecord();
        marker.push(std::move(moved));
    }
    marker.finish();
    writer.close();
    marker.fill(counts);
    if (!options.metrics.empty()) {
        write_metrics(options.metrics, options.command_line, counts);
    }
    if (options.index) {
        if (sam_index_build(options.output.c_str(), 0) != 0 && sam_index_build(options.output.c_str(), 14) != 0) {
            throw std::runtime_error("could not index " + options.output);
        }
    }
    return counts;
}

}  // namespace hicx::sv
