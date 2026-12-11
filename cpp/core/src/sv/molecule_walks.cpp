#include "hicx/sv/molecule_walks.hpp"

#include <algorithm>
#include <array>
#include <charconv>
#include <cstdlib>
#include <cstdio>
#include <fstream>
#include <future>
#include <sstream>
#include <memory>
#include <stdexcept>
#include <string_view>
#include <unordered_map>

#include "hicx/bam_file.hpp"
#include "hicx/gz_text.hpp"
#include "hicx/parallel.hpp"
#include "hicx/sv/alignment.hpp"
#include "hicx/sv/chrom_table.hpp"
#include "hicx/sv/enzyme.hpp"
#include "hicx/sv/junction.hpp"
#include "hicx/sv/library_index.hpp"
#include "hicx/sv/reference.hpp"
#include "hicx/sv/walk.hpp"
#include "hicx/sv/resources.hpp"
#include "hicx/sv/walk_table.hpp"

namespace hicx::sv {
namespace {

using NameList = std::vector<std::string>;
using NameListPtr = std::shared_ptr<const NameList>;

constexpr std::uint16_t kNotPrimary = 0x900;  // secondary, supplementary
constexpr std::uint16_t kUnmapped = 0x4;

// One fragment row of a Pore-C table.
struct Fragment {
    std::int32_t chrom = -1;  // provisional id of the table's name list
    std::int64_t start = 0;
    std::int64_t end = 0;
    std::int32_t read_start = 0;
    std::int32_t read_end = 0;
    std::int32_t mapq = 0;
    bool plus = true;
    bool has_pdist = false;
    std::int32_t left_dist = 0;
    std::int32_t right_dist = 0;
};

// XA tag of a supplementary record (--outWalks): the alternative placements of an SA piece.
struct SuppXa {
    std::int32_t tid = -1;
    std::int64_t pos = 0;
    bool reverse = false;
    std::string xa;
};

// The raw input of a run of molecules, in file order.
struct RawBatch {
    std::vector<SuppXa> supp;               // --outWalks: supplementary records with an XA tag
    std::vector<std::size_t> supp_end;      // end offset in supp per record
    std::int64_t first_index = 0;
    std::size_t molecules = 0;
    NameListPtr chrom_names;
    std::vector<BamRecord> records;        // Hi-C: two per molecule; long reads: one
    std::vector<std::string> names;        // Pore-C: molecule names
    std::vector<Fragment> fragments;       // Pore-C
    std::vector<std::size_t> fragment_end;  // Pore-C: end offset per molecule
};

[[noreturn]] void fail(const std::string& message) { throw std::runtime_error(message); }

// ---------------------------------------------------------------------------
// Sources

class Source {
  public:
    virtual ~Source() = default;
    // Reads up to `molecules` molecules into the batch; an empty batch means the end.
    virtual void fill(RawBatch& batch, std::size_t molecules) = 0;
    // Names of the chromosomes by provisional id (BAM: the final ids).
    [[nodiscard]] virtual NameListPtr names() const = 0;
    // Reference names and lengths of the input header (BAM input), for the intervals of the regions mode.
    virtual bool header(std::vector<std::string>&, std::vector<std::int64_t>&) const { return false; }
    // Length of every chromosome by the same id, 0 where the input does not state it.
    [[nodiscard]] virtual std::vector<std::int64_t> lengths() const = 0;
    // The ChromTable of a BAM source (final ids), null for tables.
    [[nodiscard]] virtual std::shared_ptr<const ChromTable> chroms_shared() const { return nullptr; }
};

bool next_primary(BamReader& reader, BamRecord& record) {
    while (reader.read(record)) {
        if ((record.flag() & kNotPrimary) == 0) {
            return true;
        }
    }
    return false;
}

// --outWalks: the next primary record, and the supplementary records with an XA
// tag that follow it. One primary record is read ahead in `pending`.
bool next_primary_with_supp(BamReader& reader, BamRecord& pending, bool& has_pending, BamRecord& out,
                            std::vector<SuppXa>& supp) {
    if (!has_pending) {
        if (!next_primary(reader, pending)) {
            return false;
        }
        has_pending = true;
    }
    out = std::move(pending);
    pending = BamRecord();
    has_pending = false;
    BamRecord other;
    while (reader.read(other)) {
        if ((other.flag() & kNotPrimary) == 0) {
            pending = std::move(other);
            has_pending = true;
            break;
        }
        if ((other.flag() & 0x900) == 0x800) {
            const char* xa = other.tag_z("XA");
            if (xa != nullptr && other.qname_cstr() == out.qname()) {
                supp.push_back(SuppXa{other.tid(), other.pos(), (other.flag() & 0x10) != 0, xa});
            }
        }
        other = BamRecord();
    }
    return true;
}

NameListPtr table_names(const ChromTable& chroms) {
    auto names = std::make_shared<NameList>();
    for (std::size_t i = 0; i < chroms.size(); ++i) {
        names->push_back(chroms.name(static_cast<std::int32_t>(i)));
    }
    return names;
}

class HicSource final : public Source {
  public:
    HicSource(const std::string& mate1, const std::string& mate2, std::int64_t limit, bool want_supp)
        : reader1_(mate1), reader2_(mate2), limit_(limit), want_supp_(want_supp) {
        std::vector<std::string> all = reader1_.references();
        all.insert(all.end(), reader2_.references().begin(), reader2_.references().end());
        chroms_ = std::make_shared<ChromTable>(all);
        names_ = table_names(*chroms_);
    }
    [[nodiscard]] const ChromTable& chroms() const { return *chroms_; }
    [[nodiscard]] std::shared_ptr<const ChromTable> chroms_shared() const override { return chroms_; }
    [[nodiscard]] NameListPtr names() const override { return names_; }
    bool header(std::vector<std::string>& n, std::vector<std::int64_t>& l) const override {
        n = reader1_.references();
        l = reader1_.lengths();
        return true;
    }
    [[nodiscard]] std::vector<std::int64_t> lengths() const override {
        std::vector<std::int64_t> out(chroms_->size(), 0);
        for (const BamReader* reader : {&reader1_, &reader2_}) {
            for (std::size_t i = 0; i < reader->references().size(); ++i) {
                const std::int32_t id = chroms_->id(reader->references()[i]);
                if (id >= 0 && out[static_cast<std::size_t>(id)] == 0) {
                    out[static_cast<std::size_t>(id)] = reader->lengths()[i];
                }
            }
        }
        return out;
    }
    [[nodiscard]] std::vector<std::int32_t> tid_map(int mate) const {
        const BamReader& reader = mate == 1 ? reader1_ : reader2_;
        std::vector<std::int32_t> map;
        for (const std::string& name : reader.references()) {
            map.push_back(chroms_->id(name));
        }
        return map;
    }

    void fill(RawBatch& batch, std::size_t molecules) override {
        batch.first_index = yielded_;
        batch.chrom_names = names_;
        BamRecord a;
        BamRecord b;
        while (batch.molecules < molecules && (limit_ == 0 || yielded_ < limit_)) {
            std::vector<SuppXa> supp_a;
            std::vector<SuppXa> supp_b;
            if (want_supp_) {
                if (!next_primary_with_supp(reader1_, pending1_, has_pending1_, a, supp_a) ||
                    !next_primary_with_supp(reader2_, pending2_, has_pending2_, b, supp_b)) {
                    break;
                }
            } else if (!next_primary(reader1_, a) || !next_primary(reader2_, b)) {
                break;
            }
            if (a.qname() != b.qname()) {
                fail("mate files out of order at " + a.qname() + " / " + b.qname());
            }
            if ((a.flag() & kUnmapped) != 0 && (b.flag() & kUnmapped) != 0) {
                continue;
            }
            if (want_supp_) {
                batch.supp.insert(batch.supp.end(), supp_a.begin(), supp_a.end());
                batch.supp_end.push_back(batch.supp.size());
                batch.supp.insert(batch.supp.end(), supp_b.begin(), supp_b.end());
                batch.supp_end.push_back(batch.supp.size());
            }
            batch.records.push_back(std::move(a));
            batch.records.push_back(std::move(b));
            a = BamRecord();
            b = BamRecord();
            ++batch.molecules;
            ++yielded_;
        }
    }

  private:
    BamReader reader1_;
    BamReader reader2_;
    std::shared_ptr<ChromTable> chroms_;
    NameListPtr names_;
    std::int64_t limit_;
    std::int64_t yielded_ = 0;
    bool want_supp_ = false;
    BamRecord pending1_;
    BamRecord pending2_;
    bool has_pending1_ = false;
    bool has_pending2_ = false;
};

class LongReadSource final : public Source {
  public:
    LongReadSource(const std::string& path, std::int64_t limit, bool want_supp)
        : reader_(path), limit_(limit), want_supp_(want_supp) {
        chroms_ = std::make_shared<ChromTable>(reader_.references());
        names_ = table_names(*chroms_);
    }
    [[nodiscard]] const ChromTable& chroms() const { return *chroms_; }
    [[nodiscard]] std::shared_ptr<const ChromTable> chroms_shared() const override { return chroms_; }
    [[nodiscard]] NameListPtr names() const override { return names_; }
    bool header(std::vector<std::string>& n, std::vector<std::int64_t>& l) const override {
        n = reader_.references();
        l = reader_.lengths();
        return true;
    }
    [[nodiscard]] std::vector<std::int64_t> lengths() const override {
        std::vector<std::int64_t> out(chroms_->size(), 0);
        for (std::size_t i = 0; i < reader_.references().size(); ++i) {
            const std::int32_t id = chroms_->id(reader_.references()[i]);
            if (id >= 0) {
                out[static_cast<std::size_t>(id)] = reader_.lengths()[i];
            }
        }
        return out;
    }
    [[nodiscard]] std::vector<std::int32_t> tid_map() const {
        std::vector<std::int32_t> map;
        for (const std::string& name : reader_.references()) {
            map.push_back(chroms_->id(name));
        }
        return map;
    }

    void fill(RawBatch& batch, std::size_t molecules) override {
        batch.first_index = yielded_;
        batch.chrom_names = names_;
        BamRecord record;
        while (batch.molecules < molecules && (limit_ == 0 || yielded_ < limit_)) {
            if (want_supp_) {
                // --outWalks: the supplementary records with an XA tag follow their primary record.
                std::vector<SuppXa> supp;
                while (true) {
                    if (!has_pending_) {
                        if (!next_primary(reader_, pending_)) {
                            break;
                        }
                        has_pending_ = true;
                    }
                    if ((pending_.flag() & kUnmapped) == 0) {
                        break;
                    }
                    has_pending_ = false;
                }
                if (!has_pending_) {
                    break;
                }
                record = std::move(pending_);
                pending_ = BamRecord();
                has_pending_ = false;
                BamRecord other;
                while (reader_.read(other)) {
                    if ((other.flag() & kNotPrimary) == 0) {
                        pending_ = std::move(other);
                        has_pending_ = true;
                        break;
                    }
                    if ((other.flag() & 0x900) == 0x800) {
                        const char* xa = other.tag_z("XA");
                        if (xa != nullptr && other.qname_cstr() == record.qname()) {
                            supp.push_back(SuppXa{other.tid(), other.pos(), (other.flag() & 0x10) != 0, xa});
                        }
                    }
                    other = BamRecord();
                }
                batch.supp.insert(batch.supp.end(), supp.begin(), supp.end());
                batch.supp_end.push_back(batch.supp.size());
            } else {
                if (!reader_.read(record)) {
                    break;
                }
                if ((record.flag() & (kNotPrimary | kUnmapped)) != 0) {
                    continue;
                }
            }
            batch.records.push_back(std::move(record));
            record = BamRecord();
            ++batch.molecules;
            ++yielded_;
        }
    }

  private:
    BamReader reader_;
    std::shared_ptr<ChromTable> chroms_;
    NameListPtr names_;
    std::int64_t limit_;
    std::int64_t yielded_ = 0;
    bool want_supp_ = false;
    BamRecord pending_;
    bool has_pending_ = false;
};

// csv.DictReader semantics for the plain tables: comma separated, double quotes
// around a field, "" inside a quoted field.
void split_quoted(const std::string& line, std::vector<std::string>& fields) {
    fields.clear();
    std::string field;
    bool quoted = false;
    for (std::size_t i = 0; i < line.size(); ++i) {
        const char c = line[i];
        if (quoted) {
            if (c == '"') {
                if (i + 1 < line.size() && line[i + 1] == '"') {
                    field.push_back('"');
                    ++i;
                } else {
                    quoted = false;
                }
            } else {
                field.push_back(c);
            }
        } else if (c == '"') {
            quoted = true;
        } else if (c == ',') {
            fields.push_back(std::move(field));
            field.clear();
        } else {
            field.push_back(c);
        }
    }
    fields.push_back(std::move(field));
}

// The fields of a line as views. A line without quotes (all lines of the
// published tables) is cut in place; `storage` holds the unquoted fields of the
// other lines and must outlive the views.
void split_csv(const std::string& line, std::vector<std::string_view>& fields, std::vector<std::string>& storage) {
    fields.clear();
    if (line.find('"') == std::string::npos) {
        std::size_t begin = 0;
        while (true) {
            const std::size_t end = line.find(',', begin);
            if (end == std::string::npos) {
                fields.emplace_back(line.data() + begin, line.size() - begin);
                return;
            }
            fields.emplace_back(line.data() + begin, end - begin);
            begin = end + 1;
        }
    }
    split_quoted(line, storage);
    for (const std::string& f : storage) {
        fields.emplace_back(f);
    }
}

std::int64_t to_integer(std::string_view text, const char* column) {
    std::int64_t value = 0;
    std::size_t begin = 0;
    std::size_t end = text.size();
    while (begin < end && (text[begin] == ' ' || text[begin] == '\t')) {
        ++begin;
    }
    while (end > begin && (text[end - 1] == ' ' || text[end - 1] == '\t')) {
        --end;
    }
    if (begin < end && text[begin] == '+') {
        ++begin;
    }
    const auto result = std::from_chars(text.data() + begin, text.data() + end, value);
    if (result.ec != std::errc() || result.ptr != text.data() + end) {
        fail(std::string("Pore-C table: '") + std::string(text) + "' in column " + column + " is not an integer");
    }
    return value;
}

class TableSource final : public Source {
  public:
    TableSource(std::vector<std::string> files, std::int64_t limit)
        : files_(std::move(files)), limit_(limit), names_(std::make_shared<NameList>()) {}

    [[nodiscard]] NameListPtr names() const override { return names_; }
    [[nodiscard]] const NameList& all_names() const { return *names_; }
    [[nodiscard]] std::vector<std::int64_t> lengths() const override {
        std::vector<std::int64_t> out = lengths_;
        out.resize(names_->size(), 0);
        return out;
    }

    void fill(RawBatch& batch, std::size_t molecules) override {
        batch.first_index = yielded_;
        std::string name;
        std::vector<Fragment> fragments;
        while (batch.molecules < molecules && (limit_ == 0 || yielded_ < limit_)) {
            if (!next(name, fragments)) {
                break;
            }
            batch.names.push_back(name);
            batch.fragments.insert(batch.fragments.end(), fragments.begin(), fragments.end());
            batch.fragment_end.push_back(batch.fragments.size());
            ++batch.molecules;
            ++yielded_;
        }
        batch.chrom_names = names_;
    }

  private:
    void open_next() {
        reader_ = std::make_unique<text::LineReader>(files_[file_index_++]);
        std::string header;
        if (!reader_->next(header)) {
            reader_.reset();
            return;
        }
        if (!header.empty() && header.back() == '\r') {
            header.pop_back();
        }
        std::vector<std::string> columns;
        split_quoted(header, columns);
        const auto find = [&](const char* column, bool required) {
            for (std::size_t i = 0; i < columns.size(); ++i) {
                if (columns[i] == column) {
                    return static_cast<int>(i);
                }
            }
            if (required) {
                fail(std::string("Pore-C table without the column ") + column);
            }
            return -1;
        };
        column_name_ = find("read_name", true);
        column_read_start_ = find("read_start", true);
        column_read_end_ = find("read_end", true);
        column_strand_ = find("strand", true);
        column_chrom_ = find("chrom", true);
        column_start_ = find("start", true);
        column_end_ = find("end", true);
        column_mapq_ = find("MapQual", true);
        column_left_ = find("LvdF_pdist", false);
        column_right_ = find("RvdF_pdist", false);
        column_length_ = find("chrom_length", false);
        column_count_ = columns.size();
    }

    std::int32_t chrom_id(std::string_view name) {
        if (name == last_chrom_) {
            return last_chrom_id_;
        }
        const std::string key(name);
        auto found = ids_.find(key);
        if (found == ids_.end()) {
            found = ids_.emplace(key, static_cast<std::int32_t>(names_->size())).first;
            auto copy = std::make_shared<NameList>(*names_);
            copy->push_back(key);
            names_ = copy;
        }
        last_chrom_ = key;
        last_chrom_id_ = found->second;
        return found->second;
    }

    // Parses the fields into a fragment; returns the read name (a view into the fields).
    std::string_view parse(const std::vector<std::string_view>& f, Fragment& g) {
        if (f.size() < column_count_) {
            fail("Pore-C table: a row has fewer fields than the header");
        }
        g.read_start = static_cast<std::int32_t>(to_integer(f[static_cast<std::size_t>(column_read_start_)], "read_start"));
        g.read_end = static_cast<std::int32_t>(to_integer(f[static_cast<std::size_t>(column_read_end_)], "read_end"));
        const std::string_view strand = f[static_cast<std::size_t>(column_strand_)];
        if (strand != "+" && strand != "-") {
            fail("Pore-C table: strand '" + std::string(strand) + "' is neither + nor -");
        }
        g.plus = strand == "+";
        g.chrom = chrom_id(f[static_cast<std::size_t>(column_chrom_)]);
        if (column_length_ >= 0) {
            const auto id = static_cast<std::size_t>(g.chrom);
            if (lengths_.size() <= id) {
                lengths_.resize(id + 1, 0);
            }
            if (lengths_[id] == 0) {
                lengths_[id] = to_integer(f[static_cast<std::size_t>(column_length_)], "chrom_length");
            }
        }
        g.start = to_integer(f[static_cast<std::size_t>(column_start_)], "start");
        g.end = to_integer(f[static_cast<std::size_t>(column_end_)], "end");
        g.mapq = static_cast<std::int32_t>(to_integer(f[static_cast<std::size_t>(column_mapq_)], "MapQual"));
        if (column_left_ >= 0 && column_right_ >= 0) {
            g.has_pdist = true;
            g.left_dist = static_cast<std::int32_t>(to_integer(f[static_cast<std::size_t>(column_left_)], "LvdF_pdist"));
            g.right_dist = static_cast<std::int32_t>(to_integer(f[static_cast<std::size_t>(column_right_)], "RvdF_pdist"));
        }
        return f[static_cast<std::size_t>(column_name_)];
    }

    // The next molecule: consecutive rows with one read name inside a file.
    bool next(std::string& name, std::vector<Fragment>& fragments) {
        fragments.clear();
        if (has_look_) {
            name = look_name_;
            fragments.push_back(look_);
            has_look_ = false;
        }
        std::vector<std::string_view> fields;
        std::vector<std::string> storage;
        while (true) {
            if (!reader_) {
                if (file_index_ >= files_.size()) {
                    return !fragments.empty();
                }
                open_next();
                continue;
            }
            if (!reader_->next(line_)) {
                reader_.reset();
                if (!fragments.empty()) {
                    return true;
                }
                continue;
            }
            if (!line_.empty() && line_.back() == '\r') {
                line_.pop_back();
            }
            if (line_.empty()) {
                continue;
            }
            split_csv(line_, fields, storage);
            Fragment fragment;
            const std::string_view row_name = parse(fields, fragment);
            if (!fragments.empty() && row_name != name) {
                look_name_ = std::string(row_name);
                look_ = fragment;
                has_look_ = true;
                return true;
            }
            if (fragments.empty()) {
                name.assign(row_name);
            }
            fragments.push_back(fragment);
        }
    }

    std::vector<std::string> files_;
    std::int64_t limit_;
    std::int64_t yielded_ = 0;
    std::size_t file_index_ = 0;
    std::unique_ptr<text::LineReader> reader_;
    std::string line_;
    NameListPtr names_;
    std::unordered_map<std::string, std::int32_t> ids_;
    std::string look_name_;
    Fragment look_;
    bool has_look_ = false;
    std::string last_chrom_;
    std::int32_t last_chrom_id_ = -1;
    int column_name_ = -1, column_read_start_ = -1, column_read_end_ = -1, column_strand_ = -1;
    int column_chrom_ = -1, column_start_ = -1, column_end_ = -1, column_mapq_ = -1;
    int column_left_ = -1, column_right_ = -1, column_length_ = -1;
    std::vector<std::int64_t> lengths_;
    std::size_t column_count_ = 0;
};

// ---------------------------------------------------------------------------
// Per molecule work

struct ObsInfo {
    std::int64_t molecule = 0;
    std::int32_t edge = 0;
    std::int32_t loci = 0;
};

struct KeptWalk {
    std::int64_t molecule = 0;
    std::vector<Segment> segments;
};

struct BatchOutput {
    std::int64_t molecules = 0;
    std::int64_t outside = 0;  // restrict: walks without a locus in an interval
    std::int64_t library_nodes = 0;
    std::array<std::int64_t, 256> edges{};
    std::int64_t trivial = 0;
    std::array<std::int64_t, 11> loci{};
    std::string walks;     // text, then one gzip member (compressed by the worker)
    std::vector<JunctionObservation> observations;
    std::vector<ObsInfo> info;
    std::vector<KeptWalk> kept;
    std::string table;     // --outWalks: rows of the walk table (junction column holds placeholders)
};

// --outWalks: what record_walk / fragment_walk drop or have before filtering.
struct WalkHook {
    std::vector<Segment> pieces;  // BAM: all pieces in read frame, primary first; Pore-C: multi pieces
    std::int32_t read_length = 0;
};

// The genomic junctions of a hicFindJunctions --assay microc table.
class JunctionMatcher {
  public:
    explicit JunctionMatcher(const std::string& path);
    // True when the breakend pair (chromosome names) lies within `tolerance` of a table row at both ends.
    [[nodiscard]] bool matches(const std::string& chrom_a, std::int64_t pos_a, char side_a, const std::string& chrom_b,
                               std::int64_t pos_b, char side_b, std::int32_t tolerance) const;
    [[nodiscard]] std::size_t size() const noexcept { return rows_; }

  private:
    std::unordered_map<std::string, std::vector<std::pair<std::int64_t, std::int64_t>>> by_key_;
    std::size_t rows_ = 0;
};

struct Context {
    const MoleculeWalkOptions* options;
    const Enzyme* enzyme;
    bool read_motif;                     // ligation motif test on the read
    const ChromTable* chroms;            // BAM input
    const std::vector<std::int32_t>* tid_map1;
    const std::vector<std::int32_t>* tid_map2;
    const JunctionMatcher* matcher = nullptr;  // --assay microc
    const RegionSet* regions = nullptr;        // intervals (column in_region)
    const RegionSet* problem = nullptr;        // problem regions (column in_problem_region)
    bool restrict_regions = false;             // keep only walks with a locus in an interval
    const LibraryIndex* library = nullptr;     // walk nodes from a sequence library
    const std::vector<ElementInfo>* element_info = nullptr;
    const NameList* library_names = nullptr;   // chromosome names, then the names of the records
    std::int32_t library_base = 0;             // id of the first record = number of chromosomes
    [[nodiscard]] bool is_library(const Segment& s) const noexcept { return library != nullptr && s.chrom >= library_base; }
};

// A consumer that needs the context of the run (the intervals and the library of emit) gets it before the first batch.
class ContextAware {
  public:
    virtual ~ContextAware() = default;
    virtual void set_context(const Context& ctx) = 0;
};

struct Scratch {
    std::vector<CigarElement> cigar;
    std::vector<CigarElement> cigar_scratch;
    std::vector<SaHit> sa_scratch;
    std::string seq;
    std::string library_seq;
    std::unique_ptr<ReferenceFasta> reference;
    std::unique_ptr<SiteTest> site;
};

// The node of the library for read_seq[from, to), when the piece is long enough and matches a record.
void library_node(const Context& ctx, std::string_view read_seq, std::int32_t from, std::int32_t to,
                  std::vector<Segment>& out) {
    const MoleculeWalkOptions& o = *ctx.options;
    if (to - from < std::max(o.library_min_length, o.max_gap + 1)) {
        return;
    }
    const auto hit = ctx.library->search(read_seq.substr(static_cast<std::size_t>(from), static_cast<std::size_t>(to - from)),
                                         o.library_min_hits);
    if (!hit) {
        return;
    }
    Segment node;
    node.qs = from + hit->query_start;
    node.qe = from + hit->query_end;
    node.chrom = ctx.library_base + hit->element;
    node.rs = hit->start;
    node.re = hit->end;
    node.same_strand = hit->strand == '+';
    node.mapq = 60;
    out.push_back(node);
}

// Adds the nodes of the library for the unaligned pieces of the read: before the first piece, between
// two pieces and after the last. `read_seq` is the read as it was sequenced.
void add_library_nodes(const Context& ctx, std::string_view read_seq, std::int32_t read_length, Walk& walk) {
    std::vector<Segment> out;
    std::int32_t cursor = 0;
    for (const Segment& s : walk.segments) {
        library_node(ctx, read_seq, cursor, std::max(cursor, s.qs), out);
        out.push_back(s);
        cursor = std::max(cursor, s.qe);
    }
    library_node(ctx, read_seq, cursor, read_length, out);
    walk.segments = std::move(out);
}

// The walk of one alignment record: primary and SA pieces in the read frame,
// merged where contiguous, with the edge symbols. `seq` receives the read in
// sequencing orientation when the motif test needs it.
void record_walk(const Context& ctx, Scratch& scratch, const BamRecord& record,
                 const std::vector<std::int32_t>& tid_map, const NameList& names, Walk& walk,
                 WalkHook* hook = nullptr) {
    walk.segments.clear();
    walk.edges.clear();
    const MoleculeWalkOptions& o = *ctx.options;
    record.cigar_into(scratch.cigar);
    std::int32_t read_length = 0;
    for (const CigarElement& e : scratch.cigar) {
        switch (e.op) {
            case 'M': case 'I': case 'S': case 'H': case '=': case 'X':
                read_length += static_cast<std::int32_t>(e.length);
                break;
            default:
                break;
        }
    }
    const bool reverse = (record.flag() & 0x10) != 0;
    PrimaryAlignment primary;
    primary.chrom = tid_map[static_cast<std::size_t>(record.tid())];
    primary.pos = record.pos();
    primary.reverse = reverse;
    primary.mapq = record.mapq();
    primary.seq_length = read_length;
    primary.cigar = &scratch.cigar;
    const char* sa_text = record.tag_z("SA");
    const std::string_view sa = sa_text != nullptr ? std::string_view(sa_text) : std::string_view();
    read_segments(primary, sa, *ctx.chroms, walk.segments, scratch.sa_scratch, scratch.cigar_scratch, false);
    to_read_frame(walk.segments, read_length, reverse);
    if (hook != nullptr) {
        hook->pieces = walk.segments;
        hook->read_length = read_length;
    }
    filter_pieces(walk.segments, o.min_mapq, o.min_len);
    sort_by_query_start(walk.segments);
    merge_contiguous(walk.segments, o.min_event);
    if (ctx.library != nullptr) {
        record.sequence_into(scratch.library_seq);
        if (reverse) {
            scratch.library_seq = reverse_complement_acgtn(scratch.library_seq);
        }
        if (static_cast<std::int32_t>(scratch.library_seq.size()) == read_length) {
            add_library_nodes(ctx, scratch.library_seq, read_length, walk);
        }
    }
    if (walk.segments.size() < 2) {
        return;
    }
    scratch.seq.clear();
    if (ctx.read_motif) {
        record.sequence_into(scratch.seq);
        if (reverse) {
            scratch.seq = reverse_complement_acgtn(scratch.seq);
        }
    }
    SiteTest& site = *scratch.site;
    for (std::size_t i = 0; i + 1 < walk.segments.size(); ++i) {
        const Segment& a = walk.segments[i];
        const Segment& b = walk.segments[i + 1];
        if (ctx.is_library(a) || ctx.is_library(b)) {
            walk.edges.push_back(kEdgeLibrary);
            continue;
        }
        walk.edges.push_back(edge_symbol(a, b, o.max_gap, [&] {
            if (ctx.matcher != nullptr) {
                // Micro-C / Omni-C: a ligation unless the edge is a called genomic junction
                const Breakend ea = leaving_breakend(a);
                const Breakend eb = entering_breakend(b);
                return !ctx.matcher->matches(names[static_cast<std::size_t>(ea.chrom)], ea.pos, ea.side,
                                             names[static_cast<std::size_t>(eb.chrom)], eb.pos, eb.side,
                                             o.cluster_distance);
            }
            if (ctx.read_motif && !scratch.seq.empty() &&
                has_ligation_motif(*ctx.enzyme, scratch.seq, split_point(a.qe, b.qs))) {
                return true;
            }
            if (!site.enabled()) {
                return false;
            }
            const Breakend ea = leaving_breakend(a);
            const Breakend eb = entering_breakend(b);
            return site.near(names[static_cast<std::size_t>(ea.chrom)], ea.pos) &&
                   site.near(names[static_cast<std::size_t>(eb.chrom)], eb.pos);
        }));
    }
}

// An unmapped mate (a read that is entirely vector, virus or transposon sequence) is one library node.
void unmapped_walk(const Context& ctx, Scratch& scratch, const BamRecord& record, Walk& walk) {
    walk.segments.clear();
    walk.edges.clear();
    record.sequence_into(scratch.library_seq);
    library_node(ctx, scratch.library_seq, 0, static_cast<std::int32_t>(scratch.library_seq.size()), walk.segments);
}

void fragment_walk(const Context& ctx, Scratch& scratch, const Fragment* begin, const Fragment* end,
                   const NameList& names, Walk& walk, WalkHook* hook = nullptr) {
    walk.segments.clear();
    walk.edges.clear();
    if (hook != nullptr) {
        hook->pieces.clear();
        hook->read_length = -1;
    }
    const MoleculeWalkOptions& o = *ctx.options;
    std::vector<const Fragment*> rows;
    for (const Fragment* g = begin; g != end; ++g) {
        rows.push_back(g);
    }
    std::stable_sort(rows.begin(), rows.end(),
                     [](const Fragment* a, const Fragment* b) { return a->read_start < b->read_start; });
    std::vector<std::pair<std::int32_t, std::int32_t>> ends;  // distance of entry and exit to a site
    for (const Fragment* g : rows) {
        if (hook != nullptr && g->read_end - g->read_start >= o.min_len) {
            Segment m;
            m.chrom = g->chrom;
            m.rs = g->start;
            m.re = g->end;
            m.same_strand = g->plus;
            m.qs = g->read_start;
            m.qe = g->read_end;
            m.mapq = g->mapq;
            hook->pieces.push_back(m);
        }
        if (g->mapq < o.min_mapq || g->read_end - g->read_start < o.min_len) {
            continue;
        }
        Segment s;
        s.chrom = g->chrom;
        s.rs = g->start;
        s.re = g->end;
        s.same_strand = g->plus;
        s.qs = g->read_start;
        s.qe = g->read_end;
        s.mapq = g->mapq;
        std::int32_t left;
        std::int32_t right;
        if (g->has_pdist) {
            left = g->left_dist;
            right = g->right_dist;
        } else if (scratch.site->enabled()) {
            const std::string& chrom = names[static_cast<std::size_t>(s.chrom)];
            left = scratch.site->near(chrom, s.rs) ? 0 : o.site_tolerance + 1;
            right = scratch.site->near(chrom, s.re - 1) ? 0 : o.site_tolerance + 1;
        } else {
            fail("Pore-C table without LvdF_pdist/RvdF_pdist: give --reference and --enzyme");
        }
        walk.segments.push_back(s);
        ends.push_back(g->plus ? std::make_pair(left, right) : std::make_pair(right, left));
    }
    std::vector<char> ligated;
    for (std::size_t i = 0; i + 1 < walk.segments.size(); ++i) {
        ligated.push_back(ends[i].second <= o.site_tolerance && ends[i + 1].first <= o.site_tolerance ? 1 : 0);
    }
    merge_contiguous(walk.segments, o.min_event, &ligated);
    for (std::size_t i = 0; i + 1 < walk.segments.size(); ++i) {
        walk.edges.push_back(
            edge_symbol(walk.segments[i], walk.segments[i + 1], o.max_gap, [&] { return ligated[i] != 0; }));
    }
}

// `full` is the walk with the nodes of the library, `walk` the one without them (the walk of a run
// without a library, from the same reads): everything that is counted and called (loci, edges,
// junctions, contacts) uses `walk`, so that a library does not change it. `edge_obs`, when given,
// receives for each edge of `walk` the observation the walk table reports.
void emit(const Context& ctx, BatchOutput& out, std::int64_t index, const std::string& name, const Walk& full,
          const Walk& walk, const NameList& names, std::vector<std::int32_t>* edge_obs = nullptr) {
    if (edge_obs != nullptr) {
        edge_obs->assign(walk.edges.size(), -1);
    }
    ++out.molecules;
    if (walk.segments.empty()) {
        return;  // nothing aligned (a walk of library nodes only is not reported)
    }
    bool in_region = false;
    bool in_problem = false;
    if (ctx.regions != nullptr || ctx.problem != nullptr) {
        for (const Segment& segment : walk.segments) {
            const std::string& chrom = names[static_cast<std::size_t>(segment.chrom)];
            in_region = in_region || (ctx.regions != nullptr && ctx.regions->overlaps(chrom, segment.rs, segment.re));
            in_problem = in_problem || (ctx.problem != nullptr && ctx.problem->overlaps(chrom, segment.rs, segment.re));
        }
        if (ctx.restrict_regions && !in_region) {
            ++out.outside;
            return;
        }
    }
    const std::int32_t loci = count_loci(walk.segments);
    ++out.loci[static_cast<std::size_t>(std::min(loci, 10))];
    out.walks += name;
    out.walks.push_back('\t');
    out.walks += std::to_string(loci);
    out.walks.push_back('\t');
    append_walk_text(out.walks, full, names);
    if (ctx.library != nullptr) {
        std::string classes;
        for (const Segment& node : full.segments) {
            if (ctx.is_library(node)) {
                const std::string& cls = (*ctx.element_info)[static_cast<std::size_t>(node.chrom - ctx.library_base)].cls;
                classes += (classes.empty() ? "" : ",") + (cls.empty() ? std::string("other") : cls);
                ++out.library_nodes;
            }
        }
        out.walks += '\t' + (classes.empty() ? std::string(".") : classes);
        for (const char edge : full.edges) {
            if (edge == kEdgeLibrary) {
                ++out.edges[static_cast<unsigned char>(edge)];
            }
        }
    }
    if (ctx.regions != nullptr) {
        out.walks += in_region ? "\t1" : "\t0";
    }
    if (ctx.problem != nullptr) {
        out.walks += in_problem ? "\t1" : "\t0";
    }
    out.walks.push_back('\n');
    bool has_genomic = false;
    for (std::size_t i = 0; i < walk.edges.size(); ++i) {
        const char edge = walk.edges[i];
        ++out.edges[static_cast<unsigned char>(edge)];
        if (edge != kEdgeGenomic) {
            continue;
        }
        JunctionObservation observation;
        if (!genomic_edge_observation(walk.segments, i, ctx.options->min_event, observation)) {
            ++out.trivial;
            continue;
        }
        if (edge_obs != nullptr) {
            (*edge_obs)[i] = static_cast<std::int32_t>(out.observations.size());
        }
        out.observations.push_back(observation);
        out.info.push_back(ObsInfo{index, static_cast<std::int32_t>(i), loci});
        has_genomic = true;
    }
    if (has_genomic) {
        out.kept.push_back(KeptWalk{index, walk.segments});
    }
}

// --outWalks: the items of one BAM record. `walk_uniques` is the number of segments of its walk.
WalkTableOptions table_options_of(const MoleculeWalkOptions& o) {
    return WalkTableOptions{o.min_mapq, o.min_len, o.min_event, o.max_gap, o.max_unplaced_seq};
}

void record_items(const Context& ctx, const BamRecord& record, const std::vector<std::int32_t>& tid_map,
                  const RawBatch& batch, std::size_t record_index, bool mapped, const WalkHook& hook,
                  std::size_t walk_uniques, std::string& sequenced, std::vector<WalkItem>& items) {
    const std::int32_t read_length = mapped ? hook.read_length : record.sequence_length();
    const std::size_t supp_begin = record_index == 0 ? 0 : batch.supp_end[record_index - 1];
    const std::size_t supp_end = batch.supp_end[record_index];
    std::vector<std::string> alts(hook.pieces.size());
    for (std::size_t j = 0; j < hook.pieces.size(); ++j) {
        const Segment& piece = hook.pieces[j];
        if (j == 0) {
            const char* xa = record.tag_z("XA");
            if (xa != nullptr) {
                alts[j] = xa;
            }
            continue;
        }
        for (std::size_t k = supp_begin; k < supp_end; ++k) {
            const SuppXa& x = batch.supp[k];
            if (x.tid >= 0 && tid_map[static_cast<std::size_t>(x.tid)] == piece.chrom && x.pos == piece.rs &&
                x.reverse == !piece.same_strand) {
                alts[j] = x.xa;
                break;
            }
        }
    }
    const bool have_sequence = record.sequence_length() == read_length && read_length > 0;
    sequenced.clear();
    if (have_sequence) {
        record.sequence_into(sequenced);
        if (mapped && (record.flag() & 0x10) != 0) {
            sequenced = reverse_complement_acgtn(sequenced);
        }
    }
    make_walk_items(hook.pieces, alts, walk_uniques, read_length, have_sequence ? &sequenced : nullptr,
                    table_options_of(*ctx.options), items);
}


// The walk of every molecule of the batch, in file order; on_molecule(index, name, full, walk, names, items)
// is called for every molecule, also one without a walk. `full` has the nodes of the library, `walk` is the
// walk without them; `items` is null without --outWalks.
template <class OnMolecule>
void process_batch(const Context& ctx, const RawBatch& batch, OnMolecule&& on_molecule) {
    const MoleculeWalkOptions& o = *ctx.options;
    const bool table = !o.out_walks.empty();
    Scratch scratch;
    if (!o.reference.empty()) {
        scratch.reference = std::make_unique<ReferenceFasta>(o.reference);
    }
    scratch.site = std::make_unique<SiteTest>(scratch.reference.get(), *ctx.enzyme, o.site_tolerance);
    const NameList& names = ctx.library_names != nullptr ? *ctx.library_names : *batch.chrom_names;
    Context plain = ctx;  // the same run without the library
    plain.library = nullptr;
    Walk walk;
    Walk genomic;  // the walk without the library: the one that is called and that --outWalks describes
    const bool with_library = ctx.library != nullptr;
    // --outWalks describes the genomic walk, so the hooks are filled by the run without the library.
    const Context& genomic_ctx = with_library ? plain : ctx;
    WalkHook hook1;
    WalkHook hook2;
    std::vector<WalkItem> items1;
    std::vector<WalkItem> items2;
    std::string sequenced;
    if (o.input == WalkInput::HicMates) {
        Walk read1;
        Walk read2;
        Walk plain1;
        Walk plain2;
        const auto mate_walk = [&](const Context& c, const BamRecord& r, const std::vector<std::int32_t>& tid_map,
                                   Walk& into, WalkHook* hook) {
            into.segments.clear();
            into.edges.clear();
            if (hook != nullptr) {
                hook->pieces.clear();
            }
            if ((r.flag() & kUnmapped) == 0) {
                record_walk(c, scratch, r, tid_map, names, into, hook);
            } else if (c.library != nullptr) {
                unmapped_walk(c, scratch, r, into);
            }
        };
        for (std::size_t m = 0; m < batch.molecules; ++m) {
            const BamRecord& r1 = batch.records[2 * m];
            const BamRecord& r2 = batch.records[2 * m + 1];
            mate_walk(ctx, r1, *ctx.tid_map1, read1, with_library || !table ? nullptr : &hook1);
            mate_walk(ctx, r2, *ctx.tid_map2, read2, with_library || !table ? nullptr : &hook2);
            walk = join_mates(read1, read2, o.min_event);
            if (with_library) {
                mate_walk(plain, r1, *ctx.tid_map1, plain1, table ? &hook1 : nullptr);
                mate_walk(plain, r2, *ctx.tid_map2, plain2, table ? &hook2 : nullptr);
                genomic = join_mates(plain1, plain2, o.min_event);
            }
            const Walk& called = with_library ? genomic : walk;
            const Walk& called1 = with_library ? plain1 : read1;
            const Walk& called2 = with_library ? plain2 : read2;
            const std::int64_t index = batch.first_index + static_cast<std::int64_t>(m);
            WalkTableItems items;
            if (table) {
                const bool mapped1 = (r1.flag() & kUnmapped) == 0;
                const bool mapped2 = (r2.flag() & kUnmapped) == 0;
                record_items(genomic_ctx, r1, *ctx.tid_map1, batch, 2 * m, mapped1, hook1, called1.segments.size(),
                             sequenced, items1);
                record_items(genomic_ctx, r2, *ctx.tid_map2, batch, 2 * m + 1, mapped2, hook2,
                             called2.segments.size(), sequenced, items2);
                items.first = &items1;
                items.second = &items2;
            }
            on_molecule(index, r1.qname(), walk, called, names, table ? &items : nullptr);
        }
    } else if (o.input == WalkInput::LongReads) {
        for (std::size_t m = 0; m < batch.molecules; ++m) {
            record_walk(ctx, scratch, batch.records[m], *ctx.tid_map1, names, walk,
                        with_library || !table ? nullptr : &hook1);
            if (with_library) {
                record_walk(plain, scratch, batch.records[m], *ctx.tid_map1, names, genomic, table ? &hook1 : nullptr);
            }
            const Walk& called = with_library ? genomic : walk;
            const std::int64_t index = batch.first_index + static_cast<std::int64_t>(m);
            WalkTableItems items;
            if (table) {
                record_items(genomic_ctx, batch.records[m], *ctx.tid_map1, batch, m, true, hook1,
                             called.segments.size(), sequenced, items1);
                items.first = &items1;
            }
            on_molecule(index, batch.records[m].qname(), walk, called, names, table ? &items : nullptr);
        }
    } else {
        std::size_t begin = 0;
        for (std::size_t m = 0; m < batch.molecules; ++m) {
            const std::size_t end = batch.fragment_end[m];
            fragment_walk(ctx, scratch, batch.fragments.data() + begin, batch.fragments.data() + end, names, walk,
                          table ? &hook1 : nullptr);
            const std::int64_t index = batch.first_index + static_cast<std::int64_t>(m);
            WalkTableItems items;
            if (table) {
                make_walk_items(hook1.pieces, {}, walk.segments.size(), -1, nullptr, table_options_of(o), items1);
                items.first = &items1;
            }
            on_molecule(index, batch.names[m], walk, walk, names, table ? &items : nullptr);
            begin = end;
        }
    }
}

// ---------------------------------------------------------------------------
// Tables

// "name=value" joined by spaces (the "#" line of junctions.tsv).
std::string joined_counters(const std::map<std::string, std::int64_t>& counters) {
    std::string line;
    for (const auto& [name, value] : counters) {
        if (!line.empty()) {
            line.push_back(' ');
        }
        line += name + "=" + std::to_string(value);
    }
    return line;
}

// --outWalks: the final walk table. Reads the spilled rows, replaces the junction
// placeholders by the id of the called junction (or '.'), writes the header and
// counts segments per status, edges per symbol and molecules with two or more
// called junctions.
void write_walk_table(const MoleculeWalkOptions& o, const std::string& spill, std::size_t observation_count,
                      const std::vector<std::int32_t>& cluster_of, const std::vector<std::string>& junction_id,
                      std::map<std::string, std::int64_t>& stats) {
    const bool gz = o.out_walks.size() > 3 && o.out_walks.compare(o.out_walks.size() - 3, 3, ".gz") == 0;
    text::TextWriter writer(o.out_walks, gz);
    const char* source = o.input == WalkInput::HicMates ? "hic" : (o.input == WalkInput::LongReads ? "bam" : "porec");
    writer.write(std::string("#format=hicexplorer-walks version=1 source=") + source + " enzyme=" + o.enzyme +
                 " minMapq=" + std::to_string(o.min_mapq) + "\n");
    writer.write(std::string("#molecule_id\tread_name\tseg_index\tpart\tstatus\tchrom\tstart\tend\tstrand\t"
                             "query_start\tquery_end\tmapq\talt\tedge_next\tjunction_next\tseq\n"));
    text::LineReader reader(spill);
    std::string line;
    std::string rewritten;
    std::string last_molecule;
    std::int64_t junctions_in_molecule = 0;
    const auto close_molecule = [&]() {
        if (junctions_in_molecule >= 2) {
            ++stats["molecules_with_2plus_junctions"];
        }
        junctions_in_molecule = 0;
    };
    while (reader.next(line)) {
        // fields: 0 molecule, 3 part, 4 status, 13 edge, 14 junction
        std::size_t field_start[17];
        std::size_t n = 0;
        field_start[n++] = 0;
        for (std::size_t i = 0; i < line.size() && n < 17; ++i) {
            if (line[i] == '\t') {
                field_start[n++] = i + 1;
            }
        }
        if (n < 16) {
            fail("internal error: malformed walk table row");
        }
        field_start[n] = line.size() + 1;
        const auto field = [&](std::size_t k) {
            return std::string_view(line).substr(field_start[k], field_start[k + 1] - field_start[k] - 1);
        };
        const std::string_view molecule = field(0);
        if (molecule != last_molecule) {
            if (!last_molecule.empty()) {
                close_molecule();
            }
            last_molecule.assign(molecule);
            ++stats["molecules"];
        }
        ++stats[std::string("segments_") + std::string(field(4))];
        const std::string_view edge = field(13);
        if (edge != "-") {
            ++stats[std::string("edge") + std::string(edge)];
        }
        std::string_view junction = field(14);
        std::string id = ".";
        if (!junction.empty() && junction[0] == '\x01') {
            std::size_t index = 0;
            for (std::size_t k = 1; k < junction.size(); ++k) {
                index = index * 10 + static_cast<std::size_t>(junction[k] - '0');
            }
            if (index >= observation_count) {
                fail("internal error: junction placeholder out of range");
            }
            const std::int32_t cluster = cluster_of[index];
            if (cluster >= 0 && !junction_id[static_cast<std::size_t>(cluster)].empty()) {
                id = junction_id[static_cast<std::size_t>(cluster)];
                ++junctions_in_molecule;
                ++stats["edges_with_called_junction"];
            }
        }
        rewritten.assign(line, 0, field_start[14]);
        rewritten += id;
        rewritten.append(line, field_start[15] - 1, std::string::npos);
        rewritten.push_back('\n');
        writer.write(rewritten);
    }
    if (!last_molecule.empty()) {
        close_molecule();
    }
    writer.close();
}

}  // namespace

JunctionMatcher::JunctionMatcher(const std::string& path) {
    std::ifstream in(path);
    if (!in) {
        throw std::runtime_error("cannot read junction table '" + path + "'");
    }
    std::string line;
    std::vector<std::string> header;
    while (std::getline(in, line)) {
        if (line.empty() || line[0] == '#') {
            continue;
        }
        std::vector<std::string> f;
        std::istringstream ss(line);
        std::string cell;
        while (std::getline(ss, cell, '\t')) {
            f.push_back(cell);
        }
        if (header.empty()) {
            header = f;
            continue;
        }
        std::size_t klass = header.size();
        for (std::size_t i = 0; i < header.size(); ++i) {
            if (header[i] == "assay_class") {
                klass = i;
            }
        }
        if (f.size() < 6 || (klass < f.size() && f[klass] != "genomic")) {
            continue;
        }
        by_key_[f[0] + '|' + f[3] + '|' + f[2] + f[5]].emplace_back(std::atoll(f[1].c_str()), std::atoll(f[4].c_str()));
        ++rows_;
    }
    if (header.empty()) {
        throw std::runtime_error("junction table '" + path + "' has no header");
    }
    for (auto& [key, rows] : by_key_) {
        std::sort(rows.begin(), rows.end());
    }
}

bool JunctionMatcher::matches(const std::string& chrom_a, std::int64_t pos_a, char side_a, const std::string& chrom_b,
                              std::int64_t pos_b, char side_b, std::int32_t tolerance) const {
    // the table lists the smaller breakend first (chromosome name, position, side L < R)
    const bool swap = std::tie(chrom_b, pos_b, side_b) < std::tie(chrom_a, pos_a, side_a);
    const std::string& c1 = swap ? chrom_b : chrom_a;
    const std::string& c2 = swap ? chrom_a : chrom_b;
    const std::int64_t p1 = swap ? pos_b : pos_a;
    const std::int64_t p2 = swap ? pos_a : pos_b;
    const char s1 = swap ? side_b : side_a;
    const char s2 = swap ? side_a : side_b;
    const auto found = by_key_.find(c1 + '|' + c2 + '|' + s1 + s2);
    if (found == by_key_.end()) {
        return false;
    }
    const auto& rows = found->second;
    auto it = std::lower_bound(rows.begin(), rows.end(), std::make_pair(p1 - tolerance, INT64_MIN));
    for (; it != rows.end() && it->first <= p1 + tolerance; ++it) {
        if (std::llabs(it->second - p2) <= tolerance) {
            return true;
        }
    }
    return false;
}

std::vector<std::pair<std::string, std::int64_t>> scan_table_chromosomes(const std::vector<std::string>& files,
                                                                          std::int64_t molecules) {
    if (files.empty()) {
        fail("no table");
    }
    TableSource source({files.front()}, molecules);
    RawBatch batch;
    source.fill(batch, static_cast<std::size_t>(std::max<std::int64_t>(molecules, 1)));
    const NameList names = *source.names();
    const std::vector<std::int64_t> lengths = source.lengths();
    std::vector<std::pair<std::string, std::int64_t>> out;
    for (std::size_t i = 0; i < names.size(); ++i) {
        out.emplace_back(names[i], lengths[i]);
    }
    return out;
}

WalkRun run_walk_pipeline(const MoleculeWalkOptions& o, WalkConsumer& consumer) {
    if (o.assay != "hic" && o.assay != "microc") {
        fail("unknown assay '" + o.assay + "' (hic or microc)");
    }
    const bool microc = o.assay == "microc";
    if (microc && o.junctions.empty()) {
        fail("--assay microc needs --junctions (a table of hicFindJunctions --assay microc)");
    }
    if (microc && o.input == WalkInput::PoreCTable) {
        fail("--assay microc applies to BAM input");
    }
    const Enzyme& enzyme = enzyme_by_name(microc ? std::string("none") : o.enzyme);
    std::unique_ptr<JunctionMatcher> matcher;
    if (microc) {
        matcher = std::make_unique<JunctionMatcher>(o.junctions);
    }
    if (o.files.empty() || (o.input == WalkInput::HicMates && o.files.size() != 2) ||
        (o.input == WalkInput::LongReads && o.files.size() != 1)) {
        fail("wrong number of input files");
    }
    std::unique_ptr<Source> source;
    std::unique_ptr<std::vector<std::int32_t>> map1;
    std::unique_ptr<std::vector<std::int32_t>> map2;
    const ChromTable* chroms = nullptr;
    if (o.input == WalkInput::HicMates) {
        auto hic = std::make_unique<HicSource>(o.files[0], o.files[1], o.max_molecules, !o.out_walks.empty());
        map1 = std::make_unique<std::vector<std::int32_t>>(hic->tid_map(1));
        map2 = std::make_unique<std::vector<std::int32_t>>(hic->tid_map(2));
        chroms = &hic->chroms();
        source = std::move(hic);
    } else if (o.input == WalkInput::LongReads) {
        auto reads = std::make_unique<LongReadSource>(o.files[0], o.max_molecules, !o.out_walks.empty());
        map1 = std::make_unique<std::vector<std::int32_t>>(reads->tid_map());
        chroms = &reads->chroms();
        source = std::move(reads);
    } else {
        source = std::make_unique<TableSource>(o.files, o.max_molecules);
    }
    Context ctx{&o, &enzyme, o.input == WalkInput::HicMates || o.read_motif, chroms, map1.get(), map2.get()};
    ctx.matcher = matcher.get();

    // Search modes and resources.
    auto selected_ptr = std::make_shared<SelectedResources>();
    SelectedResources& selected = *selected_ptr;
    const SelectionRequest& wanted = o.selection;
    if (!wanted.region_files.empty() || !wanted.problem_files.empty() || !wanted.resources.empty() ||
        !wanted.species.empty() || !wanted.classify.empty()) {
        std::vector<std::string> header_names;
        std::vector<std::int64_t> header_lengths;
        if (!source->header(header_names, header_lengths)) {
            // Pore-C tables have no header: the names and lengths of the reference index
            if (o.reference.empty()) {
                fail("intervals and resources with --poreCTable need --reference (names and lengths of the chromosomes)");
            }
            ReferenceFasta indexed(o.reference);  // builds the .fai when it is missing
            std::ifstream fai(o.reference + ".fai");
            std::string line;
            while (std::getline(fai, line)) {
                const std::size_t first = line.find('\t');
                const std::size_t second = line.find('\t', first + 1);
                if (first == std::string::npos || second == std::string::npos) {
                    continue;
                }
                header_names.push_back(line.substr(0, first));
                header_lengths.push_back(std::atoll(line.substr(first + 1, second - first - 1).c_str()));
            }
        }
        selected = select_resources(wanted, header_names, header_lengths);
    }
    if (o.region_min_support > 0 && !selected.has_regions) {
        fail("--regionMinSupport needs intervals (--regionsFile or a region resource)");
    }
    std::unique_ptr<LibraryIndex> library;
    std::vector<ElementInfo> element_info;
    NameList library_names;
    if (!o.libraries.empty() || !selected.sequences.empty() || !selected.classification.empty()) {
        if (o.input == WalkInput::PoreCTable) {
            fail("--library, sequence resources and --classify apply to BAM input");
        }
        std::vector<LibraryRecord> records;
        for (const std::string& path : o.libraries) {
            for (LibraryRecord& record : read_library_fasta(path)) {
                records.push_back(std::move(record));
            }
        }
        for (LibraryRecord& record : selected.sequences) {
            records.push_back(std::move(record));
        }
        for (LibraryRecord& record : selected.classification) {
            records.push_back(std::move(record));
        }
        if (records.empty()) {
            fail("the library has no sequence");
        }
        library = std::make_unique<LibraryIndex>(o.library_kmer);
        element_info = add_records(*library, records, selected.species);
        library->finish();
        library_names = *source->names();
        for (std::size_t e = 0; e < library->elements(); ++e) {
            library_names.push_back(library->name(static_cast<std::int32_t>(e)));
        }
        ctx.library = library.get();
        ctx.element_info = &element_info;
        ctx.library_names = &library_names;
        ctx.library_base = static_cast<std::int32_t>(source->names()->size());
    }
    if (selected.has_regions) {
        ctx.regions = &selected.regions;
        ctx.restrict_regions = o.regions_mode != "relax";
    }
    if (selected.has_problem) {
        ctx.problem = &selected.problem;
    }
    // Only a Hi-C read pair or a long read BAM with --read-motif has a motif test.
    if (o.input == WalkInput::PoreCTable) {
        ctx.read_motif = false;
    }


    const std::size_t per_round = std::max<std::size_t>(1, o.threads) * 2;
    const std::size_t batch_size = static_cast<std::size_t>(std::max<std::int64_t>(1, o.batch_molecules));
    const auto read_round = [&]() {
        std::vector<RawBatch> round;
        for (std::size_t i = 0; i < per_round; ++i) {
            RawBatch batch;
            source->fill(batch, batch_size);
            if (batch.molecules == 0) {
                break;
            }
            round.push_back(std::move(batch));
        }
        return round;
    };
    WalkSetup walk_setup;
    walk_setup.library = ctx.library != nullptr;
    walk_setup.regions = ctx.regions != nullptr;
    walk_setup.problem = ctx.problem != nullptr;
    consumer.begin(walk_setup);
    if (auto* aware = dynamic_cast<ContextAware*>(&consumer)) {
        aware->set_context(ctx);
    }
    std::vector<RawBatch> current = read_round();
    while (!current.empty()) {
        // The next round is read while this one is processed.
        auto next = std::async(std::launch::async, read_round);
        std::vector<std::unique_ptr<WalkBatchState>> states(current.size());
        try {
            parallel_for(current.size(), o.threads, [&](std::size_t i) {
                states[i] = consumer.begin_batch();
                WalkBatchState& state = *states[i];
                process_batch(ctx, current[i],
                              [&](std::int64_t index, const std::string& name, const Walk& full, const Walk& walk,
                                  const NameList& names, const WalkTableItems* items) {
                                  consumer.molecule_detail(state, index, name, full, walk, names, items);
                              });
                consumer.end_batch(state);
            });
        } catch (...) {
            next.wait();
            throw;
        }
        for (auto& state : states) {
            consumer.merge_batch(*state);
            state.reset();
        }
        current = next.get();
    }

    WalkRun run;
    run.names = *source->names();
    run.lengths = source->lengths();
    run.chroms = source->chroms_shared();
    run.selected = selected_ptr;
    return run;
}

namespace {

// The consumer of hicMoleculeWalks: the walks file, the walk table, the counters and the junction
// observations.
class TableConsumer final : public WalkConsumer, public ContextAware {
  public:
    struct State final : WalkBatchState {
        BatchOutput out;
        std::vector<std::int32_t> edge_obs;
    };

    explicit TableConsumer(const MoleculeWalkOptions& o)
        : options_(o), want_table_(!o.out_walks.empty()), table_tmp_(o.out_walks + ".tmp"),
          table_options_(table_options_of(o)) {}

    void set_context(const Context& ctx) override { ctx_ = &ctx; }

    void begin(const WalkSetup& setup) override {
        // The walks file is a sequence of gzip members: the header and one member per
        // batch, compressed by the worker that made the batch.
        walks_ = std::make_unique<text::TextWriter>(options_.out_prefix + ".walks.tsv.gz", false);
        walks_->write(text::gzip_member(std::string("molecule\tn_loci\twalk") + (setup.library ? "\tlibrary_class" : "") +
                                        (setup.regions ? "\tin_region" : "") +
                                        (setup.problem ? "\tin_problem_region" : "") + "\n"));
        // --outWalks: the rows are spilled to a temporary file, junction ids are filled in after calling.
        if (want_table_) {
            table_writer_ = std::make_unique<text::TextWriter>(table_tmp_, false);
        }
    }

    std::unique_ptr<WalkBatchState> begin_batch() override { return std::make_unique<State>(); }

    void molecule(WalkBatchState& state, std::int64_t index, const std::string& name, const Walk& walk,
                  const std::vector<std::string>& names) override {
        molecule_detail(state, index, name, walk, walk, names, nullptr);
    }

    void molecule_detail(WalkBatchState& state, std::int64_t index, const std::string& name, const Walk& full,
                         const Walk& walk, const std::vector<std::string>& names,
                         const WalkTableItems* items) override {
        State& s = static_cast<State&>(state);
        emit(*ctx_, s.out, index, name, full, walk, names, items != nullptr ? &s.edge_obs : nullptr);
        if (items != nullptr) {
            append_walk_rows(s.out.table, index, name, *items->first, items->second, walk, s.edge_obs, names,
                             table_options_);
        }
    }

    void end_batch(WalkBatchState& state) override {
        BatchOutput& out = static_cast<State&>(state).out;
        if (!out.walks.empty()) {
            out.walks = text::gzip_member(out.walks);
        }
    }

    void merge_batch(WalkBatchState& state) override {
        BatchOutput& out = static_cast<State&>(state).out;
        walks_->write(out.walks);
        molecule_total += out.molecules;
        outside_total += out.outside;
        library_total += out.library_nodes;
        for (std::size_t e = 0; e < edge_totals.size(); ++e) {
            edge_totals[e] += out.edges[e];
        }
        trivial += out.trivial;
        for (std::size_t l = 0; l < out.loci.size(); ++l) {
            if (out.loci[l] != 0) {
                loci_histogram[static_cast<std::int32_t>(l)] += out.loci[l];
            }
        }
        if (want_table_) {
            // Batch-local observation numbers behind \x01 become global ones.
            std::string& t = out.table;
            std::string renumbered;
            renumbered.reserve(t.size() + 64);
            std::size_t from = 0;
            while (true) {
                const std::size_t mark = t.find('\x01', from);
                if (mark == std::string::npos) {
                    renumbered.append(t, from, std::string::npos);
                    break;
                }
                renumbered.append(t, from, mark - from + 1);
                std::size_t digits = mark + 1;
                std::int64_t local = 0;
                while (digits < t.size() && t[digits] >= '0' && t[digits] <= '9') {
                    local = local * 10 + (t[digits] - '0');
                    ++digits;
                }
                renumbered += std::to_string(static_cast<std::int64_t>(observations.size()) + local);
                from = digits;
            }
            table_writer_->write(renumbered);
        }
        observations.insert(observations.end(), out.observations.begin(), out.observations.end());
        info.insert(info.end(), out.info.begin(), out.info.end());
        for (KeptWalk& k : out.kept) {
            kept.push_back(std::move(k));
        }
        out = BatchOutput();
    }

    void close() { walks_->close(); }
    void close_table() {
        table_writer_->close();
        table_writer_.reset();
    }
    [[nodiscard]] const std::string& table_tmp() const { return table_tmp_; }

    std::array<std::int64_t, 256> edge_totals{};
    std::int64_t trivial = 0;
    std::int64_t molecule_total = 0;
    std::int64_t outside_total = 0;
    std::int64_t library_total = 0;
    std::map<std::int32_t, std::int64_t> loci_histogram;
    std::vector<JunctionObservation> observations;
    std::vector<ObsInfo> info;
    std::vector<KeptWalk> kept;

  private:
    const MoleculeWalkOptions& options_;
    const bool want_table_;
    const std::string table_tmp_;
    const WalkTableOptions table_options_;
    const Context* ctx_ = nullptr;
    std::unique_ptr<text::TextWriter> walks_;
    std::unique_ptr<text::TextWriter> table_writer_;
};

}  // namespace


MoleculeWalkResult run_molecule_walks(const MoleculeWalkOptions& o) {
    MoleculeWalkResult result;
    TableConsumer consumer(o);
    const WalkRun run = run_walk_pipeline(o, consumer);
    consumer.close();
    result.loci_histogram = consumer.loci_histogram;
    const std::array<std::int64_t, 256>& edge_totals = consumer.edge_totals;
    const std::int64_t trivial = consumer.trivial;
    const std::int64_t molecule_total = consumer.molecule_total;
    const std::int64_t outside_total = consumer.outside_total;
    const std::int64_t library_total = consumer.library_total;
    std::vector<JunctionObservation>& observations = consumer.observations;
    std::vector<ObsInfo>& info = consumer.info;
    std::vector<KeptWalk>& kept = consumer.kept;
    const bool want_table_flag = !o.out_walks.empty();
    const std::string& table_tmp = consumer.table_tmp();
    const RegionSet* regions_set = run.selected->has_regions ? &run.selected->regions : nullptr;
    const RegionSet* problem_set = run.selected->has_problem ? &run.selected->problem : nullptr;

    // Final chromosome ids: the byte order of the names.
    const std::vector<std::string>& provisional = run.names;
    std::shared_ptr<const ChromTable> own_table = run.chroms;
    if (own_table == nullptr) {
        own_table = std::make_shared<ChromTable>(provisional);
    }
    const ChromTable* chroms = own_table.get();
    std::vector<std::int32_t> remap;
    for (const std::string& name : provisional) {
        remap.push_back(chroms->id(name));
    }
    std::vector<std::string> final_names;
    for (std::size_t i = 0; i < chroms->size(); ++i) {
        final_names.push_back(chroms->name(static_cast<std::int32_t>(i)));
    }
    const auto mapped = [&](std::int32_t id) { return remap[static_cast<std::size_t>(id)]; };
    for (JunctionObservation& ob : observations) {
        Breakend a = ob.junction.first;
        Breakend b = ob.junction.second;
        a.chrom = mapped(a.chrom);
        b.chrom = mapped(b.chrom);
        ob.junction = canonical_pair(a, b);
        ob.dedup.chrom1 = mapped(ob.dedup.chrom1);
        ob.dedup.chrom2 = mapped(ob.dedup.chrom2);
    }
    for (KeptWalk& k : kept) {
        for (Segment& s : k.segments) {
            s.chrom = mapped(s.chrom);
        }
    }

    // Counters.
    if (molecule_total > 0) {
        result.counters["molecules"] = molecule_total;
    }
    for (std::size_t e = 0; e < edge_totals.size(); ++e) {
        if (edge_totals[e] != 0) {
            result.counters[std::string("edge") + static_cast<char>(e)] = edge_totals[e];
        }
    }
    if (trivial != 0) {
        result.counters["edge=_trivial"] = trivial;
    }
    if (library_total != 0) {
        result.counters["library_nodes"] = library_total;
    }
    if (outside_total != 0) {
        result.counters["molecules_outside_regions"] = outside_total;
    }

    // Junction clusters.
    LinkedClusters linked = cluster_junctions_single_linkage(observations, o.cluster_distance);
    count_partners(linked.clusters);
    std::vector<std::int32_t> cluster_of(observations.size(), -1);
    for (std::size_t c = 0; c < linked.members.size(); ++c) {
        for (std::int32_t k : linked.members[c]) {
            cluster_of[static_cast<std::size_t>(k)] = static_cast<std::int32_t>(c);
        }
    }
    struct Called {
        std::size_t cluster;
        std::int32_t support;
        std::int32_t multiway;
    };
    std::vector<Called> rows;
    std::vector<std::string> junction_id(linked.clusters.size());
    for (std::size_t c = 0; c < linked.clusters.size(); ++c) {
        const std::int32_t support = linked.clusters[c].support_dedup;
        std::int32_t threshold = o.min_support;
        if (o.region_min_support > 0 && regions_set != nullptr) {
            const Breakend& first = linked.clusters[c].junction.first;
            const Breakend& second = linked.clusters[c].junction.second;
            if (regions_set->contains(final_names[static_cast<std::size_t>(first.chrom)], first.pos) ||
                regions_set->contains(final_names[static_cast<std::size_t>(second.chrom)], second.pos)) {
                threshold = std::min(threshold, o.region_min_support);
            }
        }
        if (support < threshold) {
            continue;
        }
        std::vector<std::int64_t> multi;
        for (std::int32_t k : linked.members[c]) {
            if (info[static_cast<std::size_t>(k)].loci >= 3) {
                multi.push_back(info[static_cast<std::size_t>(k)].molecule);
            }
        }
        std::sort(multi.begin(), multi.end());
        multi.erase(std::unique(multi.begin(), multi.end()), multi.end());
        junction_id[c] = "J" + std::to_string(rows.size() + 1);
        rows.push_back(Called{c, support, static_cast<std::int32_t>(multi.size())});
    }
    result.called = rows.size();

    if (want_table_flag) {
        consumer.close_table();
        write_walk_table(o, table_tmp, observations.size(), cluster_of, junction_id, result.walks_stats);
        std::remove(table_tmp.c_str());
    }

    std::string& jt = result.junctions_text;
    jt = "#" + joined_counters(result.counters) + " loci_per_molecule=";
    {
        bool first = true;
        for (const auto& [loci, count] : result.loci_histogram) {
            if (!first) {
                jt.push_back(',');
            }
            first = false;
            jt += std::to_string(loci) + ":" + std::to_string(count);
        }
    }
    jt += "\nchrom1\tpos1\tside1\tchrom2\tpos2\tside2\ttype\tsupport_dedup\tsupport_reads\tgap\tpartners1\tpartners2\tid\tmultiway";
    if (regions_set != nullptr) {
        jt += "\tin_region";
    }
    if (problem_set != nullptr) {
        jt += "\tin_problem_region";
    }
    jt += "\n";
    std::vector<Called> ordered = rows;
    std::stable_sort(ordered.begin(), ordered.end(),
                     [](const Called& a, const Called& b) { return a.support > b.support; });
    for (const Called& row : ordered) {
        const JunctionCluster& c = linked.clusters[row.cluster];
        jt += final_names[static_cast<std::size_t>(c.junction.first.chrom)] + "\t" +
              std::to_string(c.junction.first.pos) + "\t" + c.junction.first.side + "\t" +
              final_names[static_cast<std::size_t>(c.junction.second.chrom)] + "\t" +
              std::to_string(c.junction.second.pos) + "\t" + c.junction.second.side + "\t" +
              junction_type_name(classify(c.junction)) + "\t" + std::to_string(row.support) + "\t" +
              std::to_string(c.support_reads) + "\t0\t" + std::to_string(c.partners_first) + "\t" +
              std::to_string(c.partners_second) + "\t" + junction_id[row.cluster] + "\t" +
              std::to_string(row.multiway);
        const auto flag = [&](const RegionSet* set) {
            const std::string& n1 = final_names[static_cast<std::size_t>(c.junction.first.chrom)];
            const std::string& n2 = final_names[static_cast<std::size_t>(c.junction.second.chrom)];
            return set->contains(n1, c.junction.first.pos) || set->contains(n2, c.junction.second.pos) ? "\t1" : "\t0";
        };
        if (regions_set != nullptr) {
            jt += flag(regions_set);
        }
        if (problem_set != nullptr) {
            jt += flag(problem_set);
        }
        jt += "\n";
    }

    // Contacts of the rearranged allele and junction pairs on one molecule.
    std::unordered_map<std::int64_t, std::size_t> kept_of;
    for (std::size_t i = 0; i < kept.size(); ++i) {
        kept_of.emplace(kept[i].molecule, i);
    }
    // Rank of each junction id in string order, for the sort of the contacts.
    std::vector<std::size_t> called_clusters;
    for (const Called& row : rows) {
        called_clusters.push_back(row.cluster);
    }
    std::vector<std::size_t> by_string(called_clusters);
    std::sort(by_string.begin(), by_string.end(),
              [&](std::size_t a, std::size_t b) { return junction_id[a] < junction_id[b]; });
    std::vector<std::size_t> rank(linked.clusters.size(), 0);
    for (std::size_t r = 0; r < by_string.size(); ++r) {
        rank[by_string[r]] = r;
    }
    struct ContactKey {
        std::size_t rank;
        char side;
        std::int32_t chrom;
        std::int64_t bin;
        std::size_t cluster;
        bool operator<(const ContactKey& o2) const {
            return std::tie(rank, side, chrom, bin) < std::tie(o2.rank, o2.side, o2.chrom, o2.bin);
        }
        bool operator==(const ContactKey& o2) const {
            return rank == o2.rank && side == o2.side && chrom == o2.chrom && bin == o2.bin;
        }
    };
    std::vector<ContactKey> contacts;
    std::vector<std::string> pair_keys;
    std::unordered_map<std::string, std::size_t> pair_index;
    std::vector<std::vector<std::pair<std::int64_t, std::int64_t>>> pair_values;
    const std::int64_t resolution = o.resolution;
    std::size_t k = 0;
    while (k < observations.size()) {
        // Observations of one molecule are consecutive.
        const std::int64_t molecule = info[k].molecule;
        std::size_t end = k;
        std::vector<std::pair<std::int32_t, std::size_t>> js;  // edge index, cluster
        while (end < observations.size() && info[end].molecule == molecule) {
            if (cluster_of[end] >= 0 && !junction_id[static_cast<std::size_t>(cluster_of[end])].empty()) {
                js.emplace_back(info[end].edge, static_cast<std::size_t>(cluster_of[end]));
            }
            ++end;
        }
        k = end;
        if (js.empty()) {
            continue;
        }
        const std::vector<Segment>& segs = kept[kept_of.at(molecule)].segments;
        for (const auto& [edge, cluster] : js) {
            for (std::size_t s = 0; s < segs.size(); ++s) {
                if (s == static_cast<std::size_t>(edge) || s == static_cast<std::size_t>(edge) + 1) {
                    continue;
                }
                const char side = s < static_cast<std::size_t>(edge) ? 'A' : 'B';
                contacts.push_back(ContactKey{rank[cluster], side, segs[s].chrom,
                                              segs[s].rs / resolution * resolution, cluster});
            }
        }
        std::sort(js.begin(), js.end(), [&](const auto& a, const auto& b) {
            return std::tie(a.first, junction_id[a.second]) < std::tie(b.first, junction_id[b.second]);
        });
        for (std::size_t n = 0; n + 1 < js.size(); ++n) {
            const std::size_t c1 = js[n].second;
            const std::size_t c2 = js[n + 1].second;
            if (c1 == c2) {
                continue;
            }
            const std::int32_t e1 = js[n].first;
            const std::int32_t e2 = js[n + 1].first;
            std::int64_t span = 0;
            for (std::int32_t s = e1 + 1; s <= e2; ++s) {
                span += segs[static_cast<std::size_t>(s)].re - segs[static_cast<std::size_t>(s)].rs;
            }
            const std::string& id1 = junction_id[c1];
            const std::string& id2 = junction_id[c2];
            const std::string key = id1 < id2 ? id1 + "\t" + id2 : id2 + "\t" + id1;
            auto found = pair_index.find(key);
            if (found == pair_index.end()) {
                found = pair_index.emplace(key, pair_keys.size()).first;
                pair_keys.push_back(key);
                pair_values.emplace_back();
            }
            pair_values[found->second].emplace_back(e2 - e1, span);
        }
    }
    std::sort(contacts.begin(), contacts.end());
    std::string& ct = result.contacts_text;
    ct = "id\tside\tchrom\tbin_start\tsegments\n";
    for (std::size_t i = 0; i < contacts.size();) {
        std::size_t j = i;
        while (j < contacts.size() && contacts[j] == contacts[i]) {
            ++j;
        }
        ct += junction_id[contacts[i].cluster] + "\t" + contacts[i].side + "\t" +
              final_names[static_cast<std::size_t>(contacts[i].chrom)] + "\t" + std::to_string(contacts[i].bin) +
              "\t" + std::to_string(j - i) + "\n";
        i = j;
    }
    std::vector<std::size_t> pair_order(pair_keys.size());
    for (std::size_t i = 0; i < pair_order.size(); ++i) {
        pair_order[i] = i;
    }
    std::stable_sort(pair_order.begin(), pair_order.end(),
                     [&](std::size_t a, std::size_t b) { return pair_values[a].size() > pair_values[b].size(); });
    std::string& pt = result.pairs_text;
    pt = "id1\tid2\tmolecules\tmedian_segments_between\tmedian_bp_between\n";
    for (std::size_t i : pair_order) {
        auto& v = pair_values[i];
        std::sort(v.begin(), v.end());
        const auto& m = v[v.size() / 2];
        pt += pair_keys[i] + "\t" + std::to_string(v.size()) + "\t" + std::to_string(m.first) + "\t" +
              std::to_string(m.second) + "\n";
    }
    result.pair_count = pair_keys.size();
    result.messages = run.selected->messages;
    return result;
}

}  // namespace hicx::sv
