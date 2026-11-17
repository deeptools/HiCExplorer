#include "hicx/sv/molecule_walks.hpp"

#include <algorithm>
#include <array>
#include <charconv>
#include <cstdlib>
#include <future>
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
#include "hicx/sv/reference.hpp"
#include "hicx/sv/walk.hpp"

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

// The raw input of a run of molecules, in file order.
struct RawBatch {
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

NameListPtr table_names(const ChromTable& chroms) {
    auto names = std::make_shared<NameList>();
    for (std::size_t i = 0; i < chroms.size(); ++i) {
        names->push_back(chroms.name(static_cast<std::int32_t>(i)));
    }
    return names;
}

class HicSource final : public Source {
  public:
    HicSource(const std::string& mate1, const std::string& mate2, std::int64_t limit)
        : reader1_(mate1), reader2_(mate2), limit_(limit) {
        std::vector<std::string> all = reader1_.references();
        all.insert(all.end(), reader2_.references().begin(), reader2_.references().end());
        chroms_ = std::make_shared<ChromTable>(all);
        names_ = table_names(*chroms_);
    }
    [[nodiscard]] const ChromTable& chroms() const { return *chroms_; }
    [[nodiscard]] std::shared_ptr<const ChromTable> chroms_shared() const override { return chroms_; }
    [[nodiscard]] NameListPtr names() const override { return names_; }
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
            if (!next_primary(reader1_, a) || !next_primary(reader2_, b)) {
                break;
            }
            if (a.qname() != b.qname()) {
                fail("mate files out of order at " + a.qname() + " / " + b.qname());
            }
            if ((a.flag() & kUnmapped) != 0 && (b.flag() & kUnmapped) != 0) {
                continue;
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
};

class LongReadSource final : public Source {
  public:
    LongReadSource(const std::string& path, std::int64_t limit) : reader_(path), limit_(limit) {
        chroms_ = std::make_shared<ChromTable>(reader_.references());
        names_ = table_names(*chroms_);
    }
    [[nodiscard]] const ChromTable& chroms() const { return *chroms_; }
    [[nodiscard]] std::shared_ptr<const ChromTable> chroms_shared() const override { return chroms_; }
    [[nodiscard]] NameListPtr names() const override { return names_; }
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
            if (!reader_.read(record)) {
                break;
            }
            if ((record.flag() & (kNotPrimary | kUnmapped)) != 0) {
                continue;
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
    std::array<std::int64_t, 256> edges{};
    std::int64_t trivial = 0;
    std::array<std::int64_t, 11> loci{};
    std::string walks;     // text, then one gzip member (compressed by the worker)
    std::vector<JunctionObservation> observations;
    std::vector<ObsInfo> info;
    std::vector<KeptWalk> kept;
};

struct Context {
    const MoleculeWalkOptions* options;
    const Enzyme* enzyme;
    bool read_motif;                     // ligation motif test on the read
    const ChromTable* chroms;            // BAM input
    const std::vector<std::int32_t>* tid_map1;
    const std::vector<std::int32_t>* tid_map2;
};

struct Scratch {
    std::vector<CigarElement> cigar;
    std::vector<CigarElement> cigar_scratch;
    std::vector<SaHit> sa_scratch;
    std::string seq;
    std::unique_ptr<ReferenceFasta> reference;
    std::unique_ptr<SiteTest> site;
};

// The walk of one alignment record: primary and SA pieces in the read frame,
// merged where contiguous, with the edge symbols. `seq` receives the read in
// sequencing orientation when the motif test needs it.
void record_walk(const Context& ctx, Scratch& scratch, const BamRecord& record,
                 const std::vector<std::int32_t>& tid_map, const NameList& names, Walk& walk) {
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
    filter_pieces(walk.segments, o.min_mapq, o.min_len);
    sort_by_query_start(walk.segments);
    merge_contiguous(walk.segments, o.min_event);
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
        walk.edges.push_back(edge_symbol(a, b, o.max_gap, [&] {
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

void fragment_walk(const Context& ctx, Scratch& scratch, const Fragment* begin, const Fragment* end,
                   const NameList& names, Walk& walk) {
    walk.segments.clear();
    walk.edges.clear();
    const MoleculeWalkOptions& o = *ctx.options;
    std::vector<const Fragment*> rows;
    for (const Fragment* g = begin; g != end; ++g) {
        rows.push_back(g);
    }
    std::stable_sort(rows.begin(), rows.end(),
                     [](const Fragment* a, const Fragment* b) { return a->read_start < b->read_start; });
    std::vector<std::pair<std::int32_t, std::int32_t>> ends;  // distance of entry and exit to a site
    for (const Fragment* g : rows) {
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

void emit(const MoleculeWalkOptions& options, BatchOutput& out, std::int64_t index, const std::string& name,
          const Walk& walk, const NameList& names) {
    ++out.molecules;
    if (walk.segments.empty()) {
        return;
    }
    const std::int32_t loci = count_loci(walk.segments);
    ++out.loci[static_cast<std::size_t>(std::min(loci, 10))];
    out.walks += name;
    out.walks.push_back('\t');
    out.walks += std::to_string(loci);
    out.walks.push_back('\t');
    append_walk_text(out.walks, walk, names);
    out.walks.push_back('\n');
    bool has_genomic = false;
    for (std::size_t i = 0; i < walk.edges.size(); ++i) {
        const char edge = walk.edges[i];
        ++out.edges[static_cast<unsigned char>(edge)];
        if (edge != kEdgeGenomic) {
            continue;
        }
        JunctionObservation observation;
        if (!genomic_edge_observation(walk.segments, i, options.min_event, observation)) {
            ++out.trivial;
            continue;
        }
        out.observations.push_back(observation);
        out.info.push_back(ObsInfo{index, static_cast<std::int32_t>(i), loci});
        has_genomic = true;
    }
    if (has_genomic) {
        out.kept.push_back(KeptWalk{index, walk.segments});
    }
}

// The walk of every molecule of the batch, in file order; on_molecule(index, name, walk, names)
// is called for every molecule, also one without a walk.
template <class OnMolecule>
void process_batch(const Context& ctx, const RawBatch& batch, OnMolecule&& on_molecule) {
    const MoleculeWalkOptions& o = *ctx.options;
    Scratch scratch;
    if (!o.reference.empty()) {
        scratch.reference = std::make_unique<ReferenceFasta>(o.reference);
    }
    scratch.site = std::make_unique<SiteTest>(scratch.reference.get(), *ctx.enzyme, o.site_tolerance);
    const NameList& names = *batch.chrom_names;
    Walk walk;
    if (o.input == WalkInput::HicMates) {
        Walk read1;
        Walk read2;
        for (std::size_t m = 0; m < batch.molecules; ++m) {
            const BamRecord& r1 = batch.records[2 * m];
            const BamRecord& r2 = batch.records[2 * m + 1];
            read1.segments.clear();
            read1.edges.clear();
            read2.segments.clear();
            read2.edges.clear();
            if ((r1.flag() & kUnmapped) == 0) {
                record_walk(ctx, scratch, r1, *ctx.tid_map1, names, read1);
            }
            if ((r2.flag() & kUnmapped) == 0) {
                record_walk(ctx, scratch, r2, *ctx.tid_map2, names, read2);
            }
            walk = join_mates(read1, read2, o.min_event);
            on_molecule(batch.first_index + static_cast<std::int64_t>(m), r1.qname(), walk, names);
        }
    } else if (o.input == WalkInput::LongReads) {
        for (std::size_t m = 0; m < batch.molecules; ++m) {
            record_walk(ctx, scratch, batch.records[m], *ctx.tid_map1, names, walk);
            on_molecule(batch.first_index + static_cast<std::int64_t>(m), batch.records[m].qname(), walk, names);
        }
    } else {
        std::size_t begin = 0;
        for (std::size_t m = 0; m < batch.molecules; ++m) {
            const std::size_t end = batch.fragment_end[m];
            fragment_walk(ctx, scratch, batch.fragments.data() + begin, batch.fragments.data() + end, names, walk);
            on_molecule(batch.first_index + static_cast<std::int64_t>(m), batch.names[m], walk, names);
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

}  // namespace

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
    const Enzyme& enzyme = enzyme_by_name(o.enzyme);
    if (o.files.empty() || (o.input == WalkInput::HicMates && o.files.size() != 2) ||
        (o.input == WalkInput::LongReads && o.files.size() != 1)) {
        fail("wrong number of input files");
    }
    std::unique_ptr<Source> source;
    std::unique_ptr<std::vector<std::int32_t>> map1;
    std::unique_ptr<std::vector<std::int32_t>> map2;
    const ChromTable* chroms = nullptr;
    if (o.input == WalkInput::HicMates) {
        auto hic = std::make_unique<HicSource>(o.files[0], o.files[1], o.max_molecules);
        map1 = std::make_unique<std::vector<std::int32_t>>(hic->tid_map(1));
        map2 = std::make_unique<std::vector<std::int32_t>>(hic->tid_map(2));
        chroms = &hic->chroms();
        source = std::move(hic);
    } else if (o.input == WalkInput::LongReads) {
        auto reads = std::make_unique<LongReadSource>(o.files[0], o.max_molecules);
        map1 = std::make_unique<std::vector<std::int32_t>>(reads->tid_map());
        chroms = &reads->chroms();
        source = std::move(reads);
    } else {
        source = std::make_unique<TableSource>(o.files, o.max_molecules);
    }
    Context ctx{&o, &enzyme, o.input == WalkInput::HicMates || o.read_motif, chroms, map1.get(), map2.get()};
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
    std::vector<RawBatch> current = read_round();
    while (!current.empty()) {
        // The next round is read while this one is processed.
        auto next = std::async(std::launch::async, read_round);
        std::vector<std::unique_ptr<WalkBatchState>> states(current.size());
        try {
            parallel_for(current.size(), o.threads, [&](std::size_t i) {
                states[i] = consumer.begin_batch();
                WalkBatchState& state = *states[i];
                process_batch(ctx, current[i], [&](std::int64_t index, const std::string& name, const Walk& walk,
                                                   const NameList& names) {
                    consumer.molecule(state, index, name, walk, names);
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
    return run;
}

namespace {

// The consumer of hicMoleculeWalks: the walks file, the counters and the
// junction observations.
class TableConsumer final : public WalkConsumer {
  public:
    struct State final : WalkBatchState {
        BatchOutput out;
    };

    explicit TableConsumer(const MoleculeWalkOptions& o)
        : options_(o), walks_(o.out_prefix + ".walks.tsv.gz", false) {
        // The walks file is a sequence of gzip members: the header and one member per
        // batch, compressed by the worker that made the batch.
        walks_.write(text::gzip_member("molecule\tn_loci\twalk\n"));
    }

    std::unique_ptr<WalkBatchState> begin_batch() override { return std::make_unique<State>(); }

    void molecule(WalkBatchState& state, std::int64_t index, const std::string& name, const Walk& walk,
                  const std::vector<std::string>& names) override {
        emit(options_, static_cast<State&>(state).out, index, name, walk, names);
    }

    void end_batch(WalkBatchState& state) override {
        BatchOutput& out = static_cast<State&>(state).out;
        if (!out.walks.empty()) {
            out.walks = text::gzip_member(out.walks);
        }
    }

    void merge_batch(WalkBatchState& state) override {
        BatchOutput& out = static_cast<State&>(state).out;
        walks_.write(out.walks);
        molecule_total += out.molecules;
        for (std::size_t e = 0; e < edge_totals.size(); ++e) {
            edge_totals[e] += out.edges[e];
        }
        trivial += out.trivial;
        for (std::size_t l = 0; l < out.loci.size(); ++l) {
            if (out.loci[l] != 0) {
                loci_histogram[static_cast<std::int32_t>(l)] += out.loci[l];
            }
        }
        observations.insert(observations.end(), out.observations.begin(), out.observations.end());
        info.insert(info.end(), out.info.begin(), out.info.end());
        for (KeptWalk& k : out.kept) {
            kept.push_back(std::move(k));
        }
        out = BatchOutput();
    }

    void close() { walks_.close(); }

    std::array<std::int64_t, 256> edge_totals{};
    std::int64_t trivial = 0;
    std::int64_t molecule_total = 0;
    std::map<std::int32_t, std::int64_t> loci_histogram;
    std::vector<JunctionObservation> observations;
    std::vector<ObsInfo> info;
    std::vector<KeptWalk> kept;

  private:
    const MoleculeWalkOptions& options_;
    text::TextWriter walks_;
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
    std::vector<JunctionObservation>& observations = consumer.observations;
    std::vector<ObsInfo>& info = consumer.info;
    std::vector<KeptWalk>& kept = consumer.kept;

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
        if (support < o.min_support) {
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
    jt += "\nchrom1\tpos1\tside1\tchrom2\tpos2\tside2\ttype\tsupport_dedup\tsupport_reads\tgap\tpartners1\tpartners2\tid\tmultiway\n";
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
              std::to_string(row.multiway) + "\n";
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
    return result;
}

}  // namespace hicx::sv
