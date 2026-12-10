#include "hicx/porec_matrix.hpp"

#include <chrono>
#include <unistd.h>
#include <algorithm>
#include <array>
#include <cctype>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <limits>
#include <numeric>
#include <tuple>
#include <memory>
#include <queue>
#include <sstream>
#include <stdexcept>
#include <unordered_map>

#include "hicx/bam_file.hpp"
#include "hicx/cool_adapter.hpp"
#include "hicx/gz_text.hpp"
#include "hicx/correct_ops.hpp"
#include "hicx/math/ice.hpp"
#include "hicx/multiway.hpp"
#include "hicx/parallel.hpp"
#include "hicx/version.hpp"

namespace hicx::porec {

const char* decomposition_name(Decomposition decomposition) {
    switch (decomposition) {
        case Decomposition::All:
            return "all";
        case Decomposition::Adjacent:
            return "adjacent";
        case Decomposition::Weighted:
            return "weighted";
    }
    return "adjacent";
}

namespace {

[[noreturn]] void fail(const std::string& message) { throw std::runtime_error(message); }

// ---------------------------------------------------------------------------
// Records that are summed by key

struct PixelRec {
    std::uint64_t key = 0;  // bin1 << 32 | bin2, bin1 <= bin2
    double weighted = 0.0;
    std::uint32_t all = 0;
    std::uint32_t adjacent = 0;
    std::uint32_t molecules = 0;
    std::uint32_t pad = 0;

    static void combine(PixelRec& a, const PixelRec& b) {
        const std::uint64_t all = std::uint64_t{a.all} + b.all;
        const std::uint64_t adjacent = std::uint64_t{a.adjacent} + b.adjacent;
        const std::uint64_t molecules = std::uint64_t{a.molecules} + b.molecules;
        constexpr std::uint64_t limit = std::numeric_limits<std::uint32_t>::max();
        if (all > limit || adjacent > limit || molecules > limit) {
            fail("a pixel has more than 2^32 - 1 contacts");
        }
        a.all = static_cast<std::uint32_t>(all);
        a.adjacent = static_cast<std::uint32_t>(adjacent);
        a.molecules = static_cast<std::uint32_t>(molecules);
        a.weighted += b.weighted;
    }
};

struct TripletRec {
    std::uint64_t key = 0;  // bin1 << 42 | bin2 << 21 | bin3
    std::uint32_t count = 0;
    std::uint32_t pad = 0;

    static void combine(TripletRec& a, const TripletRec& b) {
        const std::uint64_t count = std::uint64_t{a.count} + b.count;
        if (count > std::numeric_limits<std::uint32_t>::max()) {
            fail("a triplet has more than 2^32 - 1 molecules");
        }
        a.count = static_cast<std::uint32_t>(count);
    }
};

constexpr std::int64_t kTripletBinBits = 21;

template <class Rec>
std::vector<Rec> merge_two(const std::vector<Rec>& a, const std::vector<Rec>& b) {
    std::vector<Rec> out;
    out.reserve(a.size() + b.size());
    std::size_t i = 0;
    std::size_t j = 0;
    while (i < a.size() && j < b.size()) {
        if (a[i].key < b[j].key) {
            out.push_back(a[i++]);
        } else if (b[j].key < a[i].key) {
            out.push_back(b[j++]);
        } else {
            Rec r = a[i++];
            Rec::combine(r, b[j++]);
            out.push_back(r);
        }
    }
    out.insert(out.end(), a.begin() + static_cast<std::ptrdiff_t>(i), a.end());
    out.insert(out.end(), b.begin() + static_cast<std::ptrdiff_t>(j), b.end());
    return out;
}

// Sorts and sums the records of a batch by key.
template <class Rec>
std::vector<Rec> sorted_run(std::vector<Rec>&& records) {
    std::stable_sort(records.begin(), records.end(), [](const Rec& a, const Rec& b) { return a.key < b.key; });
    std::vector<Rec> out;
    out.reserve(records.size());
    for (const Rec& r : records) {
        if (!out.empty() && out.back().key == r.key) {
            Rec::combine(out.back(), r);
        } else {
            out.push_back(r);
        }
    }
    return out;
}

// Sorted runs, merged into one stream of records summed by key. The runs are
// merged in memory like a binary counter; when the memory budget is exceeded
// they are written to a file, so that the finest resolution of a large dataset
// does not need the memory of its pixels. The stream does not depend on the
// order of threads: the runs arrive in the order of the batches.
template <class Rec>
class RunSorter {
  public:
    RunSorter(std::string prefix, std::size_t budget_bytes) : prefix_(std::move(prefix)), budget_(budget_bytes) {}
    ~RunSorter() {
        std::error_code ec;
        for (const FileRun& f : files_) {
            std::filesystem::remove(f.path, ec);
        }
    }
    RunSorter(const RunSorter&) = delete;
    RunSorter& operator=(const RunSorter&) = delete;

    void add(std::vector<Rec>&& run) {
        if (run.empty()) {
            return;
        }
        while (!runs_.empty() && runs_.back().size() <= 2 * run.size()) {
            run = merge_two(runs_.back(), run);
            runs_.pop_back();
        }
        runs_.push_back(std::move(run));
        if (memory_bytes() > budget_) {
            spill();
        }
    }

    [[nodiscard]] std::size_t spilled_runs() const { return files_.size(); }

    class Cursor {
      public:
        bool next(Rec& out) {
            if (heap_.empty()) {
                return false;
            }
            Top top = heap_.top();
            heap_.pop();
            out = sources_[top.source].head;
            advance(top.source);
            while (!heap_.empty() && heap_.top().key == out.key) {
                const Top same = heap_.top();
                heap_.pop();
                Rec::combine(out, sources_[same.source].head);
                advance(same.source);
            }
            return true;
        }

        ~Cursor() {
            for (Source& s : sources_) {
                if (s.file != nullptr) {
                    std::fclose(s.file);
                }
            }
        }

      private:
        friend class RunSorter;
        struct Source {
            const std::vector<Rec>* memory = nullptr;
            std::FILE* file = nullptr;
            std::size_t remaining = 0;  // records not yet read from the file
            std::vector<Rec> buffer;
            std::size_t position = 0;
            Rec head;
            bool open = false;
        };
        struct Top {
            std::uint64_t key;
            std::size_t source;
            bool operator>(const Top& o) const { return key != o.key ? key > o.key : source > o.source; }
        };
        bool fetch(std::size_t index) {
            Source& s = sources_[index];
            if (s.memory != nullptr) {
                if (s.position >= s.memory->size()) {
                    return false;
                }
                s.head = (*s.memory)[s.position++];
                return true;
            }
            if (s.position >= s.buffer.size()) {
                if (s.remaining == 0) {
                    return false;
                }
                const std::size_t n = std::min<std::size_t>(s.remaining, std::size_t{1} << 16);
                s.buffer.resize(n);
                if (std::fread(s.buffer.data(), sizeof(Rec), n, s.file) != n) {
                    fail("cannot read a sorting run");
                }
                s.remaining -= n;
                s.position = 0;
            }
            s.head = s.buffer[s.position++];
            return true;
        }
        void advance(std::size_t index) {
            if (fetch(index)) {
                heap_.push(Top{sources_[index].head.key, index});
            }
        }
        void start() {
            for (std::size_t i = 0; i < sources_.size(); ++i) {
                advance(i);
            }
        }
        std::vector<Source> sources_;
        std::priority_queue<Top, std::vector<Top>, std::greater<Top>> heap_;
    };

    // The stream of all records; call after the last add. The sorter keeps its runs.
    std::unique_ptr<Cursor> open() const {
        auto cursor = std::unique_ptr<Cursor>(new Cursor());
        for (const FileRun& f : files_) {
            typename Cursor::Source s;
            s.file = std::fopen(f.path.c_str(), "rb");
            if (s.file == nullptr) {
                fail("cannot open the sorting run '" + f.path + "'");
            }
            s.remaining = f.records;
            cursor->sources_.push_back(std::move(s));
        }
        for (const std::vector<Rec>& run : runs_) {
            typename Cursor::Source s;
            s.memory = &run;
            cursor->sources_.push_back(std::move(s));
        }
        cursor->start();
        return cursor;
    }

  private:
    struct FileRun {
        std::string path;
        std::size_t records = 0;
    };
    static constexpr std::size_t kMaxFiles = 16;

    [[nodiscard]] std::size_t memory_bytes() const {
        std::size_t total = 0;
        for (const auto& r : runs_) {
            total += r.size() * sizeof(Rec);
        }
        return total;
    }

    std::string new_path() { return prefix_ + "." + std::to_string(counter_++) + ".run"; }

    void write_file(const std::string& path, const std::vector<Rec>& records) {
        std::FILE* f = std::fopen(path.c_str(), "wb");
        if (f == nullptr) {
            fail("cannot write the sorting run '" + path + "'");
        }
        if (!records.empty() && std::fwrite(records.data(), sizeof(Rec), records.size(), f) != records.size()) {
            std::fclose(f);
            fail("cannot write the sorting run '" + path + "' (disk full?)");
        }
        if (std::fclose(f) != 0) {
            fail("cannot write the sorting run '" + path + "'");
        }
    }

    void spill() {
        std::vector<Rec> merged;
        for (auto& run : runs_) {
            merged = merged.empty() ? std::move(run) : merge_two(merged, run);
        }
        runs_.clear();
        FileRun file{new_path(), merged.size()};
        write_file(file.path, merged);
        files_.push_back(std::move(file));
        if (files_.size() > kMaxFiles) {
            consolidate();
        }
    }

    // All run files into one, streaming.
    void consolidate() {
        std::vector<FileRun> old = std::move(files_);
        files_.clear();
        std::vector<std::vector<Rec>> none;
        std::swap(none, runs_);  // the in-memory runs are empty after a spill
        auto cursor = std::unique_ptr<Cursor>(new Cursor());
        for (const FileRun& f : old) {
            typename Cursor::Source s;
            s.file = std::fopen(f.path.c_str(), "rb");
            if (s.file == nullptr) {
                fail("cannot open the sorting run '" + f.path + "'");
            }
            s.remaining = f.records;
            cursor->sources_.push_back(std::move(s));
        }
        cursor->start();
        FileRun merged{new_path(), 0};
        std::FILE* out = std::fopen(merged.path.c_str(), "wb");
        if (out == nullptr) {
            fail("cannot write the sorting run '" + merged.path + "'");
        }
        std::vector<Rec> buffer;
        Rec r;
        const auto flush = [&] {
            if (!buffer.empty() && std::fwrite(buffer.data(), sizeof(Rec), buffer.size(), out) != buffer.size()) {
                std::fclose(out);
                fail("cannot write the sorting run '" + merged.path + "' (disk full?)");
            }
            merged.records += buffer.size();
            buffer.clear();
        };
        while (cursor->next(r)) {
            buffer.push_back(r);
            if (buffer.size() >= (std::size_t{1} << 16)) {
                flush();
            }
        }
        flush();
        std::fclose(out);
        cursor.reset();
        std::error_code ec;
        for (const FileRun& f : old) {
            std::filesystem::remove(f.path, ec);
        }
        files_.push_back(std::move(merged));
    }

    std::string prefix_;
    std::size_t budget_;
    std::size_t counter_ = 0;
    std::vector<std::vector<Rec>> runs_;
    std::vector<FileRun> files_;
};

// ---------------------------------------------------------------------------
// Chromosomes

struct Chromosome {
    std::string name;
    std::int64_t length = 0;
};

// chr1 < chr2 < ... < chr22 < chrX < chrY < chrM, then the rest by name.
std::pair<int, std::pair<std::int64_t, std::string>> natural_key(const std::string& name) {
    std::string stem = name;
    if (stem.size() > 3 && (stem.rfind("chr", 0) == 0 || stem.rfind("Chr", 0) == 0)) {
        stem = stem.substr(3);
    }
    if (!stem.empty() && std::all_of(stem.begin(), stem.end(), [](unsigned char c) { return std::isdigit(c) != 0; })) {
        return {0, {std::stoll(stem), name}};
    }
    if (stem == "X") {
        return {1, {0, name}};
    }
    if (stem == "Y") {
        return {1, {1, name}};
    }
    if (stem == "M" || stem == "MT") {
        return {1, {2, name}};
    }
    return {2, {0, name}};
}

std::vector<Chromosome> read_chromosome_sizes(const std::string& path) {
    std::ifstream in(path);
    if (!in) {
        fail("cannot read '" + path + "'");
    }
    std::vector<Chromosome> out;
    std::string line;
    while (std::getline(in, line)) {
        if (line.empty() || line[0] == '#') {
            continue;
        }
        std::istringstream fields(line);
        Chromosome c;
        if (!(fields >> c.name >> c.length) || c.length <= 0) {
            fail("'" + path + "': a line is not 'name length': " + line);
        }
        out.push_back(c);
    }
    return out;
}

std::vector<Chromosome> choose_chromosomes(const MatrixOptions& o) {
    std::vector<Chromosome> all;
    if (!o.chromosome_sizes.empty()) {
        all = read_chromosome_sizes(o.chromosome_sizes);
    } else if (o.walk.input != sv::WalkInput::PoreCTable) {
        BamReader reader(o.walk.files.front());
        for (std::size_t i = 0; i < reader.references().size(); ++i) {
            all.push_back(Chromosome{reader.references()[i], reader.lengths()[i]});
        }
    } else {
        for (const auto& [name, length] : sv::scan_table_chromosomes(o.walk.files, 500000)) {
            if (length <= 0) {
                fail("the table has no chrom_length column: give --chromosomeSizes");
            }
            all.push_back(Chromosome{name, length});
        }
        std::stable_sort(all.begin(), all.end(), [](const Chromosome& a, const Chromosome& b) {
            return natural_key(a.name) < natural_key(b.name);
        });
    }
    if (o.chromosomes.empty()) {
        return all;
    }
    std::vector<Chromosome> chosen;
    for (const std::string& name : o.chromosomes) {
        const auto found = std::find_if(all.begin(), all.end(), [&](const Chromosome& c) { return c.name == name; });
        if (found == all.end()) {
            fail("chromosome '" + name + "' is not in the input");
        }
        chosen.push_back(*found);
    }
    return chosen;
}

struct Resolution {
    std::int64_t size = 0;
    std::vector<std::int64_t> chrom_first_bin;  // by chromosome index
    std::int64_t n_bins = 0;
    bool triplets = false;
};

// ---------------------------------------------------------------------------
// QC

struct Qc {
    std::int64_t molecules_read = 0;
    std::int64_t molecules_without_walk = 0;
    std::int64_t fragments_in_walks = 0;
    std::int64_t fragments_unknown_chromosome = 0;
    std::int64_t molecules_one_fragment = 0;
    std::int64_t molecules_used = 0;
    std::int64_t fragments_used = 0;
    std::int64_t molecules_without_triplets = 0;
    std::array<std::int64_t, 6> histogram{};  // 1, 2, 3, 4, 5-9, 10+
    std::int64_t all_cis = 0, all_trans = 0, adjacent_cis = 0, adjacent_trans = 0;
    double weighted_cis = 0.0, weighted_trans = 0.0;
    std::array<std::int64_t, 256> edges{};

    void add(const Qc& o) {
        molecules_read += o.molecules_read;
        molecules_without_walk += o.molecules_without_walk;
        fragments_in_walks += o.fragments_in_walks;
        fragments_unknown_chromosome += o.fragments_unknown_chromosome;
        molecules_one_fragment += o.molecules_one_fragment;
        molecules_used += o.molecules_used;
        fragments_used += o.fragments_used;
        molecules_without_triplets += o.molecules_without_triplets;
        for (std::size_t i = 0; i < histogram.size(); ++i) {
            histogram[i] += o.histogram[i];
        }
        all_cis += o.all_cis;
        all_trans += o.all_trans;
        adjacent_cis += o.adjacent_cis;
        adjacent_trans += o.adjacent_trans;
        weighted_cis += o.weighted_cis;
        weighted_trans += o.weighted_trans;
        for (std::size_t i = 0; i < edges.size(); ++i) {
            edges[i] += o.edges[i];
        }
    }
};

struct PairRec {
    std::int32_t chrom1 = 0, chrom2 = 0;
    std::int32_t pos1 = 0, pos2 = 0;  // 1-based
    std::uint32_t name = 0;
    std::uint16_t walk_distance = 0;
    std::uint8_t strand1 = '+', strand2 = '+';
};

bool pair_less(const PairRec& a, const PairRec& b) {
    return std::tie(a.chrom1, a.chrom2, a.pos1, a.pos2, a.name, a.walk_distance) <
           std::tie(b.chrom1, b.chrom2, b.pos1, b.pos2, b.name, b.walk_distance);
}

// ---------------------------------------------------------------------------
// The consumer of the walk stream

struct Fragment {
    std::int32_t chrom = 0;
    std::int64_t start = 0, end = 0, mid = 0;
    std::uint8_t strand = '+';
    std::int32_t mapq = 0;
    std::uint8_t edge = 0;
};

class MatrixConsumer final : public sv::WalkConsumer {
  public:
    struct State final : sv::WalkBatchState {
        Qc qc;
        multiway::MoleculeBlock block;
        std::vector<std::vector<PixelRec>> pixels;
        std::vector<std::vector<TripletRec>> triplets;  // by resolution
        std::vector<PairRec> pairs;
        std::vector<std::string> pair_names;
        // scratch
        const void* names_id = nullptr;
        std::size_t names_size = 0;
        std::vector<std::int32_t> remap;
        std::vector<Fragment> fragments;
        std::vector<std::pair<std::uint64_t, std::uint32_t>> keys;
        std::vector<std::uint64_t> triple_keys;
        std::vector<std::int64_t> bins;
    };

    MatrixConsumer(const MatrixOptions& options, const std::vector<Chromosome>& chromosomes,
                   const std::vector<Resolution>& resolutions, multiway::StoreWriter& writer,
                   std::vector<std::unique_ptr<RunSorter<PixelRec>>>& pixel_sorters,
                   std::vector<std::unique_ptr<RunSorter<TripletRec>>>& triplet_sorters)
        : options_(options),
          chromosomes_(chromosomes),
          resolutions_(resolutions),
          writer_(writer),
          pixel_sorters_(pixel_sorters),
          triplet_sorters_(triplet_sorters) {
        for (std::size_t i = 0; i < chromosomes_.size(); ++i) {
            index_.emplace(chromosomes_[i].name, static_cast<std::int32_t>(i));
        }
    }

    std::unique_ptr<sv::WalkBatchState> begin_batch() override {
        auto state = std::make_unique<State>();
        state->pixels.resize(resolutions_.size());
        state->triplets.resize(resolutions_.size());
        state->block.bin_id.resize(resolutions_.size());
        return state;
    }

    void molecule(sv::WalkBatchState& base, std::int64_t, const std::string& name, const sv::Walk& walk,
                  const std::vector<std::string>& names) override {
        State& s = static_cast<State&>(base);
        ++s.qc.molecules_read;
        const std::vector<sv::Segment>& segments = walk.segments;
        if (segments.empty()) {
            ++s.qc.molecules_without_walk;
            return;
        }
        s.qc.fragments_in_walks += static_cast<std::int64_t>(segments.size());
        if (s.names_id != names.data() || s.names_size != names.size()) {
            s.names_id = names.data();
            s.names_size = names.size();
            s.remap.assign(names.size(), -1);
            for (std::size_t i = 0; i < names.size(); ++i) {
                const auto found = index_.find(names[i]);
                if (found != index_.end()) {
                    s.remap[i] = found->second;
                }
            }
        }
        std::vector<Fragment>& frags = s.fragments;
        frags.clear();
        for (std::size_t i = 0; i < segments.size(); ++i) {
            const sv::Segment& g = segments[i];
            const std::int32_t chrom = s.remap[static_cast<std::size_t>(g.chrom)];
            if (chrom < 0) {
                ++s.qc.fragments_unknown_chromosome;
                if (!frags.empty()) {
                    frags.back().edge = sv::kEdgeReadGap;
                }
                continue;
            }
            const std::int64_t length = chromosomes_[static_cast<std::size_t>(chrom)].length;
            Fragment f;
            f.chrom = chrom;
            f.start = g.rs;
            f.end = g.re;
            f.mid = std::clamp<std::int64_t>((g.rs + g.re) / 2, 0, length - 1);
            f.strand = g.same_strand ? '+' : '-';
            f.mapq = g.mapq;
            f.edge = i + 1 < segments.size() ? static_cast<std::uint8_t>(walk.edges[i]) : 0;
            if (g.rs < 0 || g.re > std::numeric_limits<std::int32_t>::max()) {
                fail("a fragment is outside the range of int32 coordinates");
            }
            frags.push_back(f);
        }
        if (frags.empty()) {
            ++s.qc.molecules_without_walk;
            return;
        }
        frags.back().edge = 0;
        const std::size_t n = frags.size();
        ++s.qc.histogram[n >= 10 ? 5 : n >= 5 ? 4 : n - 1];
        if (n < 2) {
            ++s.qc.molecules_one_fragment;
            return;
        }
        ++s.qc.molecules_used;
        s.qc.fragments_used += static_cast<std::int64_t>(n);

        // The molecule block of the extension.
        multiway::MoleculeBlock& block = s.block;
        block.n_fragments.push_back(static_cast<std::int32_t>(n));
        std::int32_t mapq_min = 255;
        for (const Fragment& f : frags) {
            mapq_min = std::min(mapq_min, f.mapq);
            block.chrom_id.push_back(f.chrom);
            block.start.push_back(static_cast<std::int32_t>(f.start));
            block.end.push_back(static_cast<std::int32_t>(f.end));
            block.strand.push_back(f.strand);
            block.edge_type.push_back(f.edge);
        }
        block.mapq_min.push_back(static_cast<std::uint8_t>(std::clamp(mapq_min, 0, 255)));
        if (options_.keep_read_names) {
            block.read_names.push_back(name);
        }

        // QC of the decompositions.
        const double weight = 1.0 / static_cast<double>(n - 1);
        for (std::size_t i = 0; i < n; ++i) {
            for (std::size_t j = i + 1; j < n; ++j) {
                const bool cis = frags[i].chrom == frags[j].chrom;
                (cis ? s.qc.all_cis : s.qc.all_trans) += 1;
                (cis ? s.qc.weighted_cis : s.qc.weighted_trans) += weight;
                if (j == i + 1) {
                    (cis ? s.qc.adjacent_cis : s.qc.adjacent_trans) += 1;
                }
            }
            if (i + 1 < n) {
                ++s.qc.edges[frags[i].edge];
            }
        }

        // Pixels and triplets of every resolution.
        for (std::size_t r = 0; r < resolutions_.size(); ++r) {
            const Resolution& res = resolutions_[r];
            s.bins.resize(n);
            for (std::size_t i = 0; i < n; ++i) {
                s.bins[i] = res.chrom_first_bin[static_cast<std::size_t>(frags[i].chrom)] + frags[i].mid / res.size;
                block.bin_id[r].push_back(static_cast<std::int32_t>(s.bins[i]));
            }
            s.keys.clear();
            for (std::size_t i = 0; i < n; ++i) {
                for (std::size_t j = i + 1; j < n; ++j) {
                    const auto lo = static_cast<std::uint64_t>(std::min(s.bins[i], s.bins[j]));
                    const auto hi = static_cast<std::uint64_t>(std::max(s.bins[i], s.bins[j]));
                    s.keys.emplace_back((lo << 32) | hi, j == i + 1 ? 1U : 0U);
                }
            }
            std::sort(s.keys.begin(), s.keys.end());
            for (std::size_t k = 0; k < s.keys.size();) {
                std::size_t e = k;
                std::uint32_t adjacent = 0;
                while (e < s.keys.size() && s.keys[e].first == s.keys[k].first) {
                    adjacent += s.keys[e].second;
                    ++e;
                }
                PixelRec rec;
                rec.key = s.keys[k].first;
                rec.all = static_cast<std::uint32_t>(e - k);
                rec.adjacent = adjacent;
                rec.weighted = weight * static_cast<double>(e - k);
                rec.molecules = 1;
                s.pixels[r].push_back(rec);
                k = e;
            }
            if (res.triplets) {
                if (static_cast<std::int64_t>(n) > options_.triplets_max_fragments) {
                    if (r == first_triplet_resolution_) {
                        ++s.qc.molecules_without_triplets;
                    }
                } else {
                    s.triple_keys.clear();
                    for (std::size_t i = 0; i < n; ++i) {
                        for (std::size_t j = i + 1; j < n; ++j) {
                            for (std::size_t k = j + 1; k < n; ++k) {
                                std::array<std::uint64_t, 3> b{static_cast<std::uint64_t>(s.bins[i]),
                                                               static_cast<std::uint64_t>(s.bins[j]),
                                                               static_cast<std::uint64_t>(s.bins[k])};
                                std::sort(b.begin(), b.end());
                                s.triple_keys.push_back((b[0] << (2 * kTripletBinBits)) | (b[1] << kTripletBinBits) | b[2]);
                            }
                        }
                    }
                    std::sort(s.triple_keys.begin(), s.triple_keys.end());
                    s.triple_keys.erase(std::unique(s.triple_keys.begin(), s.triple_keys.end()), s.triple_keys.end());
                    for (const std::uint64_t key : s.triple_keys) {
                        s.triplets[r].push_back(TripletRec{key, 1, 0});
                    }
                }
            }
        }

        // The pairs file: every pair with its distance in the walk.
        if (!options_.out_pairs.empty()) {
            const auto name_index = static_cast<std::uint32_t>(s.pair_names.size());
            s.pair_names.push_back(name);
            for (std::size_t i = 0; i < n; ++i) {
                for (std::size_t j = i + 1; j < n; ++j) {
                    PairRec p;
                    const Fragment* a = &frags[i];
                    const Fragment* b = &frags[j];
                    if (std::tie(b->chrom, b->mid) < std::tie(a->chrom, a->mid)) {
                        std::swap(a, b);
                    }
                    p.chrom1 = a->chrom;
                    p.chrom2 = b->chrom;
                    p.pos1 = static_cast<std::int32_t>(a->mid + 1);
                    p.pos2 = static_cast<std::int32_t>(b->mid + 1);
                    p.strand1 = a->strand;
                    p.strand2 = b->strand;
                    p.name = name_index;
                    p.walk_distance = static_cast<std::uint16_t>(std::min<std::size_t>(j - i, 65535));
                    s.pairs.push_back(p);
                }
            }
        }
    }

    void end_batch(sv::WalkBatchState& base) override {
        State& s = static_cast<State&>(base);
        for (auto& records : s.pixels) {
            records = sorted_run(std::move(records));
        }
        for (auto& records : s.triplets) {
            records = sorted_run(std::move(records));
        }
        std::sort(s.pairs.begin(), s.pairs.end(), pair_less);
    }

    void merge_batch(sv::WalkBatchState& base) override {
        State& s = static_cast<State&>(base);
        qc_.add(s.qc);
        if (!s.block.n_fragments.empty()) {
            writer_.append(std::move(s.block));
        }
        const std::size_t r_count = resolutions_.size();
        parallel_for(2 * r_count, options_.walk.threads, [&](std::size_t k) {
            if (k < r_count) {
                pixel_sorters_[k]->add(std::move(s.pixels[k]));
            } else if (triplet_sorters_[k - r_count] != nullptr) {
                triplet_sorters_[k - r_count]->add(std::move(s.triplets[k - r_count]));
            }
        });
        if (!options_.out_pairs.empty() && !s.pairs.empty()) {
            const auto shift = static_cast<std::uint32_t>(pair_names_.size());
            for (PairRec& p : s.pairs) {
                p.name += shift;
            }
            for (std::string& name : s.pair_names) {
                pair_names_.push_back(std::move(name));
            }
            pairs_.insert(pairs_.end(), s.pairs.begin(), s.pairs.end());
        }
    }

    void set_first_triplet_resolution(std::size_t r) { first_triplet_resolution_ = r; }

    Qc qc_;
    std::vector<PairRec> pairs_;
    std::vector<std::string> pair_names_;

  private:
    const MatrixOptions& options_;
    const std::vector<Chromosome>& chromosomes_;
    const std::vector<Resolution>& resolutions_;
    multiway::StoreWriter& writer_;
    std::vector<std::unique_ptr<RunSorter<PixelRec>>>& pixel_sorters_;
    std::vector<std::unique_ptr<RunSorter<TripletRec>>>& triplet_sorters_;
    std::unordered_map<std::string, std::int32_t> index_;
    std::size_t first_triplet_resolution_ = 0;
};

// ---------------------------------------------------------------------------
// Output

std::string percent(std::int64_t part, std::int64_t whole) {
    char buffer[32];
    std::snprintf(buffer, sizeof(buffer), "%.2f%%", whole > 0 ? 100.0 * static_cast<double>(part) / static_cast<double>(whole) : 0.0);
    return buffer;
}

std::string qc_table(const Qc& q, const MatrixOptions& o, const std::vector<Chromosome>& chroms) {
    std::ostringstream t;
    const auto line = [&](const std::string& item, std::int64_t value, std::int64_t whole = 0) {
        t << item << "\t" << value << "\t" << (whole > 0 ? percent(value, whole) : std::string()) << "\n";
    };
    t << "item\tcount\tfraction\n";
    line("molecules read", q.molecules_read);
    line("molecules without a walk (fragments removed by the filters)", q.molecules_without_walk, q.molecules_read);
    line("molecules with one fragment", q.molecules_one_fragment, q.molecules_read);
    line("molecules with two or more fragments (used)", q.molecules_used, q.molecules_read);
    line("fragments in the walks", q.fragments_in_walks);
    line("fragments on a chromosome outside the matrix", q.fragments_unknown_chromosome, q.fragments_in_walks);
    line("fragments of the used molecules", q.fragments_used);
    static const char* const kBins[] = {"1", "2", "3", "4", "5-9", "10+"};
    const std::int64_t with_fragments = std::accumulate(q.histogram.begin(), q.histogram.end(), std::int64_t{0});
    for (std::size_t i = 0; i < q.histogram.size(); ++i) {
        line(std::string("molecules with ") + kBins[i] + (i == 0 ? " fragment" : " fragments"), q.histogram[i], with_fragments);
    }
    const std::int64_t all = q.all_cis + q.all_trans;
    const std::int64_t adjacent = q.adjacent_cis + q.adjacent_trans;
    line("contacts, all pairs", all);
    line("  cis", q.all_cis, all);
    line("  trans", q.all_trans, all);
    line("contacts, adjacent pairs", adjacent);
    line("  cis", q.adjacent_cis, adjacent);
    line("  trans", q.adjacent_trans, adjacent);
    char buffer[64];
    std::snprintf(buffer, sizeof(buffer), "%.2f", q.weighted_cis + q.weighted_trans);
    t << "contacts, weighted pairs\t" << buffer << "\t\n";
    std::snprintf(buffer, sizeof(buffer), "%.2f", q.weighted_cis);
    t << "  cis\t" << buffer << "\t" << percent(static_cast<std::int64_t>(q.weighted_cis), static_cast<std::int64_t>(q.weighted_cis + q.weighted_trans)) << "\n";
    std::snprintf(buffer, sizeof(buffer), "%.2f", q.weighted_trans);
    t << "  trans\t" << buffer << "\t" << percent(static_cast<std::int64_t>(q.weighted_trans), static_cast<std::int64_t>(q.weighted_cis + q.weighted_trans)) << "\n";
    for (const char* edge : {"~", "=", "|", ".", "^"}) {
        line(std::string("adjacent pairs joined by edge ") + edge, q.edges[static_cast<unsigned char>(*edge)], adjacent);
    }
    if (o.triplets_min_count > 0) {
        line("molecules with more fragments than --tripletsMaxFragments (no triplets)", q.molecules_without_triplets,
             q.molecules_used);
    }
    t << "chromosomes\t" << chroms.size() << "\t\n";
    t << "decomposition of count\t" << decomposition_name(o.decomposition) << "\t\n";
    return t.str();
}

void write_pairs(const MatrixOptions& o, const std::vector<Chromosome>& chroms, std::vector<PairRec>& pairs,
                 const std::vector<std::string>& names) {
    std::sort(pairs.begin(), pairs.end(), pair_less);
    const bool compressed = o.out_pairs.size() > 3 && o.out_pairs.substr(o.out_pairs.size() - 3) == ".gz";
    text::TextWriter out(o.out_pairs, compressed);
    std::string header = "## pairs format v1.0\n#sorted: chr1-chr2-pos1-pos2\n#shape: upper triangle\n";
    if (!o.genome_assembly.empty()) {
        header += "#genome_assembly: " + o.genome_assembly + "\n";
    }
    for (const Chromosome& c : chroms) {
        header += "#chromsize: " + c.name + " " + std::to_string(c.length) + "\n";
    }
    header += "#columns: readID chrom1 pos1 chrom2 pos2 strand1 strand2 pair_type walk_distance\n";
    out.write(header);
    std::string line;
    for (const PairRec& p : pairs) {
        line = names[p.name];
        line += '\t';
        line += chroms[static_cast<std::size_t>(p.chrom1)].name;
        line += '\t';
        line += std::to_string(p.pos1);
        line += '\t';
        line += chroms[static_cast<std::size_t>(p.chrom2)].name;
        line += '\t';
        line += std::to_string(p.pos2);
        line += '\t';
        line += static_cast<char>(p.strand1);
        line += '\t';
        line += static_cast<char>(p.strand2);
        line += "\tUU\t";
        line += std::to_string(p.walk_distance);
        line += '\n';
        out.write(line);
    }
    out.close();
}

// Iterative correction of the count column of one finished resolution; the
// weights (reciprocals of the factors, 0 for a bin without a factor, as
// hicCorrectMatrix stores them in a cool) go to the bin column "weight".
void write_ice_weights(const std::string& file, const std::string& group, const std::string& uri,
                       const MatrixOptions& o) {
    CoolLoadOptions load;
    load.apply_correction = false;
    CoolLoadResult loaded = read_cool(uri, load);
    // As hicCorrectMatrix: the bins without a contact are removed, then the bins whose
    // coverage has a modified z-score outside --filterThreshold; ICE runs on the
    // remaining bins and the removed ones get weight 0.
    MatrixData& data = loaded.data;
    const std::int64_t n_bins = data.matrix.rows();
    std::vector<std::int64_t> original(static_cast<std::size_t>(n_bins));
    for (std::int64_t i = 0; i < n_bins; ++i) {
        original[static_cast<std::size_t>(i)] = i;
    }
    const auto remove_bins = [&](const std::vector<std::int64_t>& bins) {
        if (bins.empty()) {
            return;
        }
        std::vector<char> masked(static_cast<std::size_t>(data.matrix.rows()), 0);
        for (const std::int64_t bin : bins) {
            masked[static_cast<std::size_t>(bin)] = 1;
        }
        const correct::MaskState state = correct::mask_bins_in_place(data, masked);
        std::vector<std::int64_t> kept;
        for (const std::int64_t k : state.kept) {
            kept.push_back(original[static_cast<std::size_t>(k)]);
        }
        original = std::move(kept);
    };
    const int threads = static_cast<int>(o.walk.threads);
    remove_bins(correct::zero_coverage_bins(data.matrix, threads));
    const std::vector<std::pair<std::string, BinRange>> whole{{"all", BinRange{0, data.matrix.rows()}}};
    remove_bins(correct::filter_by_zscore(data.matrix, whole, o.filter_lower, o.filter_upper, false, threads, nullptr));
    kernels::DiagonalBlock block(data.matrix);
    ice::Options options;
    options.max_iterations = o.ice_iterations;
    options.threads = threads;
    const ice::Result result = ice::correct(block, options);
    if (result.failed) {
        fail("iterative correction failed: " + result.message);
    }
    std::vector<double> weights(static_cast<std::size_t>(n_bins), 0.0);
    for (std::size_t i = 0; i < original.size(); ++i) {
        const double w = 1.0 / result.correction_factors[i];
        weights[static_cast<std::size_t>(original[i])] = std::isfinite(w) ? w : 0.0;
    }
    h5::FileWriter out(file, h5::WriteMode::Append);
    h5::Handle ds = out.create_dataset(group + "/bins/weight", H5T_IEEE_F64LE, weights.size(), weights.size(),
                                       h5::Filter::Hic2cool);
    h5::FileWriter::write_block(ds.get(), H5T_NATIVE_DOUBLE, 0, weights.size(), weights.data());
}

bool ends_with(const std::string& text, const std::string& suffix) {
    return text.size() >= suffix.size() && text.compare(text.size() - suffix.size(), suffix.size(), suffix) == 0;
}

}  // namespace

MatrixResult build_porec_matrix(const MatrixOptions& options) {
    MatrixOptions o = options;
    if (o.resolutions.empty()) {
        fail("give at least one resolution");
    }
    std::sort(o.resolutions.begin(), o.resolutions.end());
    o.resolutions.erase(std::unique(o.resolutions.begin(), o.resolutions.end()), o.resolutions.end());
    if (o.resolutions.front() < 1) {
        fail("resolutions must be positive");
    }
    const bool mcool = ends_with(o.out_file, ".mcool");
    if (!mcool && !ends_with(o.out_file, ".cool")) {
        fail("the output file name must end in .cool or .mcool");
    }
    if (!mcool && o.resolutions.size() > 1) {
        fail("several resolutions need an .mcool output file");
    }
    if (o.walk.threads < 1) {
        o.walk.threads = 1;
    }

    const std::vector<Chromosome> chromosomes = choose_chromosomes(o);
    if (chromosomes.empty()) {
        fail("no chromosome");
    }
    std::vector<Resolution> resolutions;
    for (const std::int64_t size : o.resolutions) {
        Resolution r;
        r.size = size;
        for (const Chromosome& c : chromosomes) {
            r.chrom_first_bin.push_back(r.n_bins);
            r.n_bins += (c.length + size - 1) / size;
        }
        if (r.n_bins >= std::int64_t{1} << 31) {
            fail("more than 2^31 bins at resolution " + std::to_string(size));
        }
        r.triplets = o.triplets_min_count > 0 && size >= o.triplets_min_resolution;
        if (r.triplets && r.n_bins >= std::int64_t{1} << kTripletBinBits) {
            fail("triplets need fewer than 2097152 bins; raise --tripletsMinResolution");
        }
        resolutions.push_back(std::move(r));
    }

    std::error_code ec;
    std::filesystem::remove(o.out_file, ec);
    std::string tmp_dir = o.tmp_dir;
    if (tmp_dir.empty()) {
        tmp_dir = std::filesystem::absolute(o.out_file).parent_path().string();
    }
    // unique per invocation: two runs writing outputs of the same name (sampleA/matrix.cool,
    // sampleB/matrix.cool) with one --tmpDir must not share run files
    const std::string sort_prefix =
        tmp_dir + "/." + std::filesystem::path(o.out_file).filename().string() + "." +
        std::to_string(static_cast<long long>(::getpid())) + "." +
        std::to_string(std::chrono::steady_clock::now().time_since_epoch().count()) + ".sort";

    std::vector<multiway::StoreGroup> groups;
    for (const Resolution& r : resolutions) {
        groups.push_back(multiway::StoreGroup{
            r.size, mcool ? "/resolutions/" + std::to_string(r.size) + "/molecules" : std::string("/molecules")});
    }
    multiway::StoreWriter writer(o.out_file, groups, o.keep_read_names);

    const auto budget = static_cast<std::size_t>(std::max(0.0, o.memory_gb) * 1e9);
    std::vector<std::unique_ptr<RunSorter<PixelRec>>> pixel_sorters;
    std::vector<std::unique_ptr<RunSorter<TripletRec>>> triplet_sorters;
    std::size_t first_triplet = 0;
    bool any_triplets = false;
    for (std::size_t r = 0; r < resolutions.size(); ++r) {
        pixel_sorters.push_back(std::make_unique<RunSorter<PixelRec>>(
            sort_prefix + ".p" + std::to_string(resolutions[r].size), budget / (2 * resolutions.size())));
        if (resolutions[r].triplets) {
            triplet_sorters.push_back(std::make_unique<RunSorter<TripletRec>>(
                sort_prefix + ".t" + std::to_string(resolutions[r].size), budget / (2 * resolutions.size())));
            if (!any_triplets) {
                first_triplet = r;
            }
            any_triplets = true;
        } else {
            triplet_sorters.push_back(nullptr);
        }
    }

    MatrixConsumer consumer(o, chromosomes, resolutions, writer, pixel_sorters, triplet_sorters);
    consumer.set_first_triplet_resolution(first_triplet);
    (void)sv::run_walk_pipeline(o.walk, consumer);
    writer.finish();

    MatrixResult result;
    result.molecules = writer.molecules();
    const Qc& qc = consumer.qc_;

    // The cool of every resolution: the standard groups plus the pixel columns.
    const std::int64_t total_all = qc.all_cis + qc.all_trans;
    const bool wide = total_all >= std::numeric_limits<std::int32_t>::max();
    const std::string integer_type = wide ? "int64" : "int32";
    const std::vector<PixelColumnSpec> columns{
        {"count", o.decomposition == Decomposition::Weighted ? "float32" : integer_type},
        {"count_all", integer_type},
        {"count_adjacent", integer_type},
        {"count_weighted", "float32"},
        {"n_molecules", "int32"}};
    const std::string filters = "minMapq=" + std::to_string(o.walk.min_mapq) + ";minLength=" +
                                std::to_string(o.walk.min_len) + ";minEvent=" + std::to_string(o.walk.min_event) +
                                ";maxGap=" + std::to_string(o.walk.max_gap) + ";siteTolerance=" +
                                std::to_string(o.walk.site_tolerance) + ";fragment_position=midpoint";
    for (std::size_t r = 0; r < resolutions.size(); ++r) {
        const Resolution& res = resolutions[r];
        std::vector<CutInterval> bins;
        bins.reserve(static_cast<std::size_t>(res.n_bins));
        for (const Chromosome& c : chromosomes) {
            for (std::int64_t start = 0; start < c.length; start += res.size) {
                CutInterval bin;
                bin.chrom = c.name;
                bin.start = start;
                bin.end = std::min(start + res.size, c.length);
                bin.extra = 1.0;
                bins.push_back(std::move(bin));
            }
        }
        auto cursor = pixel_sorters[r]->open();
        std::int64_t pixels = 0;
        const auto fill = [&](PixelColumnChunk& chunk) {
            constexpr std::size_t kChunkPixels = std::size_t{1} << 21;
            PixelRec rec;
            while (chunk.bin1.size() < kChunkPixels && cursor->next(rec)) {
                chunk.bin1.push_back(static_cast<std::int32_t>(rec.key >> 32));
                chunk.bin2.push_back(static_cast<std::int32_t>(rec.key & 0xffffffffULL));
                double count = rec.adjacent;
                if (o.decomposition == Decomposition::All) {
                    count = rec.all;
                } else if (o.decomposition == Decomposition::Weighted) {
                    count = rec.weighted;
                }
                chunk.values[0].push_back(count);
                chunk.values[1].push_back(rec.all);
                chunk.values[2].push_back(rec.adjacent);
                chunk.values[3].push_back(rec.weighted);
                chunk.values[4].push_back(rec.molecules);
                ++pixels;
            }
            return !chunk.bin1.empty();
        };
        CoolSaveOptions save;
        save.symmetric = true;
        save.apply_correction = false;
        save.has_hic_metadata = true;
        save.hic_metadata["matrix-generated-by"] = "hicBuildMatrixPoreC";
        save.hic_metadata["matrix-generated-by-url"] = "https://github.com/deeptools/HiCExplorer";
        if (!o.genome_assembly.empty()) {
            save.hic_metadata["genome-assembly"] = o.genome_assembly;
        }
        save.generated_by = std::string("hicBuildMatrixPoreC-") + kVersion;
        save.append = r > 0;
        const std::string uri = mcool ? o.out_file + "::/resolutions/" + std::to_string(res.size) : o.out_file;
        write_cool_pixels(uri, bins, columns, fill, save, "a");
        cursor.reset();
        pixel_sorters[r].reset();
        result.pixels[res.size] = pixels;
    }

    // The extension: reverse index, triplets, attributes. The staged groups
    // are moved to their place first (the cooler writer replaces the group it
    // writes into).
    multiway::publish_groups(o.out_file, groups);
    for (std::size_t r = 0; r < resolutions.size(); ++r) {
        const Resolution& res = resolutions[r];
        const std::string& group = groups[r].group;
        multiway::build_bin_index(o.out_file, group, res.n_bins);
        if (res.triplets) {
            multiway::TripletWriter writer_t(o.out_file, group, res.n_bins);
            auto cursor = triplet_sorters[r]->open();
            TripletRec rec;
            const std::uint64_t mask = (std::uint64_t{1} << kTripletBinBits) - 1;
            while (cursor->next(rec)) {
                if (rec.count >= o.triplets_min_count) {
                    writer_t.add(static_cast<std::int32_t>(rec.key >> (2 * kTripletBinBits)),
                                 static_cast<std::int32_t>((rec.key >> kTripletBinBits) & mask),
                                 static_cast<std::int32_t>(rec.key & mask), static_cast<std::int32_t>(rec.count));
                }
            }
            writer_t.finish();
            cursor.reset();
            triplet_sorters[r].reset();
        }
        multiway::GroupAttributes attributes;
        attributes.resolution = res.size;
        attributes.n_bins = res.n_bins;
        attributes.positions_resolution = resolutions.front().size;
        attributes.decomposition = decomposition_name(o.decomposition);
        attributes.enzyme = o.walk.enzyme;
        attributes.filters = filters;
        multiway::write_group_attributes(o.out_file, group, attributes);
    }

    if (o.correction == Correction::Ice) {
        for (const Resolution& res : resolutions) {
            const std::string cooler_group = mcool ? "/resolutions/" + std::to_string(res.size) : std::string();
            write_ice_weights(o.out_file, cooler_group, mcool ? o.out_file + "::" + cooler_group : o.out_file, o);
        }
    }
    if (!o.out_pairs.empty()) {
        write_pairs(o, chromosomes, consumer.pairs_, consumer.pair_names_);
    }
    result.qc_text = qc_table(qc, o, chromosomes);
    result.counters["molecules_read"] = qc.molecules_read;
    result.counters["molecules_used"] = qc.molecules_used;
    result.counters["fragments_used"] = qc.fragments_used;
    result.counters["contacts_all"] = qc.all_cis + qc.all_trans;
    result.counters["contacts_adjacent"] = qc.adjacent_cis + qc.adjacent_trans;
    if (!o.qc_folder.empty()) {
        std::filesystem::create_directories(o.qc_folder);
        std::ofstream log(o.qc_folder + "/QC.log");
        log << result.qc_text;
        if (!log) {
            fail("cannot write '" + o.qc_folder + "/QC.log'");
        }
    }
    return result;
}

}  // namespace hicx::porec
