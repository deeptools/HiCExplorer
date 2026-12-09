#include "hicx/multiway.hpp"

#include <coolercpp/coolercpp.hpp>

#include <algorithm>
#include <cstring>
#include <iterator>
#include <map>
#include <stdexcept>

namespace hicx::multiway {
namespace {

constexpr std::size_t kChunk = 1U << 16;  // elements per HDF5 chunk
constexpr std::size_t kIndexBlock = 1U << 24;  // elements per read of the index builds

h5::Handle open_dataset(hid_t file, const std::string& path) {
    const hid_t id = H5Dopen2(file, path.c_str(), H5P_DEFAULT);
    if (id < 0) {
        throw h5::Error("cannot open dataset " + path);
    }
    return h5::Handle(id, h5::Handle::Kind::Dataset);
}

hsize_t dataset_size(hid_t dataset) {
    const h5::Handle space(H5Dget_space(dataset), h5::Handle::Kind::DataSpace);
    hsize_t dims[2] = {0, 0};
    H5Sget_simple_extent_dims(space.get(), dims, nullptr);
    return dims[0];
}

void read_range(hid_t dataset, hid_t memory_type, hsize_t start, hsize_t count, void* out) {
    if (count == 0) {
        return;
    }
    const h5::Handle space(H5Dget_space(dataset), h5::Handle::Kind::DataSpace);
    if (H5Sselect_hyperslab(space.get(), H5S_SELECT_SET, &start, nullptr, &count, nullptr) < 0) {
        throw h5::Error("cannot select a range of a dataset");
    }
    const h5::Handle memory_space(H5Screate_simple(1, &count, nullptr), h5::Handle::Kind::DataSpace);
    if (H5Dread(dataset, memory_type, memory_space.get(), space.get(), H5P_DEFAULT, out) < 0) {
        throw h5::Error("cannot read a range of a dataset");
    }
}

template <class T>
std::vector<T> read_vector(hid_t dataset, hid_t memory_type, hsize_t start, hsize_t count) {
    std::vector<T> out(count);
    read_range(dataset, memory_type, start, count, out.data());
    return out;
}

// A dataset of the writer that grows by blocks.
struct Growing {
    h5::Handle dataset;
    hid_t memory_type = H5T_NATIVE_INT32;
    std::size_t length = 0;
    void append(const void* data, std::size_t count) {
        if (count == 0) {
            return;
        }
        h5::FileWriter::resize(dataset.get(), length + count);
        h5::FileWriter::write_block(dataset.get(), memory_type, length, count, data);
        length += count;
    }
};

Growing make_growing(h5::FileWriter& file, const std::string& path, hid_t file_type, hid_t memory_type) {
    Growing g;
    g.dataset = file.create_dataset(path, file_type, 0, h5::FileWriter::kUnlimited, h5::Filter::Hic2cool, kChunk);
    g.memory_type = memory_type;
    return g;
}

void link(hid_t file, const std::string& from, const std::string& to) {
    if (H5Lcreate_hard(file, from.c_str(), H5L_SAME_LOC, to.c_str(), H5P_DEFAULT, H5P_DEFAULT) < 0) {
        throw h5::Error("cannot link " + to + " to " + from);
    }
}

}  // namespace

// ---------------------------------------------------------------------------
// StoreWriter

std::string staging_group(std::int64_t resolution) { return "/__multiway__/" + std::to_string(resolution); }

void publish_groups(const std::string& path, const std::vector<StoreGroup>& groups) {
    h5::FileWriter file(path, h5::WriteMode::Append);
    for (const StoreGroup& group : groups) {
        const std::string parent = group.group.substr(0, group.group.find_last_of('/'));
        if (!parent.empty() && H5Lexists(file.id(), parent.c_str(), H5P_DEFAULT) <= 0) {
            file.create_group(parent);
        }
        if (H5Lmove(file.id(), staging_group(group.resolution).c_str(), H5L_SAME_LOC, group.group.c_str(), H5P_DEFAULT,
                    H5P_DEFAULT) < 0) {
            throw h5::Error("cannot move the molecules of resolution " + std::to_string(group.resolution) + " to " +
                            group.group);
        }
    }
    if (H5Ldelete(file.id(), "/__multiway__", H5P_DEFAULT) < 0) {
        throw h5::Error("cannot remove the staging group of the molecules");
    }
}

struct StoreWriter::Impl {
    explicit Impl(const std::string& path) : file(path) {}
    h5::FileWriter file;
    Growing offset, n_fragments, mapq_min, read_name;
    Growing chrom_id, start, end, strand, edge_type;
    std::vector<Growing> bin_id;
    h5::Handle string_type;
};

StoreWriter::StoreWriter(const std::string& path, std::vector<StoreGroup> groups, bool keep_names)
    : path_(path), groups_(std::move(groups)), keep_names_(keep_names) {
    if (groups_.empty()) {
        throw std::runtime_error("StoreWriter: no group");
    }
    h5::register_blosc_filter();
    impl_ = std::make_unique<Impl>(path);
    h5::FileWriter& file = impl_->file;
    // The cooler writer replaces the group it writes into, so the datasets are
    // written under a staging group and moved into place by publish_groups.
    for (StoreGroup& group : groups_) {
        group.group = staging_group(group.resolution);
    }
    const StoreGroup& first = groups_[0];
    for (std::size_t g = 0; g < groups_.size(); ++g) {
        file.create_group(groups_[g].group + "/fragments");
    }
    const std::string& root = first.group;
    impl_->offset = make_growing(file, root + "/offset", H5T_STD_I64LE, H5T_NATIVE_INT64);
    impl_->n_fragments = make_growing(file, root + "/n_fragments", H5T_STD_I32LE, H5T_NATIVE_INT32);
    impl_->mapq_min = make_growing(file, root + "/mapq_min", H5T_STD_U8LE, H5T_NATIVE_UINT8);
    if (keep_names_) {
        impl_->string_type = h5::Handle(H5Tcopy(H5T_C_S1), h5::Handle::Kind::DataType);
        H5Tset_size(impl_->string_type.get(), H5T_VARIABLE);
        H5Tset_cset(impl_->string_type.get(), H5T_CSET_UTF8);
        impl_->read_name = make_growing(file, root + "/read_name", impl_->string_type.get(), impl_->string_type.get());
    }
    impl_->chrom_id = make_growing(file, root + "/fragments/chrom_id", H5T_STD_I32LE, H5T_NATIVE_INT32);
    impl_->start = make_growing(file, root + "/fragments/start", H5T_STD_I32LE, H5T_NATIVE_INT32);
    impl_->end = make_growing(file, root + "/fragments/end", H5T_STD_I32LE, H5T_NATIVE_INT32);
    impl_->strand = make_growing(file, root + "/fragments/strand", H5T_STD_U8LE, H5T_NATIVE_UINT8);
    impl_->edge_type = make_growing(file, root + "/fragments/edge_type", H5T_STD_U8LE, H5T_NATIVE_UINT8);
    for (const StoreGroup& group : groups_) {
        impl_->bin_id.push_back(
            make_growing(file, group.group + "/fragments/bin_id", H5T_STD_I32LE, H5T_NATIVE_INT32));
    }
    // The other resolutions share the positions of the first.
    std::vector<std::string> shared{"offset", "n_fragments", "mapq_min", "fragments/chrom_id", "fragments/start",
                                    "fragments/end", "fragments/strand", "fragments/edge_type"};
    if (keep_names_) {
        shared.emplace_back("read_name");
    }
    for (std::size_t g = 1; g < groups_.size(); ++g) {
        for (const std::string& name : shared) {
            link(file.id(), root + "/" + name, groups_[g].group + "/" + name);
        }
    }
    const std::int64_t zero = 0;
    impl_->offset.append(&zero, 1);
    thread_ = std::thread([this] { run(); });
}

StoreWriter::~StoreWriter() {
    if (thread_.joinable()) {
        {
            std::lock_guard<std::mutex> lock(mutex_);
            done_ = true;
        }
        wake_.notify_all();
        thread_.join();
    }
}

void StoreWriter::append(MoleculeBlock&& block) {
    std::unique_lock<std::mutex> lock(mutex_);
    space_.wait(lock, [&] { return queue_.size() < 3 || failed_; });
    if (failed_) {
        throw std::runtime_error(error_);
    }
    queue_.push_back(std::move(block));
    lock.unlock();
    wake_.notify_one();
}

void StoreWriter::run() {
    while (true) {
        MoleculeBlock block;
        {
            std::unique_lock<std::mutex> lock(mutex_);
            wake_.wait(lock, [&] { return !queue_.empty() || done_; });
            if (queue_.empty()) {
                return;
            }
            block = std::move(queue_.front());
            queue_.pop_front();
        }
        space_.notify_all();
        try {
            write_block(block);
        } catch (const std::exception& error) {
            std::lock_guard<std::mutex> lock(mutex_);
            failed_ = true;
            error_ = error.what();
            queue_.clear();
            space_.notify_all();
            return;
        }
    }
}

void StoreWriter::write_block(const MoleculeBlock& block) {
    Impl& s = *impl_;
    const std::size_t n_mol = block.n_fragments.size();
    std::vector<std::int64_t> offsets(n_mol);
    std::int64_t total = fragments_;
    for (std::size_t m = 0; m < n_mol; ++m) {
        total += block.n_fragments[m];
        offsets[m] = total;
    }
    if (static_cast<std::size_t>(total - fragments_) != block.chrom_id.size()) {
        throw std::runtime_error("StoreWriter: n_fragments does not match the fragments of the block");
    }
    s.offset.append(offsets.data(), n_mol);
    s.n_fragments.append(block.n_fragments.data(), n_mol);
    s.mapq_min.append(block.mapq_min.data(), n_mol);
    if (keep_names_) {
        std::vector<const char*> names;
        names.reserve(n_mol);
        for (const std::string& name : block.read_names) {
            names.push_back(name.c_str());
        }
        s.read_name.append(names.data(), names.size());
    }
    s.chrom_id.append(block.chrom_id.data(), block.chrom_id.size());
    s.start.append(block.start.data(), block.start.size());
    s.end.append(block.end.data(), block.end.size());
    s.strand.append(block.strand.data(), block.strand.size());
    s.edge_type.append(block.edge_type.data(), block.edge_type.size());
    for (std::size_t g = 0; g < groups_.size(); ++g) {
        s.bin_id[g].append(block.bin_id[g].data(), block.bin_id[g].size());
    }
    molecules_ += static_cast<std::int64_t>(n_mol);
    fragments_ = total;
}

std::int64_t StoreWriter::finish() {
    if (thread_.joinable()) {
        {
            std::lock_guard<std::mutex> lock(mutex_);
            done_ = true;
        }
        wake_.notify_all();
        thread_.join();
    }
    if (failed_) {
        throw std::runtime_error(error_);
    }
    impl_.reset();
    return molecules_;
}

// ---------------------------------------------------------------------------
// Reverse index

void build_bin_index(const std::string& path, const std::string& group, std::int64_t n_bins) {
    h5::FileWriter file(path, h5::WriteMode::Append);
    const h5::Handle offset_ds = open_dataset(file.id(), group + "/offset");
    const h5::Handle bin_ds = open_dataset(file.id(), group + "/fragments/bin_id");
    const auto n_mol = static_cast<std::int64_t>(dataset_size(offset_ds.get())) - 1;
    const std::vector<std::int64_t> offsets =
        read_vector<std::int64_t>(offset_ds.get(), H5T_NATIVE_INT64, 0, static_cast<hsize_t>(n_mol + 1));

    // One pass over the fragments, in groups of molecules that span at most
    // kIndexBlock fragments, calls visit(molecule, sorted distinct bins).
    const auto each_molecule = [&](auto&& visit) {
        std::vector<std::int32_t> buffer;
        std::vector<std::int32_t> bins;
        std::int64_t m = 0;
        while (m < n_mol) {
            std::int64_t last = m + 1;
            while (last < n_mol && offsets[static_cast<std::size_t>(last + 1)] - offsets[static_cast<std::size_t>(m)] <=
                                       static_cast<std::int64_t>(kIndexBlock)) {
                ++last;
            }
            const std::int64_t from = offsets[static_cast<std::size_t>(m)];
            const std::int64_t to = offsets[static_cast<std::size_t>(last)];
            buffer.resize(static_cast<std::size_t>(to - from));
            read_range(bin_ds.get(), H5T_NATIVE_INT32, static_cast<hsize_t>(from), static_cast<hsize_t>(to - from),
                       buffer.data());
            for (std::int64_t k = m; k < last; ++k) {
                bins.assign(buffer.begin() + (offsets[static_cast<std::size_t>(k)] - from),
                            buffer.begin() + (offsets[static_cast<std::size_t>(k) + 1] - from));
                std::sort(bins.begin(), bins.end());
                bins.erase(std::unique(bins.begin(), bins.end()), bins.end());
                visit(k, bins);
            }
            m = last;
        }
    };

    std::vector<std::int64_t> index(static_cast<std::size_t>(n_bins) + 1, 0);
    each_molecule([&](std::int64_t, const std::vector<std::int32_t>& bins) {
        for (const std::int32_t bin : bins) {
            if (bin < 0 || bin >= n_bins) {
                throw std::runtime_error("bin_id outside the bin table");
            }
            ++index[static_cast<std::size_t>(bin) + 1];
        }
    });
    for (std::size_t b = 0; b < static_cast<std::size_t>(n_bins); ++b) {
        index[b + 1] += index[b];
    }
    if (n_mol >= (std::int64_t{1} << 31)) {
        throw std::runtime_error("bin_index/molecule_id is int32: more than 2^31 molecules");
    }
    std::vector<std::int32_t> ids(static_cast<std::size_t>(index.back()));
    std::vector<std::int64_t> cursor(index.begin(), index.end() - 1);
    each_molecule([&](std::int64_t molecule, const std::vector<std::int32_t>& bins) {
        for (const std::int32_t bin : bins) {
            ids[static_cast<std::size_t>(cursor[static_cast<std::size_t>(bin)]++)] = static_cast<std::int32_t>(molecule);
        }
    });

    file.create_group(group + "/bin_index");
    {
        h5::Handle ds = file.create_dataset(group + "/bin_index/offset", H5T_STD_I64LE, index.size(),
                                            h5::FileWriter::kUnlimited, h5::Filter::Hic2cool, kChunk);
        h5::FileWriter::write_block(ds.get(), H5T_NATIVE_INT64, 0, index.size(), index.data());
    }
    {
        h5::Handle ds = file.create_dataset(group + "/bin_index/molecule_id", H5T_STD_I32LE, ids.size(),
                                            h5::FileWriter::kUnlimited, h5::Filter::Hic2cool, kChunk);
        for (std::size_t from = 0; from < ids.size(); from += kIndexBlock) {
            const std::size_t count = std::min(kIndexBlock, ids.size() - from);
            h5::FileWriter::write_block(ds.get(), H5T_NATIVE_INT32, from, count, ids.data() + from);
        }
    }
}

void write_group_attributes(const std::string& path, const std::string& group, const GroupAttributes& a) {
    h5::FileWriter file(path, h5::WriteMode::Append);
    std::int64_t n_mol = 0;
    std::int64_t n_frag = 0;
    {
        const h5::Handle ds = open_dataset(file.id(), group + "/n_fragments");
        n_mol = static_cast<std::int64_t>(dataset_size(ds.get()));
        const h5::Handle bins = open_dataset(file.id(), group + "/fragments/bin_id");
        n_frag = static_cast<std::int64_t>(dataset_size(bins.get()));
    }
    file.set_attribute(group, "format", std::string(kFormatName));
    file.set_attribute(group, "format-version", kFormatVersion);
    file.set_attribute(group, "resolution", a.resolution);
    file.set_attribute(group, "n_molecules", n_mol);
    file.set_attribute(group, "n_fragments", n_frag);
    file.set_attribute(group, "n_bins", a.n_bins);
    file.set_attribute(group, "positions_resolution", a.positions_resolution);
    file.set_attribute(group, "decomposition", a.decomposition);
    file.set_attribute(group, "enzyme", a.enzyme);
    file.set_attribute(group, "filters", a.filters);
    file.set_attribute(group, "edge_codes",
                       std::string("~ ligation, = genomic, | mate gap, . read gap, ^ fold-back, 0 last fragment"));
}

// ---------------------------------------------------------------------------
// Triplets

struct TripletWriter::Impl {
    Impl(const std::string& path, const std::string& group_name) : file(path, h5::WriteMode::Append), group(group_name) {
        file.create_group(group + "/triplets");
        for (const char* name : {"bin1_id", "bin2_id", "bin3_id", "count"}) {
            columns.push_back(make_growing(file, group + "/triplets/" + name, H5T_STD_I32LE, H5T_NATIVE_INT32));
        }
    }
    h5::FileWriter file;
    std::string group;
    std::vector<Growing> columns;
};

TripletWriter::TripletWriter(const std::string& path, const std::string& group, std::int64_t n_bins)
    : impl_(std::make_unique<Impl>(path, group)), n_bins_(n_bins), bin1_counts_(static_cast<std::size_t>(n_bins) + 1, 0) {}

TripletWriter::~TripletWriter() = default;

void TripletWriter::add(std::int32_t bin1, std::int32_t bin2, std::int32_t bin3, std::int32_t count) {
    b1_.push_back(bin1);
    b2_.push_back(bin2);
    b3_.push_back(bin3);
    count_.push_back(count);
    ++bin1_counts_[static_cast<std::size_t>(bin1) + 1];
    ++written_;
    if (b1_.size() >= kIndexBlock / 4) {
        flush();
    }
}

void TripletWriter::flush() {
    Impl& s = *impl_;
    s.columns[0].append(b1_.data(), b1_.size());
    s.columns[1].append(b2_.data(), b2_.size());
    s.columns[2].append(b3_.data(), b3_.size());
    s.columns[3].append(count_.data(), count_.size());
    b1_.clear();
    b2_.clear();
    b3_.clear();
    count_.clear();
}

void TripletWriter::finish() {
    flush();
    for (std::size_t b = 0; b < static_cast<std::size_t>(n_bins_); ++b) {
        bin1_counts_[b + 1] += bin1_counts_[b];
    }
    h5::Handle ds = impl_->file.create_dataset(impl_->group + "/triplets/bin1_offset", H5T_STD_I64LE,
                                               bin1_counts_.size(), h5::FileWriter::kUnlimited, h5::Filter::Hic2cool,
                                               kChunk);
    h5::FileWriter::write_block(ds.get(), H5T_NATIVE_INT64, 0, bin1_counts_.size(), bin1_counts_.data());
    impl_.reset();
}

// ---------------------------------------------------------------------------
// MoleculeStore

struct MoleculeStore::Impl {
    h5::Handle file;
    std::string group;
    mutable std::map<std::string, h5::Handle> datasets;
    h5::Handle string_type;

    hid_t dataset(const std::string& name) const {
        auto found = datasets.find(name);
        if (found == datasets.end()) {
            found = datasets.emplace(name, open_dataset(file.get(), group + "/" + name)).first;
        }
        return found->second.get();
    }
    bool exists(const std::string& name) const { return H5Lexists(file.get(), (group + "/" + name).c_str(), H5P_DEFAULT) > 0; }
};

namespace {

std::string attribute_string(hid_t object, const char* name) {
    if (H5Aexists(object, name) <= 0) {
        return {};
    }
    const h5::Handle attribute(H5Aopen(object, name, H5P_DEFAULT), h5::Handle::Kind::Attribute);
    const h5::Handle type(H5Aget_type(attribute.get()), h5::Handle::Kind::DataType);
    if (H5Tis_variable_str(type.get()) > 0) {
        char* text = nullptr;
        if (H5Aread(attribute.get(), type.get(), &text) < 0) {
            return {};
        }
        std::string out = text != nullptr ? text : "";
        if (text != nullptr) {
            H5free_memory(text);
        }
        return out;
    }
    std::vector<char> buffer(H5Tget_size(type.get()) + 1, 0);
    H5Aread(attribute.get(), type.get(), buffer.data());
    return std::string(buffer.data());
}

std::int64_t attribute_integer(hid_t object, const char* name) {
    if (H5Aexists(object, name) <= 0) {
        return 0;
    }
    const h5::Handle attribute(H5Aopen(object, name, H5P_DEFAULT), h5::Handle::Kind::Attribute);
    std::int64_t value = 0;
    H5Aread(attribute.get(), H5T_NATIVE_INT64, &value);
    return value;
}

}  // namespace

MoleculeStore::MoleculeStore(const std::string& uri) : impl_(std::make_unique<Impl>()) {
    h5::register_blosc_filter();
    auto [path, group] = coolercpp::parse_cooler_uri(uri);
    const hid_t file = H5Fopen(path.c_str(), H5F_ACC_RDONLY, H5P_DEFAULT);
    if (file < 0) {
        throw std::runtime_error("cannot open '" + path + "'");
    }
    impl_->file = h5::Handle(file, h5::Handle::Kind::File);
    std::string base = group == "/" ? "" : group;
    if (base.empty() && H5Lexists(file, "/molecules", H5P_DEFAULT) <= 0) {
        // An mcool given without a resolution: use it when it has exactly one.
        std::string only;
        int count = 0;
        if (H5Lexists(file, "/resolutions", H5P_DEFAULT) > 0) {
            const h5::Handle resolutions(H5Gopen2(file, "/resolutions", H5P_DEFAULT), h5::Handle::Kind::Group);
            H5G_info_t info;
            H5Gget_info(resolutions.get(), &info);
            for (hsize_t i = 0; i < info.nlinks; ++i) {
                char name[256];
                H5Lget_name_by_idx(resolutions.get(), ".", H5_INDEX_NAME, H5_ITER_INC, i, name, sizeof(name), H5P_DEFAULT);
                only = std::string("/resolutions/") + name;
                ++count;
            }
        }
        if (count != 1) {
            throw std::runtime_error("'" + path + "' has no /molecules group; name a resolution as file::/resolutions/RES");
        }
        base = only;
    }
    impl_->group = base + "/molecules";
    if (H5Lexists(file, impl_->group.c_str(), H5P_DEFAULT) <= 0) {
        throw std::runtime_error("'" + uri + "' has no multi-way extension (" + impl_->group + ")");
    }
    const h5::Handle group_handle(H5Gopen2(file, impl_->group.c_str(), H5P_DEFAULT), h5::Handle::Kind::Group);
    const std::string format = attribute_string(group_handle.get(), "format");
    if (format != kFormatName) {
        throw std::runtime_error("'" + uri + "': " + impl_->group + " is not a " + kFormatName + " group");
    }
    if (attribute_integer(group_handle.get(), "format-version") > kFormatVersion) {
        throw std::runtime_error("'" + uri + "': newer multi-way format version");
    }
    n_molecules_ = attribute_integer(group_handle.get(), "n_molecules");
    n_fragments_ = attribute_integer(group_handle.get(), "n_fragments");
    n_bins_ = attribute_integer(group_handle.get(), "n_bins");
    resolution_ = attribute_integer(group_handle.get(), "resolution");
    decomposition_ = attribute_string(group_handle.get(), "decomposition");
    has_names_ = impl_->exists("read_name");
    has_triplets_ = impl_->exists("triplets/bin1_offset");
    impl_->string_type = h5::Handle(H5Tcopy(H5T_C_S1), h5::Handle::Kind::DataType);
    H5Tset_size(impl_->string_type.get(), H5T_VARIABLE);
    H5Tset_cset(impl_->string_type.get(), H5T_CSET_UTF8);
}

MoleculeStore::~MoleculeStore() = default;

std::vector<std::int64_t> MoleculeStore::molecules_at_bin(std::int64_t bin) const {
    if (bin < 0 || bin >= n_bins_) {
        throw std::out_of_range("bin outside the bin table");
    }
    const std::vector<std::int64_t> range =
        read_vector<std::int64_t>(impl_->dataset("bin_index/offset"), H5T_NATIVE_INT64, static_cast<hsize_t>(bin), 2);
    const std::vector<std::int32_t> ids = read_vector<std::int32_t>(
        impl_->dataset("bin_index/molecule_id"), H5T_NATIVE_INT32, static_cast<hsize_t>(range[0]),
        static_cast<hsize_t>(range[1] - range[0]));
    return std::vector<std::int64_t>(ids.begin(), ids.end());
}

std::vector<std::int64_t> MoleculeStore::molecules_at_bins(std::int64_t bin_i, std::int64_t bin_j) const {
    const std::vector<std::int64_t> a = molecules_at_bin(bin_i);
    const std::vector<std::int64_t> b = molecules_at_bin(bin_j);
    std::vector<std::int64_t> out;
    std::set_intersection(a.begin(), a.end(), b.begin(), b.end(), std::back_inserter(out));
    return out;
}

std::vector<FragmentRecord> MoleculeStore::fragments(std::int64_t molecule) const {
    if (molecule < 0 || molecule >= n_molecules_) {
        throw std::out_of_range("molecule outside the file");
    }
    const std::vector<std::int64_t> range =
        read_vector<std::int64_t>(impl_->dataset("offset"), H5T_NATIVE_INT64, static_cast<hsize_t>(molecule), 2);
    const auto from = static_cast<hsize_t>(range[0]);
    const auto count = static_cast<hsize_t>(range[1] - range[0]);
    const auto bin = read_vector<std::int32_t>(impl_->dataset("fragments/bin_id"), H5T_NATIVE_INT32, from, count);
    const auto chrom = read_vector<std::int32_t>(impl_->dataset("fragments/chrom_id"), H5T_NATIVE_INT32, from, count);
    const auto start = read_vector<std::int32_t>(impl_->dataset("fragments/start"), H5T_NATIVE_INT32, from, count);
    const auto end = read_vector<std::int32_t>(impl_->dataset("fragments/end"), H5T_NATIVE_INT32, from, count);
    const auto strand = read_vector<std::uint8_t>(impl_->dataset("fragments/strand"), H5T_NATIVE_UINT8, from, count);
    const auto edge = read_vector<std::uint8_t>(impl_->dataset("fragments/edge_type"), H5T_NATIVE_UINT8, from, count);
    std::vector<FragmentRecord> out(count);
    for (std::size_t i = 0; i < out.size(); ++i) {
        out[i] = FragmentRecord{bin[i], chrom[i], start[i], end[i], static_cast<char>(strand[i]), static_cast<char>(edge[i])};
    }
    return out;
}

std::vector<std::int64_t> MoleculeStore::fragment_bins(std::int64_t molecule) const {
    if (molecule < 0 || molecule >= n_molecules_) {
        throw std::out_of_range("molecule outside the file");
    }
    const std::vector<std::int64_t> range =
        read_vector<std::int64_t>(impl_->dataset("offset"), H5T_NATIVE_INT64, static_cast<hsize_t>(molecule), 2);
    const auto bin = read_vector<std::int32_t>(impl_->dataset("fragments/bin_id"), H5T_NATIVE_INT32,
                                               static_cast<hsize_t>(range[0]), static_cast<hsize_t>(range[1] - range[0]));
    return std::vector<std::int64_t>(bin.begin(), bin.end());
}

std::int32_t MoleculeStore::mapq_min(std::int64_t molecule) const {
    if (molecule < 0 || molecule >= n_molecules_) {
        throw std::out_of_range("molecule outside the file");
    }
    return read_vector<std::uint8_t>(impl_->dataset("mapq_min"), H5T_NATIVE_UINT8, static_cast<hsize_t>(molecule), 1)[0];
}

std::string MoleculeStore::read_name(std::int64_t molecule) const {
    if (!has_names_) {
        throw std::runtime_error("the file was built without --keepReadNames");
    }
    if (molecule < 0 || molecule >= n_molecules_) {
        throw std::out_of_range("molecule outside the file");
    }
    char* text = nullptr;
    const hid_t dataset = impl_->dataset("read_name");
    const hsize_t start = static_cast<hsize_t>(molecule);
    const hsize_t count = 1;
    const h5::Handle space(H5Dget_space(dataset), h5::Handle::Kind::DataSpace);
    H5Sselect_hyperslab(space.get(), H5S_SELECT_SET, &start, nullptr, &count, nullptr);
    const h5::Handle memory_space(H5Screate_simple(1, &count, nullptr), h5::Handle::Kind::DataSpace);
    if (H5Dread(dataset, impl_->string_type.get(), memory_space.get(), space.get(), H5P_DEFAULT, &text) < 0) {
        throw h5::Error("cannot read a read name");
    }
    std::string out = text != nullptr ? text : "";
    if (text != nullptr) {
        H5free_memory(text);
    }
    return out;
}

std::vector<TripletRecord> MoleculeStore::triplets_at_bin(std::int64_t bin1) const {
    if (!has_triplets_) {
        throw std::runtime_error("the file has no triplets (--triplets)");
    }
    if (bin1 < 0 || bin1 >= n_bins_) {
        throw std::out_of_range("bin outside the bin table");
    }
    const std::vector<std::int64_t> range = read_vector<std::int64_t>(
        impl_->dataset("triplets/bin1_offset"), H5T_NATIVE_INT64, static_cast<hsize_t>(bin1), 2);
    const auto from = static_cast<hsize_t>(range[0]);
    const auto count = static_cast<hsize_t>(range[1] - range[0]);
    const auto b1 = read_vector<std::int32_t>(impl_->dataset("triplets/bin1_id"), H5T_NATIVE_INT32, from, count);
    const auto b2 = read_vector<std::int32_t>(impl_->dataset("triplets/bin2_id"), H5T_NATIVE_INT32, from, count);
    const auto b3 = read_vector<std::int32_t>(impl_->dataset("triplets/bin3_id"), H5T_NATIVE_INT32, from, count);
    const auto c = read_vector<std::int32_t>(impl_->dataset("triplets/count"), H5T_NATIVE_INT32, from, count);
    std::vector<TripletRecord> out(count);
    for (std::size_t i = 0; i < out.size(); ++i) {
        out[i] = TripletRecord{b1[i], b2[i], b3[i], c[i]};
    }
    return out;
}

}  // namespace hicx::multiway
