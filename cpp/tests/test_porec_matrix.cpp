// hicBuildMatrixPoreC (hicx/porec_matrix.hpp) and the multi-way extension
// (hicx/multiway.hpp) on the synthetic table of fixtures/porec_matrix. The
// expected values were computed independently by fixtures/porec_matrix/oracle.py
// from the table (python3 oracle.py 20000 / 50000).

#include <doctest/doctest.h>

#include <algorithm>
#include <cmath>
#include <fstream>
#include <map>
#include <sstream>
#include <string>
#include <vector>

#include "hicx/cool_adapter.hpp"
#include "hicx/hdf5_util.hpp"
#include "hicx/multiway.hpp"
#include "hicx/porec_matrix.hpp"

using namespace hicx;

#ifndef HICX_POREC_FIXTURE_DIR
#error "HICX_POREC_FIXTURE_DIR is not defined"
#endif

namespace {

porec::MatrixOptions make_options(const std::string& out, std::vector<std::int64_t> resolutions, unsigned threads) {
    porec::MatrixOptions o;
    o.walk.input = sv::WalkInput::PoreCTable;
    o.walk.files = {std::string(HICX_POREC_FIXTURE_DIR) + "/synthetic_porec.csv"};
    o.walk.threads = threads;
    o.chromosome_sizes = std::string(HICX_POREC_FIXTURE_DIR) + "/synthetic_porec.sizes";
    o.out_file = std::string(HICX_TEST_OUTPUT_DIR) + "/" + out;
    o.resolutions = std::move(resolutions);
    o.keep_read_names = true;
    o.triplets_min_count = 1;
    o.triplets_min_resolution = 20000;
    return o;
}

struct Pixel {
    std::int64_t bin1, bin2, all, adjacent;
    double weighted;
    std::int64_t molecules;
};

const std::vector<Pixel> kPixels20k = {
    {0, 0, 2, 2, 1.5, 2},  {0, 1, 2, 2, 0.75, 2}, {0, 2, 6, 4, 4.25, 5}, {0, 3, 1, 0, 0.25, 1}, {0, 5, 1, 0, 0.5, 1},
    {0, 6, 1, 0, 0.25, 1}, {1, 2, 1, 1, 0.25, 1}, {1, 3, 1, 0, 0.25, 1}, {1, 5, 1, 1, 0.5, 1},  {1, 6, 2, 1, 1.25, 2},
    {1, 7, 1, 1, 1.0, 1},  {2, 3, 1, 0, 0.25, 1}, {2, 6, 1, 1, 0.25, 1}, {3, 6, 1, 1, 0.25, 1}, {4, 6, 1, 1, 1.0, 1}};

const std::vector<Pixel> kPixels50k = {
    {0, 0, 11, 9, 6.75, 7}, {0, 1, 3, 0, 0.75, 1}, {0, 2, 7, 4, 3.75, 4}, {1, 2, 2, 2, 1.25, 2}};

// Bins of the used molecules in the order m01 m02 m03 m04 m06 m07 m08 m09 m10 m11.
const std::vector<std::vector<int>> kBins20k = {{0, 2}, {0, 1, 5}, {0, 1, 2, 6, 3}, {0, 0, 2}, {0, 0},
                                                {0, 2}, {1, 7},    {4, 6},          {0, 2},    {1, 6}};
const std::vector<std::vector<std::int64_t>> kBinIndex20k = {{0, 1, 2, 3, 4, 5, 8}, {1, 2, 6, 9}, {0, 2, 3, 5, 8}, {2},
                                                              {7},                    {1},          {2, 7, 9},       {6}};
const std::vector<std::string> kNames = {"m01", "m02", "m03", "m04", "m06", "m07", "m08", "m09", "m10", "m11"};

std::vector<double> column(const std::string& file, const std::string& path) {
    return h5::File(file).read_doubles(path);
}

void check_pixels(const std::string& file, const std::string& group, const std::vector<Pixel>& expected,
                  const std::string& count_is) {
    const auto bin1 = column(file, group + "/pixels/bin1_id");
    const auto bin2 = column(file, group + "/pixels/bin2_id");
    const auto count = column(file, group + "/pixels/count");
    const auto all = column(file, group + "/pixels/count_all");
    const auto adjacent = column(file, group + "/pixels/count_adjacent");
    const auto weighted = column(file, group + "/pixels/count_weighted");
    const auto molecules = column(file, group + "/pixels/n_molecules");
    REQUIRE(bin1.size() == expected.size());
    for (std::size_t i = 0; i < expected.size(); ++i) {
        const Pixel& e = expected[i];
        CAPTURE(i);
        CHECK(bin1[i] == e.bin1);
        CHECK(bin2[i] == e.bin2);
        CHECK(all[i] == e.all);
        CHECK(adjacent[i] == e.adjacent);
        CHECK(weighted[i] == doctest::Approx(e.weighted));
        CHECK(molecules[i] == e.molecules);
        const double want = count_is == "all" ? double(e.all) : count_is == "weighted" ? e.weighted : double(e.adjacent);
        CHECK(count[i] == doctest::Approx(want));
    }
}

}  // namespace

TEST_CASE("hicBuildMatrixPoreC: pixel columns of the synthetic table") {
    for (const char* decomposition : {"adjacent", "all", "weighted"}) {
        porec::MatrixOptions o = make_options(std::string("porec_") + decomposition + ".mcool", {20000, 50000}, 2);
        o.decomposition = std::string(decomposition) == "all"        ? porec::Decomposition::All
                          : std::string(decomposition) == "weighted" ? porec::Decomposition::Weighted
                                                                     : porec::Decomposition::Adjacent;
        const porec::MatrixResult result = porec::build_porec_matrix(o);
        CHECK(result.molecules == 10);
        CHECK(result.counters.at("molecules_read") == 11);
        CHECK(result.counters.at("contacts_all") == 23);
        CHECK(result.counters.at("contacts_adjacent") == 15);
        check_pixels(o.out_file, "/resolutions/20000", kPixels20k, decomposition);
        check_pixels(o.out_file, "/resolutions/50000", kPixels50k, decomposition);
    }
}

TEST_CASE("hicBuildMatrixPoreC: the matrix layer reads count") {
    const porec::MatrixOptions o = make_options("porec_layer.cool", {20000}, 1);
    (void)porec::build_porec_matrix(o);
    CoolFile cool(o.out_file);
    CHECK(cool.nbins() == 8);
    CHECK(cool.nnz() == 15);
    const CsrMatrix matrix = cool.read_matrix();
    // count = adjacent: the pixel (0, 2) holds 4, (0, 3) is a stored zero
    double at_0_2 = 0;
    for (std::int64_t k = matrix.indptr()[0]; k < matrix.indptr()[1]; ++k) {
        if (matrix.indices()[static_cast<std::size_t>(k)] == 2) {
            at_0_2 = matrix.data()[static_cast<std::size_t>(k)];
        }
    }
    CHECK(at_0_2 == 4.0);
    const CoolLoadResult loaded = read_cool(o.out_file);
    CHECK(loaded.data.cut_intervals.size() == 8);
}

TEST_CASE("multiway: molecules, CSR arrays and the reverse index") {
    const porec::MatrixOptions o = make_options("porec_store.mcool", {20000, 50000}, 4);
    (void)porec::build_porec_matrix(o);
    multiway::MoleculeStore store(o.out_file + "::/resolutions/20000");
    CHECK(store.molecule_count() == 10);
    CHECK(store.fragment_count() == 25);
    CHECK(store.bin_count() == 8);
    CHECK(store.resolution() == 20000);
    CHECK(store.decomposition() == "adjacent");
    CHECK(store.has_read_names());
    CHECK(store.has_triplets());

    for (std::size_t m = 0; m < kNames.size(); ++m) {
        CAPTURE(m);
        CHECK(store.read_name(static_cast<std::int64_t>(m)) == kNames[m]);
        const std::vector<std::int64_t> bins = store.fragment_bins(static_cast<std::int64_t>(m));
        REQUIRE(bins.size() == kBins20k[m].size());
        for (std::size_t i = 0; i < bins.size(); ++i) {
            CHECK(bins[i] == kBins20k[m][i]);
        }
    }
    // CSR offsets through the n_fragments dataset of the file
    const auto offsets = h5::File(o.out_file).read_int64("/resolutions/20000/molecules/offset");
    CHECK(offsets.size() == 11);
    CHECK(offsets.front() == 0);
    CHECK(offsets.back() == 25);
    const std::vector<std::int64_t> n_fragments = {2, 3, 5, 3, 2, 2, 2, 2, 2, 2};
    for (std::size_t m = 0; m < n_fragments.size(); ++m) {
        CHECK(offsets[m + 1] - offsets[m] == n_fragments[m]);
    }

    // fragments of m04: fold-back, then a ligation
    const std::vector<multiway::FragmentRecord> m04 = store.fragments(3);
    REQUIRE(m04.size() == 3);
    CHECK(m04[0].edge_type == '^');
    CHECK(m04[1].edge_type == '~');
    CHECK(m04[2].edge_type == 0);
    CHECK(m04[0].strand == '+');
    CHECK(m04[1].strand == '-');
    CHECK(m04[0].start == 5000);
    CHECK(m04[0].end == 6000);
    CHECK(m04[1].start == 5500);
    CHECK(m04[2].chrom_id == 0);
    // m09 (index 7): the read gap, the low quality fragment is gone, mapq_min 60
    const std::vector<multiway::FragmentRecord> m09 = store.fragments(7);
    REQUIRE(m09.size() == 2);
    CHECK(m09[0].edge_type == '.');
    CHECK(m09[1].chrom_id == 1);
    CHECK(store.mapq_min(7) == 60);
    // m11 (index 9): genomic
    CHECK(store.fragments(9)[0].edge_type == '=');

    // reverse index
    for (std::int64_t bin = 0; bin < 8; ++bin) {
        CAPTURE(bin);
        CHECK(store.molecules_at_bin(bin) == kBinIndex20k[static_cast<std::size_t>(bin)]);
    }
    CHECK(store.molecules_at_bins(0, 2) == std::vector<std::int64_t>{0, 2, 3, 5, 8});
    CHECK(store.molecules_at_bins(1, 6) == std::vector<std::int64_t>{2, 9});
    CHECK(store.molecules_at_bins(3, 4).empty());
    CHECK_THROWS(store.molecules_at_bin(8));

    // the coarser group shares the positions and has its own bins
    multiway::MoleculeStore coarse(o.out_file + "::/resolutions/50000");
    CHECK(coarse.molecule_count() == 10);
    CHECK(coarse.fragments(2)[3].start == 25000);
    CHECK(coarse.fragment_bins(2) == std::vector<std::int64_t>{0, 0, 0, 2, 1});
    CHECK(coarse.molecules_at_bin(0) == std::vector<std::int64_t>{0, 1, 2, 3, 4, 5, 6, 8, 9});
    CHECK(coarse.molecules_at_bin(3).empty());
    // an mcool with two resolutions needs the resolution
    CHECK_THROWS(multiway::MoleculeStore(o.out_file));

    // triplets: bin1 offset index, counts
    const std::vector<multiway::TripletRecord> t0 = store.triplets_at_bin(0);
    REQUIRE(t0.size() == 8);
    CHECK(t0[0].bin2 == 0);
    CHECK(t0[0].bin3 == 2);
    CHECK(t0[0].count == 1);
    CHECK(store.triplets_at_bin(1).size() == 3);
    CHECK(store.triplets_at_bin(4).empty());
    const std::vector<multiway::TripletRecord> c0 = coarse.triplets_at_bin(0);
    REQUIRE(c0.size() == 4);
    CHECK(c0[0].bin1 == 0);
    CHECK(c0[0].bin2 == 0);
    CHECK(c0[0].bin3 == 0);
    CHECK(c0[0].count == 2);
}

TEST_CASE("hicBuildMatrixPoreC: output does not depend on threads, batches or spilling") {
    porec::MatrixOptions base = make_options("porec_t1.mcool", {20000, 50000}, 1);
    (void)porec::build_porec_matrix(base);
    struct Variant {
        const char* name;
        unsigned threads;
        std::int64_t batch;
        double memory;
    };
    for (const Variant& v : {Variant{"porec_t8.mcool", 8, 10000, 8.0}, Variant{"porec_t8b1.mcool", 8, 1, 8.0},
                             Variant{"porec_spill.mcool", 3, 2, 0.0}}) {
        porec::MatrixOptions o = make_options(v.name, {20000, 50000}, v.threads);
        o.walk.batch_molecules = v.batch;
        o.memory_gb = v.memory;
        (void)porec::build_porec_matrix(o);
        for (const char* group : {"/resolutions/20000", "/resolutions/50000"}) {
            for (const char* name :
                 {"pixels/bin1_id", "pixels/bin2_id", "pixels/count", "pixels/count_all", "pixels/count_adjacent",
                  "pixels/n_molecules", "molecules/bin_index/offset", "molecules/bin_index/molecule_id",
                  "molecules/fragments/bin_id", "molecules/fragments/start", "molecules/fragments/edge_type",
                  "molecules/offset", "molecules/triplets/count", "molecules/triplets/bin2_id"}) {
                const std::string path = std::string(group) + "/" + name;
                CAPTURE(std::string(v.name) + " " + path);
                CHECK(column(base.out_file, path) == column(o.out_file, path));
            }
            const auto a = column(base.out_file, std::string(group) + "/pixels/count_weighted");
            const auto b = column(o.out_file, std::string(group) + "/pixels/count_weighted");
            REQUIRE(a.size() == b.size());
            for (std::size_t i = 0; i < a.size(); ++i) {
                CHECK(a[i] == doctest::Approx(b[i]));
            }
        }
    }
}

TEST_CASE("hicBuildMatrixPoreC: the pairs file") {
    porec::MatrixOptions o = make_options("porec_pairs.cool", {20000}, 3);
    o.out_pairs = std::string(HICX_TEST_OUTPUT_DIR) + "/porec_pairs.pairs";
    (void)porec::build_porec_matrix(o);
    std::ifstream in(o.out_pairs);
    std::string line;
    std::vector<std::string> header;
    std::vector<std::vector<std::string>> rows;
    while (std::getline(in, line)) {
        if (line[0] == '#') {
            header.push_back(line);
            continue;
        }
        std::istringstream fields(line);
        std::vector<std::string> row;
        std::string field;
        while (std::getline(fields, field, '\t')) {
            row.push_back(field);
        }
        rows.push_back(row);
    }
    REQUIRE(header.size() >= 5);
    CHECK(header[0] == "## pairs format v1.0");
    CHECK(header.back() == "#columns: readID chrom1 pos1 chrom2 pos2 strand1 strand2 pair_type walk_distance");
    REQUIRE(rows.size() == 23);
    // sorted by chrom1, chrom2, pos1, pos2 (chrA < chrB)
    const auto key = [](const std::vector<std::string>& r) {
        return std::make_tuple(r[1], r[3], std::stol(r[2]), std::stol(r[4]));
    };
    for (std::size_t i = 1; i < rows.size(); ++i) {
        CHECK(key(rows[i - 1]) <= key(rows[i]));
    }
    CHECK(rows[0] == std::vector<std::string>{"m04", "chrA", "5501", "chrA", "6001", "+", "-", "UU", "1"});
    int adjacent = 0;
    for (const auto& r : rows) {
        adjacent += r[8] == "1" ? 1 : 0;
    }
    CHECK(adjacent == 15);
    // m03 has five fragments: pairs at walk distance 1..4
    std::map<std::string, int> distances;
    for (const auto& r : rows) {
        if (r[0] == "m03") {
            ++distances[r[8]];
        }
    }
    CHECK(distances == std::map<std::string, int>{{"1", 4}, {"2", 3}, {"3", 2}, {"4", 1}});
}

TEST_CASE("hicBuildMatrixPoreC: refusals") {
    porec::MatrixOptions o = make_options("porec_bad.cool", {20000, 50000}, 1);
    CHECK_THROWS(porec::build_porec_matrix(o));  // two resolutions need an mcool
    o = make_options("porec_bad.txt", {20000}, 1);
    CHECK_THROWS(porec::build_porec_matrix(o));
    o = make_options("porec_bad.cool", {}, 1);
    CHECK_THROWS(porec::build_porec_matrix(o));
}
