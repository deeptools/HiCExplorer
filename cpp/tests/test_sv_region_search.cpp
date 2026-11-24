// Unit tests of the region modes shared by the BAM based structural variant tools
// (hicx/sv/region_search.hpp, docs/sv_resources_spec.md section 1.2).

#include <doctest/doctest.h>

#include <filesystem>
#include <fstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "hicx/sv/region_search.hpp"

using namespace hicx::sv;
namespace fs = std::filesystem;

namespace {

const std::vector<std::string> kNames = {"chrA", "chrB"};
const std::vector<std::int64_t> kLengths = {60000, 40000};

std::string write_bed(const std::string& name, const std::string& text) {
    const fs::path path = fs::path(HICX_TEST_OUTPUT_DIR) / ("sv_region_search_" + name);
    std::ofstream(path, std::ios::binary) << text;
    return path.string();
}

std::int32_t tid_of(const std::string& name) {
    for (std::size_t i = 0; i < kNames.size(); ++i) {
        if (kNames[i] == name) {
            return static_cast<std::int32_t>(i);
        }
    }
    return -1;
}

}  // namespace

TEST_CASE("sv region search: intervals are sorted by (reference, begin) and know the end of the previous one") {
    RegionSet set;
    set.add("chrB", 100, 200);
    set.add("chrA", 5000, 6000);
    set.add("chrA", 1000, 2000);
    set.add("chrA", 1900, 2500);  // overlaps the interval before: merged
    set.add("chrA", 9000, 9100);
    set.finish();
    const std::vector<SearchInterval> tasks = search_intervals(set, tid_of);
    REQUIRE(tasks.size() == 4);
    CHECK(tasks[0].tid == 0);
    CHECK(tasks[0].beg == 1000);
    CHECK(tasks[0].end == 2500);
    CHECK(tasks[0].prev_end == -1);
    CHECK(tasks[1].beg == 5000);
    CHECK(tasks[1].prev_end == 2500);
    CHECK(tasks[2].beg == 9000);
    CHECK(tasks[2].prev_end == 6000);
    CHECK(tasks[3].tid == 1);
    CHECK(tasks[3].prev_end == -1);  // another reference
}

TEST_CASE("sv region search: intervals of a reference that the header lacks are left out") {
    RegionSet set;
    set.add("chrZ", 1, 10);
    set.add("chrA", 1, 10);
    set.finish();
    const std::vector<SearchInterval> tasks = search_intervals(set, tid_of);
    REQUIRE(tasks.size() == 1);
    CHECK(tasks[0].tid == 0);
}

TEST_CASE("sv region search: thresholds are lowered inside an interval only") {
    const std::string bed = write_bed("lower.bed", "chrA\t1000\t2000\n");
    SelectionRequest request;
    request.region_files = {bed};
    RegionSearch search;
    search.select(request, "relax", 2, false, false, kNames, kLengths);
    CHECK(search.regions);
    CHECK_FALSE(search.restrict);
    CHECK(search.lowered(5, "chrA", 1500) == 2);
    CHECK(search.lowered(5, "chrA", 2000) == 5);  // half open
    CHECK(search.lowered(5, "chrB", 1500) == 5);
    CHECK(search.lowered(1, "chrA", 1500) == 1);  // never raised
    CHECK(search.in_region("chrA", 1000));
    CHECK_FALSE(search.in_region("chrA", 999));
    CHECK_FALSE(search.in_region("chrA", -1));
}

TEST_CASE("sv region search: without --regionMinSupport the thresholds are the same inside") {
    const std::string bed = write_bed("same.bed", "chrA\t1000\t2000\n");
    SelectionRequest request;
    request.region_files = {bed};
    RegionSearch search;
    search.select(request, "restrict", 0, false, false, kNames, kLengths);
    CHECK(search.restrict);
    CHECK(search.lowered(5, "chrA", 1500) == 5);
}

TEST_CASE("sv region search: nothing requested means nothing is read and every query is false") {
    RegionSearch search;
    search.select(SelectionRequest{}, "restrict", 0, false, false, kNames, kLengths);
    CHECK_FALSE(search.regions);
    CHECK_FALSE(search.problem);
    CHECK_FALSE(search.restrict);
    CHECK_FALSE(search.in_region("chrA", 5));
    CHECK_FALSE(search.in_problem("chrA", 5));
    CHECK(search.lowered(3, "chrA", 5) == 3);
}

TEST_CASE("sv region search: option conflicts are errors") {
    const std::string bed = write_bed("conflict.bed", "chrA\t1000\t2000\n");
    SelectionRequest request;
    request.region_files = {bed};
    RegionSearch search;
    CHECK_THROWS_AS(search.select(request, "restrict", 0, false, true, kNames, kLengths), std::runtime_error);
    CHECK_NOTHROW(search.select(request, "relax", 0, false, true, kNames, kLengths));
    CHECK_THROWS_AS(search.select(SelectionRequest{}, "restrict", 3, false, false, kNames, kLengths), std::runtime_error);
    CHECK_THROWS_AS(search.select(request, "restrict", 0, true, false, kNames, kLengths), std::runtime_error);
}

TEST_CASE("sv region search: problem regions are flagged and do not search") {
    const std::string bed = write_bed("problem.bed", "chrB\t10\t20\n");
    SelectionRequest request;
    request.problem_files = {bed};
    RegionSearch search;
    search.select(request, "restrict", 0, true, false, kNames, kLengths);
    CHECK(search.problem);
    CHECK_FALSE(search.regions);
    CHECK_FALSE(search.restrict);
    CHECK(search.in_problem("chrB", 15));
    CHECK_FALSE(search.in_problem("chrB", 20));
    CHECK(search.drop_problem);
}

TEST_CASE("sv region search: a BED of another naming is an error") {
    const std::string bed = write_bed("naming.bed", "1\t1000\t2000\n");
    SelectionRequest request;
    request.region_files = {bed};
    RegionSearch search;
    CHECK_THROWS_AS(search.select(request, "restrict", 0, false, false, kNames, kLengths), std::runtime_error);
}
