// The region modes of the BAM based structural variant tools (docs/sv_resources_spec.md, 1.2 and 6):
// the interval tasks of hicFindInsertions in one place, so that every tool processes a read that
// overlaps two intervals once, and the --regionMinSupport rule.

#ifndef HICX_SV_REGION_SEARCH_HPP
#define HICX_SV_REGION_SEARCH_HPP

#include <algorithm>
#include <cstdint>
#include <stdexcept>
#include <string>
#include <tuple>
#include <vector>

#include "hicx/sv/resources.hpp"

namespace hicx::sv {

// An interval of the search on one reference. prev_end is the end of the previous interval on the same
// reference (-1 for the first): a read that starts before it overlaps the previous interval as well and was
// processed there.
struct SearchInterval {
    std::int32_t tid = -1;
    std::int64_t beg = 0;
    std::int64_t end = 0;
    std::int64_t prev_end = -1;
};

// The intervals of `regions` as fetch tasks, sorted by (tid, begin). `tid_of` maps a chromosome name to the
// reference id of the BAM header (negative: not in the header).
template <class TidOf>
[[nodiscard]] std::vector<SearchInterval> search_intervals(const RegionSet& regions, TidOf&& tid_of) {
    std::vector<SearchInterval> out;
    for (const Interval& interval : regions.intervals()) {
        const std::int32_t tid = tid_of(interval.chrom);
        if (tid >= 0) {
            out.push_back(SearchInterval{tid, interval.begin, interval.end, -1});
        }
    }
    std::stable_sort(out.begin(), out.end(), [](const SearchInterval& a, const SearchInterval& b) {
        return std::tie(a.tid, a.beg) < std::tie(b.tid, b.beg);
    });
    for (std::size_t r = 1; r < out.size(); ++r) {
        if (out[r].tid == out[r - 1].tid) {
            out[r].prev_end = out[r - 1].end;
        }
    }
    return out;
}

// What a tool knows about the intervals and the problem regions of its run.
struct RegionSearch {
    SelectedResources selected;
    std::string mode = "restrict";       // restrict or relax
    std::int32_t min_support = 0;        // --regionMinSupport
    bool drop_problem = false;           // --dropProblemRegions
    bool regions = false;                // intervals given
    bool problem = false;                // problem regions given
    bool restrict = false;               // search only the intervals

    // Resolves the request against the header. `active` is false when no option of the modes is given
    // (then nothing is read and every query is false). `user_regions`: --regions of the tool.
    void select(const SelectionRequest& request, const std::string& mode_name, std::int32_t min_support_value,
                bool drop_problem_regions, bool user_regions, const std::vector<std::string>& names,
                const std::vector<std::int64_t>& lengths) {
        selected = SelectedResources{};
        mode = mode_name;
        min_support = min_support_value;
        drop_problem = drop_problem_regions;
        const bool active = !request.region_files.empty() || !request.problem_files.empty() ||
                            !request.resources.empty() || !request.classify.empty() || !request.species.empty();
        if (active) {
            selected = select_resources(request, names, lengths);
        }
        regions = selected.has_regions;
        problem = selected.has_problem;
        restrict = regions && mode != "relax";
        if (restrict && user_regions) {
            throw std::runtime_error("--regions cannot be combined with intervals in --regionsMode restrict "
                                     "(use --regionsMode relax)");
        }
        if (min_support > 0 && !regions) {
            throw std::runtime_error("--regionMinSupport needs intervals (--regionsFile or a region resource)");
        }
        if (drop_problem && !problem) {
            throw std::runtime_error("--dropProblemRegions needs problem regions (--problemFile or a resource of the role problem)");
        }
    }
    [[nodiscard]] bool in_region(const std::string& chrom, std::int64_t pos) const {
        return regions && pos >= 0 && selected.regions.contains(chrom, pos);
    }
    [[nodiscard]] bool in_problem(const std::string& chrom, std::int64_t pos) const {
        return problem && pos >= 0 && selected.problem.contains(chrom, pos);
    }
    // A support threshold inside an interval is lowered to --regionMinSupport.
    [[nodiscard]] std::int32_t lowered(std::int32_t threshold, const std::string& chrom, std::int64_t pos) const {
        return (min_support > 0 && in_region(chrom, pos)) ? std::min(threshold, min_support) : threshold;
    }
};

}  // namespace hicx::sv

#endif  // HICX_SV_REGION_SEARCH_HPP
