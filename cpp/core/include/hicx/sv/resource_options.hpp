// The command line options of the search modes and the resource collection
// (docs/sv_resources_spec.md), the same names and help in every tool that has them.

#ifndef HICX_SV_RESOURCE_OPTIONS_HPP
#define HICX_SV_RESOURCE_OPTIONS_HPP

#include <cstdint>
#include <string>

#include "hicx/argparse.hpp"
#include "hicx/sv/resources.hpp"

namespace hicx::sv {

struct ResourceOptions {
    SelectionRequest request;
    std::string regions_mode = "restrict";  // restrict or relax
    bool wants_regions() const { return !request.region_files.empty(); }
};

// Adds --regionsFile, --problemFile, --resources, --resourceDir, --regionsMode and --species, and
// --classify when `classify` is set.
void add_resource_options(cli::ArgumentGroup& group, bool classify);
[[nodiscard]] ResourceOptions read_resource_options(const cli::Namespace& ns, bool classify);

// `text` with `extra` inserted before the first occurrence of `marker` (the end when absent).
[[nodiscard]] inline std::string insert_before(std::string text, const std::string& marker, const std::string& extra) {
    const std::size_t at = text.find(marker);
    text.insert(at == std::string::npos ? text.size() : at, extra);
    return text;
}

// The two options every tool with intervals adds next to the shared ones.
void add_region_threshold_options(cli::ArgumentGroup& group, bool drop_problem);
// Reads them; returns false and writes the reason to `error` for a negative --regionMinSupport.
[[nodiscard]] bool read_region_threshold_options(const cli::Namespace& ns, bool drop_problem, std::int32_t& region_min_support,
                                                 bool& drop_problem_regions, std::string& error);

// Lines of the usage string and the help text of these options (every tool pastes them in).
[[nodiscard]] const char* resource_usage_text(bool classify);
[[nodiscard]] const char* resource_help_text(bool classify);

}  // namespace hicx::sv

#endif  // HICX_SV_RESOURCE_OPTIONS_HPP
