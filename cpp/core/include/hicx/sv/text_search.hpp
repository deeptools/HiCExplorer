// Plain text searches of the read level structural variant code.

#ifndef HICX_SV_TEXT_SEARCH_HPP
#define HICX_SV_TEXT_SEARCH_HPP

#include <algorithm>
#include <cstdint>
#include <string_view>
#include <vector>

namespace hicx::sv {

// Every start of `needle` in `text`, overlapping hits included, in increasing
// order, plus `offset` (Python re.finditer("(?=needle)", text), the needle
// taken literally). An empty needle matches at every position 0..text.size().
inline void find_all_overlapping(std::string_view text, std::string_view needle, std::int64_t offset,
                                 std::vector<std::int64_t>& out) {
    out.clear();
    std::size_t at = text.find(needle, 0);
    while (at != std::string_view::npos) {
        out.push_back(static_cast<std::int64_t>(at) + offset);
        at = text.find(needle, at + 1);
    }
}

// Python's text[begin:end] for a begin that may be negative (counted from the
// end, clamped to 0) and an end that is clamped to the length.
[[nodiscard]] inline std::string_view python_slice(std::string_view text, std::int64_t begin,
                                                   std::int64_t end) {
    const std::int64_t size = static_cast<std::int64_t>(text.size());
    if (begin < 0) {
        begin = std::max<std::int64_t>(0, begin + size);
    }
    if (end < 0) {
        end = std::max<std::int64_t>(0, end + size);
    }
    begin = std::min(begin, size);
    end = std::min(end, size);
    if (begin >= end) {
        return {};
    }
    return text.substr(static_cast<std::size_t>(begin), static_cast<std::size_t>(end - begin));
}

}  // namespace hicx::sv

#endif  // HICX_SV_TEXT_SEARCH_HPP
