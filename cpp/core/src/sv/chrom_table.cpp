#include "hicx/sv/chrom_table.hpp"

#include <algorithm>

namespace hicx::sv {

ChromTable::ChromTable(const std::vector<std::string>& names) {
    names_ = names;
    names_.emplace_back("clip");
    std::sort(names_.begin(), names_.end());
    names_.erase(std::unique(names_.begin(), names_.end()), names_.end());
    for (std::size_t i = 0; i < names_.size(); ++i) {
        ids_.emplace(names_[i], static_cast<std::int32_t>(i));
    }
    clip_id_ = id("clip");
    tid_to_id_.reserve(names.size());
    for (const std::string& name : names) {
        tid_to_id_.push_back(id(name));
    }
}

std::int32_t ChromTable::id(std::string_view name) const {
    const auto found = ids_.find(name);
    return found == ids_.end() ? -1 : found->second;
}

}  // namespace hicx::sv
