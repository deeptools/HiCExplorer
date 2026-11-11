// Reference names of the read level structural variant code (hicx::sv).
//
// The prototype this code is verified against (call_junctions.py of the Hi-C
// discarded reads work) orders breakends, junction keys and duplicate keys by
// the chromosome NAME as a string. The table therefore hands out ids in the
// byte order of the names, so that comparing two ids compares the two names,
// and an integer id can stand for the name in every sorted structure.
//
// The pseudo name "clip" is part of the table: a junction found by realigning
// a soft clip carries it in the third slot of its duplicate key, where a split
// read carries the name of its last piece's chromosome.

#ifndef HICX_SV_CHROM_TABLE_HPP
#define HICX_SV_CHROM_TABLE_HPP

#include <cstdint>
#include <string>
#include <string_view>
#include <unordered_map>
#include <vector>

namespace hicx::sv {

class ChromTable {
  public:
    // names: the reference names of a BAM header (any order). Duplicates are
    // kept once.
    explicit ChromTable(const std::vector<std::string>& names);

    // Id of a name, -1 when it is neither a reference of the header nor "clip".
    [[nodiscard]] std::int32_t id(std::string_view name) const;
    // Id of the reference with this BAM tid.
    [[nodiscard]] std::int32_t id_of_tid(std::int32_t tid) const {
        return tid_to_id_[static_cast<std::size_t>(tid)];
    }
    [[nodiscard]] const std::string& name(std::int32_t id) const {
        return names_[static_cast<std::size_t>(id)];
    }
    [[nodiscard]] std::int32_t clip_id() const noexcept { return clip_id_; }
    [[nodiscard]] std::size_t size() const noexcept { return names_.size(); }

  private:
    struct Hash {
        using is_transparent = void;
        std::size_t operator()(std::string_view text) const noexcept {
            return std::hash<std::string_view>{}(text);
        }
    };
    struct Equal {
        using is_transparent = void;
        bool operator()(std::string_view a, std::string_view b) const noexcept { return a == b; }
    };
    std::vector<std::string> names_;  // byte order
    std::unordered_map<std::string, std::int32_t, Hash, Equal> ids_;
    std::vector<std::int32_t> tid_to_id_;
    std::int32_t clip_id_ = -1;
};

}  // namespace hicx::sv

#endif  // HICX_SV_CHROM_TABLE_HPP
