// A small command line over the read API of the multi-way extension
// (hicx/multiway.hpp), used for the validation of hicBuildMatrixPoreC and as a
// worked example of the API. Not installed.
//
//   multiway_query FILE::/resolutions/RES CHROM1:POS1 CHROM2:POS2 [TOP]
//
// Lists the molecules that touch the bins of both positions and the bins those
// molecules contact most (every molecule counted once per bin), with the bin
// coordinates; with a single position the molecules of that bin.

#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <map>
#include <string>
#include <vector>

#include "hicx/cool_adapter.hpp"
#include "hicx/multiway.hpp"

namespace {

std::int64_t bin_of(const hicx::CoolFile& cool, std::int64_t resolution, const std::string& position) {
    const std::size_t colon = position.find(':');
    const std::string chrom = position.substr(0, colon);
    const long long pos = std::atoll(position.c_str() + colon + 1);
    return cool.extent(chrom).first + pos / resolution;
}

}  // namespace

int main(int argc, char** argv) {
    if (argc < 3) {
        std::fprintf(stderr, "usage: multiway_query FILE::/resolutions/RES CHROM1:POS1 [CHROM2:POS2] [TOP]\n");
        return 2;
    }
    try {
        const std::string uri = argv[1];
        hicx::CoolFile cool(uri);
        hicx::multiway::MoleculeStore store(uri);
        const std::vector<hicx::CutInterval> bins = cool.read_bins();
        const std::int64_t first = bin_of(cool, store.resolution(), argv[2]);
        std::int64_t second = -1;
        int top = 10;
        for (int a = 3; a < argc; ++a) {
            if (std::string(argv[a]).find(':') != std::string::npos) {
                second = bin_of(cool, store.resolution(), argv[a]);
            } else {
                top = std::atoi(argv[a]);
            }
        }
        const std::vector<std::int64_t> molecules =
            second >= 0 ? store.molecules_at_bins(first, second) : store.molecules_at_bin(first);
        const auto name = [&](std::int64_t bin) {
            const hicx::CutInterval& b = bins[static_cast<std::size_t>(bin)];
            return b.chrom + ":" + std::to_string(b.start) + "-" + std::to_string(b.end);
        };
        std::printf("bin1\t%lld\t%s\n", static_cast<long long>(first), name(first).c_str());
        if (second >= 0) {
            std::printf("bin2\t%lld\t%s\n", static_cast<long long>(second), name(second).c_str());
        }
        std::printf("molecules\t%zu\n", molecules.size());
        std::map<std::int64_t, std::int64_t> others;
        for (const std::int64_t m : molecules) {
            std::vector<std::int64_t> distinct = store.fragment_bins(m);
            std::sort(distinct.begin(), distinct.end());
            distinct.erase(std::unique(distinct.begin(), distinct.end()), distinct.end());
            for (const std::int64_t bin : distinct) {
                if (bin != first && bin != second) {
                    ++others[bin];
                }
            }
        }
        std::vector<std::pair<std::int64_t, std::int64_t>> ranked(others.begin(), others.end());
        std::stable_sort(ranked.begin(), ranked.end(), [](const auto& a, const auto& b) { return a.second > b.second; });
        std::printf("rank\tbin\tregion\tmolecules\n");
        for (int i = 0; i < top && i < static_cast<int>(ranked.size()); ++i) {
            std::printf("%d\t%lld\t%s\t%lld\n", i + 1, static_cast<long long>(ranked[static_cast<std::size_t>(i)].first),
                        name(ranked[static_cast<std::size_t>(i)].first).c_str(),
                        static_cast<long long>(ranked[static_cast<std::size_t>(i)].second));
        }
        if (second >= 0 && !molecules.empty() && store.has_read_names()) {
            std::printf("first molecules:");
            for (std::size_t i = 0; i < molecules.size() && i < 5; ++i) {
                std::printf(" %s", store.read_name(molecules[i]).c_str());
            }
            std::printf("\n");
        }
    } catch (const std::exception& error) {
        std::fprintf(stderr, "multiway_query: %s\n", error.what());
        return 1;
    }
    return 0;
}
