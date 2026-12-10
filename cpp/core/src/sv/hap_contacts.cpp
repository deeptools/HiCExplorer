#include "hicx/sv/hap_contacts.hpp"

#include <algorithm>
#include <fstream>
#include <map>
#include <stdexcept>
#include <tuple>
#include <unordered_map>

#include "hicx/bins.hpp"
#include "hicx/bam_file.hpp"
#include "hicx/cool_adapter.hpp"
#include "hicx/parallel.hpp"
#include "hicx/sv/phase.hpp"

namespace hicx::sv {
namespace {

struct Region {
    std::int32_t tid;
    std::int64_t start;
    std::int64_t end;
};

struct Task {
    std::size_t region;
    std::int64_t beg;
    std::int64_t end;
};

struct Mate {
    std::string name;
    std::int32_t tid;
    std::int64_t pos;
    std::vector<std::tuple<std::int32_t, std::int64_t, int>> votes;  // (tid, ps, hap)
};

bool inside(const std::vector<PlainRegion>& regions, const std::string& chrom, std::int64_t pos) {
    for (const PlainRegion& r : regions) {
        if (r.chrom == chrom && r.start <= pos && pos < r.end) {
            return true;
        }
    }
    return false;
}

bool inside_one(const PlainRegion& r, const std::string& chrom, std::int64_t pos) {
    return r.chrom == chrom && r.start <= pos && pos < r.end;
}

// "PS:h" parts joined by "|" in order of phase set, or "NA". Phase-set numbers
// belong to one chromosome, so votes are counted per (chromosome, PS); when the
// votes of a pair come from two chromosomes the parts are "chrom:PS:h", in
// order of chromosome and phase set (the label of a pair on one chromosome is
// unchanged).
std::string label_of(const std::vector<std::tuple<std::int32_t, std::int64_t, int>>& votes,
                     const std::vector<std::string>& references) {
    std::map<std::pair<std::int32_t, std::int64_t>, std::pair<std::int64_t, std::int64_t>> by;
    for (const auto& [tid, ps, h] : votes) {
        auto& c = by[{tid, ps}];
        (h == 1 ? c.first : c.second) += 1;
    }
    bool two_chromosomes = false;
    for (const auto& [key, c] : by) {
        two_chromosomes = two_chromosomes || key.first != by.begin()->first.first;
    }
    std::vector<std::pair<std::string, std::string>> parts;  // sort key, text
    for (const auto& [key, c] : by) {
        if (c.first != c.second) {
            const std::string chrom = references[static_cast<std::size_t>(key.first)];
            const std::string text = (two_chromosomes ? chrom + ':' : std::string()) + std::to_string(key.second) +
                                     ':' + (c.first > c.second ? '1' : '2');
            parts.emplace_back(two_chromosomes ? chrom : std::string(), text);
        }
    }
    // one chromosome: the order of phase sets, as before; two: by chromosome name, then phase set
    std::stable_sort(parts.begin(), parts.end(),
                     [](const auto& a, const auto& b) { return a.first < b.first; });
    std::string label;
    for (const auto& [key, text] : parts) {
        if (!label.empty()) {
            label += '|';
        }
        label += text;
    }
    return label.empty() ? "NA" : label;
}

using PixelKey = std::tuple<std::string, std::string, std::int64_t, std::string, std::int64_t>;

}  // namespace

HapContactsResult hap_contacts(const HapContactsOptions& options) {
    if (options.regions.empty()) {
        throw std::runtime_error("at least one region is required");
    }
    if (options.resolution < 1) {
        throw std::runtime_error("the resolution must be at least 1");
    }
    std::vector<PlainRegion> plain;
    for (const std::string& text : options.regions) {
        plain.push_back(parse_plain_region(text));
    }
    PhasedSites phased = PhasedSites::load(options.phased_vcf);
    std::vector<std::string> references;
    std::vector<std::int64_t> lengths;
    std::vector<Region> regions;
    {
        BamReader header(options.bam);
        header.load_index();
        references = header.references();
        lengths = header.lengths();
        for (const PlainRegion& r : plain) {
            const std::int32_t tid = header.tid_of(r.chrom);
            if (tid < 0) {
                throw std::runtime_error("'" + r.chrom + "' is not a reference of " + options.bam);
            }
            regions.push_back(Region{tid, r.start, r.end});
        }
    }
    const auto sites = phased.by_tid(references);

    std::vector<Task> tasks;
    const std::int64_t chunk = std::max<std::int64_t>(1, options.chunk_bp);
    for (std::size_t r = 0; r < regions.size(); ++r) {
        std::int64_t beg = regions[r].start;
        do {
            const std::int64_t end = std::min(regions[r].end, beg + chunk);
            tasks.push_back(Task{r, beg, end});
            beg = end;
        } while (beg < regions[r].end);
    }
    std::vector<std::vector<Mate>> found(tasks.size());
    parallel_for(tasks.size(), std::max(1U, options.threads), [&](std::size_t i) {
        BamReader& bam = thread_bam_reader(options.bam);
        const Task& task = tasks[i];
        bam.fetch(regions[task.region].tid, std::max<std::int64_t>(0, task.beg), task.end);
        BamRecord record;
        DecodedRead read;
        while (bam.read(record)) {
            const std::uint16_t flag = record.flag();
            // The prototype's filter: no QC-fail test here.
            if ((flag & (0x4 | 0x100 | 0x800 | 0x400)) != 0 || record.mapq() < kMinMapq || (flag & 0x1) == 0 ||
                (flag & 0x8) != 0) {
                continue;
            }
            const std::int64_t start = record.pos();
            if (!(task.beg <= start && start < task.end)) {
                continue;
            }
            // overlapping or repeated --regions: a read belongs to the first region that holds its start
            bool earlier = false;
            for (std::size_t r = 0; r < task.region && !earlier; ++r) {
                earlier = regions[r].tid == record.tid() && regions[r].start <= start && start < regions[r].end;
            }
            if (earlier) {
                continue;
            }
            if (record.mate_tid() < 0 ||
                !inside(plain, references[static_cast<std::size_t>(record.mate_tid())], record.mate_pos())) {
                continue;
            }
            Mate mate;
            mate.name = record.qname();
            mate.tid = record.tid();
            mate.pos = start;
            std::vector<SiteVote> votes;
            read.decode(record);
            read_votes(read, sites[static_cast<std::size_t>(read.tid)], options.min_bq, votes);
            for (const SiteVote& v : votes) {
                mate.votes.emplace_back(record.tid(), v.ps, v.hap);
            }
            found[i].push_back(std::move(mate));
        }
    });
    release_thread_bam_reader();

    // Reads grouped by name in order of first appearance.
    struct Pair {
        std::vector<std::pair<std::string, std::int64_t>> positions;
        std::vector<std::tuple<std::int32_t, std::int64_t, int>> votes;
    };
    std::vector<Pair> pairs;
    std::unordered_map<std::string, std::size_t> index;
    for (std::vector<Mate>& list : found) {
        for (Mate& m : list) {
            const auto [it, added] = index.try_emplace(std::move(m.name), pairs.size());
            if (added) {
                pairs.emplace_back();
            }
            Pair& p = pairs[it->second];
            p.positions.emplace_back(references[static_cast<std::size_t>(m.tid)], m.pos);
            p.votes.insert(p.votes.end(), m.votes.begin(), m.votes.end());
        }
        list.clear();
        list.shrink_to_fit();
    }
    index.clear();

    std::vector<std::pair<PlainRegion, PlainRegion>> links;
    for (const auto& [x, y] : options.links) {
        links.emplace_back(parse_plain_region(x), parse_plain_region(y));
    }
    std::map<PixelKey, std::int64_t> pix;           // sorted for the table
    std::vector<std::string> label_order;           // first appearance
    std::map<std::string, std::int64_t> totals_map;
    std::vector<std::map<std::string, std::int64_t>> link_counts(links.size());
    const std::int64_t res = options.resolution;
    for (Pair& p : pairs) {
        if (p.positions.size() != 2) {
            continue;
        }
        const std::string lab = label_of(p.votes, references);
        std::sort(p.positions.begin(), p.positions.end());
        const auto& [c1, p1] = p.positions[0];
        const auto& [c2, p2] = p.positions[1];
        if (totals_map.emplace(lab, 0).second) {
            label_order.push_back(lab);
        }
        ++totals_map[lab];
        ++pix[PixelKey{lab, c1, p1 / res * res, c2, p2 / res * res}];
        for (std::size_t i = 0; i < links.size(); ++i) {
            const auto& [x, y] = links[i];
            if ((inside_one(x, c1, p1) && inside_one(y, c2, p2)) || (inside_one(y, c1, p1) && inside_one(x, c2, p2))) {
                ++link_counts[i][lab];
            }
        }
    }
    pairs.clear();
    pairs.shrink_to_fit();

    {
        std::ofstream out(options.prefix + ".pixels.tsv", std::ios::binary | std::ios::trunc);
        if (!out) {
            throw std::runtime_error("cannot write " + options.prefix + ".pixels.tsv");
        }
        out << "label\tchrom1\tbin1\tchrom2\tbin2\tcount\n";
        for (const auto& [key, count] : pix) {
            out << std::get<0>(key) << '\t' << std::get<1>(key) << '\t' << std::get<2>(key) << '\t' << std::get<3>(key)
                << '\t' << std::get<4>(key) << '\t' << count << '\n';
        }
    }
    {
        std::ofstream out(options.prefix + ".links.tsv", std::ios::binary | std::ios::trunc);
        if (!out) {
            throw std::runtime_error("cannot write " + options.prefix + ".links.tsv");
        }
        out << "link\tlabel\tpairs\tlabel_total\n";
        for (std::size_t i = 0; i < links.size(); ++i) {
            for (const auto& [lab, total] : totals_map) {  // sorted by label
                const auto it = link_counts[i].find(lab);
                if (it == link_counts[i].end() || it->second == 0) {
                    continue;
                }
                out << options.links[i].first << '~' << options.links[i].second << '\t' << lab << '\t' << it->second
                    << '\t' << total << '\n';
            }
        }
    }

    HapContactsResult result;
    for (const std::string& lab : label_order) {
        result.totals.emplace_back(lab, totals_map[lab]);
    }

    // One cool per label: whole chromosomes of the regions from 0 in bins of
    // `resolution`, the last bin cut at the chromosome end.
    std::vector<std::string> chroms;
    for (const PlainRegion& r : plain) {
        if (std::find(chroms.begin(), chroms.end(), r.chrom) == chroms.end()) {
            chroms.push_back(r.chrom);
        }
    }
    std::vector<CutInterval> bins;
    std::map<std::pair<std::string, std::int64_t>, std::int32_t> bin_index;
    for (const std::string& c : chroms) {
        const std::int64_t len = lengths[static_cast<std::size_t>(
            std::find(references.begin(), references.end(), c) - references.begin())];
        for (std::int64_t b = 0; b < len; b += res) {
            bin_index[{c, b}] = static_cast<std::int32_t>(bins.size());
            CutInterval bin;
            bin.chrom = c;
            bin.start = b;
            bin.end = std::min(len, b + res);
            bins.push_back(std::move(bin));
        }
    }
    for (const std::string& lab : label_order) {
        if (totals_map[lab] < options.min_cool || lab == "NA") {
            continue;
        }
        std::map<std::pair<std::int32_t, std::int32_t>, std::int64_t> cells;
        for (const auto& [key, count] : pix) {
            if (std::get<0>(key) != lab) {
                continue;
            }
            const auto a = bin_index.find({std::get<1>(key), std::get<2>(key)});
            const auto b = bin_index.find({std::get<3>(key), std::get<4>(key)});
            if (a == bin_index.end() || b == bin_index.end()) {
                continue;
            }
            cells[{std::min(a->second, b->second), std::max(a->second, b->second)}] += count;
        }
        std::vector<CountPixel> pixels;
        pixels.reserve(cells.size());
        for (const auto& [ij, count] : cells) {
            pixels.push_back(CountPixel{ij.first, ij.second, count});
        }
        std::string name;
        for (const char ch : lab) {
            if (ch == ':') {
                name += '_';
            } else if (ch == '|') {
                name += "__";
            } else {
                name += ch;
            }
        }
        const std::string path = options.prefix + "." + name + ".cool";
        write_count_cool(path, bins, pixels);
        result.cool_files.push_back(path);
    }
    return result;
}

}  // namespace hicx::sv
