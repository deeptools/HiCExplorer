#include "hicx/sv/phase.hpp"

#include <algorithm>
#include <memory>
#include <stdexcept>

#include "hicx/vcf_file.hpp"

namespace hicx::sv {

PhasedSites PhasedSites::load(const std::string& vcf_path) {
    PhasedSites result;
    VcfReader reader(vcf_path);
    VcfRecord record;
    Genotype genotype;
    struct Pending {
        PhasedSite site;
        std::size_t order;
    };
    std::map<std::string, std::vector<Pending>> pending;
    std::size_t order = 0;
    while (reader.read(record)) {
        if (record.alts.empty() || record.ref.size() != 1 || record.alts[0].size() != 1) {
            continue;
        }
        if (!reader.first_sample_genotype(genotype) || !genotype.phased) {
            continue;
        }
        const std::vector<int>& gt = genotype.alleles;
        if (std::find(gt.begin(), gt.end(), -1) != gt.end()) {
            continue;
        }
        if (gt.size() < 2) {
            ++result.skipped_;
            continue;
        }
        if (gt[0] == gt[1]) {
            continue;
        }
        std::int64_t ps = 0;
        if (!reader.first_sample_int("PS", ps)) {
            continue;
        }
        const std::size_t n_alleles = 1 + record.alts.size();
        if (static_cast<std::size_t>(gt[0]) >= n_alleles || static_cast<std::size_t>(gt[1]) >= n_alleles) {
            throw std::runtime_error("genotype with an allele index beyond ALT at " + record.chrom + ":" +
                                     std::to_string(record.pos) + " in " + vcf_path);
        }
        const auto allele = [&](int index) { return index == 0 ? record.ref : record.alts[static_cast<std::size_t>(index) - 1]; };
        PhasedSite site;
        site.pos = record.pos - 1;
        site.h1 = allele(gt[0]);
        site.h2 = allele(gt[1]);
        site.ps = ps;
        pending[record.chrom].push_back(Pending{std::move(site), order++});
        // The extent of a phase set counts every usable record, also one that a
        // later record at the same position replaces.
        auto key = std::make_pair(record.chrom, ps);
        const std::int64_t p0 = record.pos - 1;
        auto it = result.spans_.find(key);
        if (it == result.spans_.end()) {
            result.spans_.emplace(std::move(key), std::make_pair(p0, p0));
        } else {
            it->second.first = std::min(it->second.first, p0);
            it->second.second = std::max(it->second.second, p0);
        }
    }
    for (auto& [chrom, list] : pending) {
        std::stable_sort(list.begin(), list.end(), [](const Pending& a, const Pending& b) { return a.site.pos < b.site.pos; });
        std::vector<PhasedSite>& out = result.sites_[chrom];
        for (Pending& p : list) {
            if (!out.empty() && out.back().pos == p.site.pos) {
                out.back() = std::move(p.site);  // the later record wins
            } else {
                out.push_back(std::move(p.site));
            }
        }
    }
    return result;
}

const std::vector<PhasedSite>* PhasedSites::chromosome(const std::string& name) const {
    const auto it = sites_.find(name);
    return it == sites_.end() ? nullptr : &it->second;
}

bool PhasedSites::span(const std::string& chrom, std::int64_t ps, std::int64_t& lo, std::int64_t& hi) const {
    const auto it = spans_.find(std::make_pair(chrom, ps));
    if (it == spans_.end()) {
        return false;
    }
    lo = it->second.first;
    hi = it->second.second;
    return true;
}

void PhasedSites::erase(const std::string& chrom, std::int64_t pos) {
    const auto it = sites_.find(chrom);
    if (it == sites_.end()) {
        return;
    }
    std::vector<PhasedSite>& list = it->second;
    const auto at = std::lower_bound(list.begin(), list.end(), pos,
                                     [](const PhasedSite& s, std::int64_t p) { return s.pos < p; });
    if (at != list.end() && at->pos == pos) {
        list.erase(at);
    }
}

std::size_t PhasedSites::size() const noexcept {
    std::size_t n = 0;
    for (const auto& entry : sites_) {
        n += entry.second.size();
    }
    return n;
}

std::vector<const std::vector<PhasedSite>*> PhasedSites::by_tid(const std::vector<std::string>& references) const {
    std::vector<const std::vector<PhasedSite>*> out(references.size(), nullptr);
    for (std::size_t i = 0; i < references.size(); ++i) {
        out[i] = chromosome(references[i]);
    }
    return out;
}

void DecodedRead::decode(const BamRecord& record) {
    tid = record.tid();
    start = record.pos();
    end = record.end_pos();
    flag = record.flag();
    mapq = record.mapq();
    record.cigar_into(cigar);
    record.sequence_into(seq);
    has_qual = record.qualities_into(qual);
}

void read_votes(const DecodedRead& read, const std::vector<PhasedSite>* sites, std::int32_t min_bq,
                std::vector<SiteVote>& out) {
    if (sites == nullptr || sites->empty() || read.seq.empty()) {
        return;
    }
    std::int64_t rp = read.start;
    std::int64_t qp = 0;
    for (const CigarElement& el : read.cigar) {
        const std::int64_t n = el.length;
        switch (el.op) {
            case 'M': case '=': case 'X': {
                auto it = std::lower_bound(sites->begin(), sites->end(), rp,
                                           [](const PhasedSite& s, std::int64_t p) { return s.pos < p; });
                for (; it != sites->end() && it->pos < rp + n; ++it) {
                    const std::int64_t q = qp + (it->pos - rp);
                    if (q >= static_cast<std::int64_t>(read.seq.size())) {
                        break;
                    }
                    if (read.has_qual && read.qual[static_cast<std::size_t>(q)] < min_bq) {
                        continue;
                    }
                    const char base = read.seq[static_cast<std::size_t>(q)];
                    if (it->h1.size() == 1 && base == it->h1[0]) {
                        out.push_back(SiteVote{read.tid, it->ps, 1, it->pos});
                    } else if (it->h2.size() == 1 && base == it->h2[0]) {
                        out.push_back(SiteVote{read.tid, it->ps, 2, it->pos});
                    }
                }
                rp += n;
                qp += n;
                break;
            }
            case 'I': case 'S':
                qp += n;
                break;
            case 'D': case 'N':
                rp += n;
                break;
            default:
                break;  // H, P
        }
    }
}

bool usable_read(std::uint16_t flag, std::uint8_t mapq) {
    return (flag & (0x4 | 0x100 | 0x800 | 0x400 | 0x200)) == 0 && mapq >= kMinMapq;
}

PlainRegion parse_plain_region(const std::string& text) {
    const std::size_t colon = text.find(':');
    if (colon == std::string::npos || text.find(':', colon + 1) != std::string::npos) {
        throw std::runtime_error("region '" + text + "' is not chrom:start-end");
    }
    std::string range;
    for (const char c : text.substr(colon + 1)) {
        if (c != ',') {
            range += c;
        }
    }
    const std::size_t dash = range.find('-');
    if (dash == std::string::npos || range.find('-', dash + 1) != std::string::npos) {
        throw std::runtime_error("region '" + text + "' is not chrom:start-end");
    }
    PlainRegion region;
    region.chrom = text.substr(0, colon);
    try {
        std::size_t used_a = 0;
        std::size_t used_b = 0;
        const std::string a = range.substr(0, dash);
        const std::string b = range.substr(dash + 1);
        region.start = std::stoll(a, &used_a);
        region.end = std::stoll(b, &used_b);
        if (used_a != a.size() || used_b != b.size()) {
            throw std::invalid_argument("trailing");
        }
    } catch (const std::exception&) {
        throw std::runtime_error("region '" + text + "' has non-numeric coordinates");
    }
    return region;
}

namespace {
struct ThreadBam {
    std::string path;
    std::unique_ptr<BamReader> reader;
};
ThreadBam& thread_bam() {
    thread_local ThreadBam holder;
    return holder;
}
}  // namespace

BamReader& thread_bam_reader(const std::string& path) {
    ThreadBam& holder = thread_bam();
    if (!holder.reader || holder.path != path) {
        holder.reader = std::make_unique<BamReader>(path);
        holder.reader->load_index();
        holder.path = path;
    }
    return *holder.reader;
}

void release_thread_bam_reader() {
    ThreadBam& holder = thread_bam();
    holder.reader.reset();
    holder.path.clear();
}

}  // namespace hicx::sv
