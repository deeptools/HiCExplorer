#include "hicx/sv/event_haplotype.hpp"

#include <algorithm>
#include <array>
#include <cstdio>
#include <cstdlib>
#include <map>
#include <set>
#include <stdexcept>
#include <unordered_set>

#include "hicx/bam_file.hpp"
#include "hicx/gz_text.hpp"
#include "hicx/parallel.hpp"
#include "hicx/stats_ops.hpp"
#include "hicx/sv/phase.hpp"
#include "hicx/vcf_file.hpp"

namespace hicx::sv {
namespace {

constexpr std::int64_t kTol = 3;
constexpr std::int64_t kMinClip = 10;
constexpr std::int64_t kSpan = 10;
constexpr std::int64_t kFar = 10'000;  // a vote site this far away is out of reach of WGS pairs
constexpr std::int64_t kFetchFlank = 300;
constexpr std::int64_t kContactWindow = 50'000;
constexpr std::int64_t kContactMinDistance = 1'000'000;

using Key = std::pair<std::int32_t, std::int64_t>;  // (tid, phase set)

enum class Call { None, Alt, Ref };

bool is_clip(const CigarElement& e) { return e.op == 'S'; }

// No indel inside [lo, hi] (reference, 0-based): the prototype's contiguous().
bool contiguous(const DecodedRead& r, std::int64_t lo, std::int64_t hi) {
    std::int64_t rp = r.start;
    for (const CigarElement& el : r.cigar) {
        const std::int64_t n = el.length;
        switch (el.op) {
            case 'M': case '=': case 'X':
                rp += n;
                break;
            case 'D': case 'N':
                if (lo <= rp && rp <= hi) {
                    return false;
                }
                rp += n;
                break;
            case 'I':
                if (lo <= rp && rp <= hi) {
                    return false;
                }
                break;
            default:
                break;
        }
    }
    return true;
}

Call classify_breakend(const DecodedRead& r, std::int64_t pos, char side) {
    if (r.cigar.empty()) {
        return Call::None;
    }
    if (side == 'L') {
        const CigarElement& last = r.cigar.back();
        if (is_clip(last) && last.length >= kMinClip && std::llabs(r.end - 1 - pos) <= kTol) {
            return Call::Alt;
        }
    } else {
        const CigarElement& first = r.cigar.front();
        if (is_clip(first) && first.length >= kMinClip && std::llabs(r.start - pos) <= kTol) {
            return Call::Alt;
        }
    }
    if (r.start <= pos - kSpan && r.end > pos + kSpan && contiguous(r, pos - kSpan, pos + kSpan)) {
        return Call::Ref;
    }
    return Call::None;
}

Call classify_indel(const DecodedRead& r, std::int64_t pos, const std::string& ref, const std::string& alt) {
    if (r.cigar.empty()) {
        return Call::None;
    }
    const std::int64_t d = static_cast<std::int64_t>(alt.size()) - static_cast<std::int64_t>(ref.size());
    std::int64_t rp = r.start;
    for (const CigarElement& el : r.cigar) {
        const std::int64_t n = el.length;
        if (el.op == 'I' && d > 0 && n == d && std::llabs(rp - 1 - pos) <= kTol) {
            return Call::Alt;
        }
        if (el.op == 'D' && d < 0 && n == -d && std::llabs(rp - 1 - pos) <= kTol) {
            return Call::Alt;
        }
        if (el.op == 'M' || el.op == 'D' || el.op == 'N' || el.op == '=' || el.op == 'X') {
            rp += n;
        }
    }
    const std::int64_t lo = pos - kSpan;
    const std::int64_t hi = pos + std::max<std::int64_t>(static_cast<std::int64_t>(ref.size()), 1) + kSpan;
    if (d >= 15) {
        const CigarElement& first = r.cigar.front();
        const CigarElement& last = r.cigar.back();
        if (is_clip(first) && first.length >= kMinClip && lo <= r.start && r.start <= hi + d) {
            return Call::Alt;
        }
        if (is_clip(last) && last.length >= kMinClip && lo - d <= r.end - 1 && r.end - 1 <= hi) {
            return Call::Alt;
        }
    }
    if (r.start <= lo && r.end > hi && contiguous(r, lo, hi)) {
        const bool any_clip = std::any_of(r.cigar.begin(), r.cigar.end(), is_clip);
        if (!any_clip || d < 15) {
            return Call::Ref;
        }
    }
    return Call::None;
}

Call classify_snv(const DecodedRead& r, std::int64_t pos, const std::string& alt) {
    std::int64_t rp = r.start;
    std::int64_t qp = 0;
    for (const CigarElement& el : r.cigar) {
        const std::int64_t n = el.length;
        switch (el.op) {
            case 'M': case '=': case 'X':
                if (pos >= rp && pos < rp + n) {
                    const std::int64_t q = qp + (pos - rp);
                    if (q < static_cast<std::int64_t>(r.seq.size())) {
                        return (alt.size() == 1 && r.seq[static_cast<std::size_t>(q)] == alt[0]) ? Call::Alt : Call::Ref;
                    }
                    return Call::None;
                }
                rp += n;
                qp += n;
                break;
            case 'I': case 'S':
                qp += n;
                break;
            case 'D': case 'N':
                rp += n;
                break;
            default:
                break;
        }
    }
    return Call::None;
}

struct Counts {
    std::array<std::int64_t, 3> h{};  // index 1, 2
};

struct Hit {
    bool alt = false;
    BamRecord record;
    std::int64_t start = 0;
    std::int32_t tid = -1;
    std::vector<SiteVote> own;
};

struct Shared {
    const HaplotypeOptions* options;
    const PhasedSites* phased;
    std::vector<std::string> references;
    std::vector<const std::vector<PhasedSite>*> sites;  // by tid
};

// The votes of a read pair per phase block of its chromosomes: majority
// haplotype, and whether the deciding sites are all >= kFar from the read.
void pair_vote(const std::vector<SiteVote>& own, const std::vector<SiteVote>& mate, std::int32_t read_tid,
               std::int64_t read_start, bool far_only, std::int32_t event_tid, std::int64_t event_pos,
               std::map<Key, std::pair<int, bool>>& out) {
    out.clear();
    std::map<Key, std::vector<const SiteVote*>> by;
    for (const std::vector<SiteVote>* list : {&own, &mate}) {
        for (const SiteVote& v : *list) {
            if (far_only && v.tid == event_tid && std::llabs(v.pos - event_pos) < kFar) {
                continue;
            }
            by[Key{v.tid, v.ps}].push_back(&v);
        }
    }
    for (const auto& [key, votes] : by) {
        std::int64_t n1 = 0;
        for (const SiteVote* v : votes) {
            n1 += v->hap == 1 ? 1 : 0;
        }
        const std::int64_t n2 = static_cast<std::int64_t>(votes.size()) - n1;
        if (n1 == n2) {
            continue;
        }
        const int h = n1 > n2 ? 1 : 2;
        bool far = true;
        for (const SiteVote* v : votes) {
            if (v->hap == h && v->tid == read_tid && std::llabs(v->pos - read_start) < kFar) {
                far = false;
                break;
            }
        }
        out[key] = {h, far};
    }
}

bool contact_mode(const HaplotypeEvent& ev) {
    return ev.kind == EventKind::Breakend && ev.has_partner &&
           (ev.partner_chrom != ev.chrom || std::llabs(ev.partner_pos - ev.pos) > kContactMinDistance);
}

std::pair<std::int64_t, std::int64_t> contact_window(std::int64_t pos, char side) {
    return side == 'L' ? std::make_pair(std::max<std::int64_t>(0, pos - kContactWindow), pos + 1)
                       : std::make_pair(pos, pos + kContactWindow);
}

HaplotypeRow assess(const Shared& shared, const HaplotypeEvent& ev) {
    const HaplotypeOptions& opt = *shared.options;
    BamReader& bam = thread_bam_reader(opt.bam);
    const std::int32_t tid = bam.tid_of(ev.chrom);
    if (tid < 0) {
        throw std::runtime_error("'" + ev.chrom + "' is not a reference of " + opt.bam);
    }
    std::vector<Hit> hits;
    std::unordered_set<std::string> seen;
    BamRecord record;
    DecodedRead read;
    bam.fetch(tid, std::max<std::int64_t>(0, ev.pos - kFetchFlank), ev.pos + kFetchFlank);
    while (bam.read(record)) {
        if (!usable_read(record.flag(), record.mapq())) {
            continue;
        }
        std::string name = record.qname();
        if (seen.count(name) != 0) {
            continue;
        }
        read.decode(record);
        Call call;
        if (ev.kind == EventKind::Breakend) {
            call = classify_breakend(read, ev.pos, ev.side);
        } else if (ev.kind == EventKind::Indel) {
            call = classify_indel(read, ev.pos, ev.ref, ev.alt);
        } else {
            call = classify_snv(read, ev.pos, ev.alt);
        }
        if (call == Call::None) {
            continue;
        }
        seen.insert(std::move(name));
        Hit hit;
        hit.alt = call == Call::Alt;
        hit.record = record;
        hit.start = read.start;
        hit.tid = read.tid;
        read_votes(read, shared.sites[static_cast<std::size_t>(read.tid)], opt.min_bq, hit.own);
        hits.push_back(std::move(hit));
    }

    std::map<Key, Counts> alt_v;
    std::map<Key, Counts> ref_v;
    std::map<Key, std::int64_t> far_alt;
    std::int64_t n_alt = 0;
    std::int64_t n_ref = 0;
    std::map<Key, std::pair<int, bool>> votes;
    BamRecord mate_record;
    DecodedRead mate_read;
    std::vector<SiteVote> mate_votes;
    for (const Hit& hit : hits) {
        mate_votes.clear();
        const std::uint16_t flag = hit.record.flag();
        if ((flag & 0x1) != 0 && (flag & 0x8) == 0 && bam.mate(hit.record, mate_record)) {
            mate_read.decode(mate_record);
            if (mate_read.mapq >= kMinMapq && mate_read.tid >= 0) {
                read_votes(mate_read, shared.sites[static_cast<std::size_t>(mate_read.tid)], opt.min_bq, mate_votes);
            }
        }
        pair_vote(hit.own, mate_votes, hit.tid, hit.start, opt.far_only, tid, ev.pos, votes);
        if (hit.alt) {
            ++n_alt;
            for (const auto& [key, hv] : votes) {
                ++alt_v[key].h[static_cast<std::size_t>(hv.first)];
                if (hv.second) {
                    ++far_alt[key];
                }
            }
        } else {
            ++n_ref;
            for (const auto& [key, hv] : votes) {
                ++ref_v[key].h[static_cast<std::size_t>(hv.first)];
            }
        }
    }

    std::map<Key, Counts> ct_v;
    std::int64_t ct_pairs = 0;
    if (contact_mode(ev)) {
        const std::int32_t ptid = bam.tid_of(ev.partner_chrom);
        if (ptid < 0) {
            throw std::runtime_error("'" + ev.partner_chrom + "' is not a reference of " + opt.bam);
        }
        const auto [alo, ahi] = contact_window(ev.pos, ev.side);
        const auto [blo, bhi] = contact_window(ev.partner_pos, ev.partner_side);
        std::vector<SiteVote> own;
        std::map<std::int64_t, Counts> per;
        bam.fetch(tid, alo, ahi);
        while (bam.read(record)) {
            const std::uint16_t flag = record.flag();
            if (!usable_read(flag, record.mapq()) || (flag & 0x1) == 0 || (flag & 0x8) != 0 || record.pos() < alo) {
                continue;
            }
            if (record.mate_tid() != ptid || !(blo <= record.mate_pos() && record.mate_pos() < bhi)) {
                continue;
            }
            ++ct_pairs;
            read.decode(record);
            own.clear();
            read_votes(read, shared.sites[static_cast<std::size_t>(read.tid)], opt.min_bq, own);
            per.clear();
            for (const SiteVote& v : own) {
                ++per[v.ps].h[static_cast<std::size_t>(v.hap)];
            }
            for (const auto& [ps, c] : per) {
                if (c.h[1] != c.h[2]) {
                    ++ct_v[Key{tid, ps}].h[c.h[1] > c.h[2] ? 1 : 2];
                }
            }
        }
    }

    // The block of the event: on the event chromosome, spanning the position
    // first, then the one with the most votes (ties: the lowest phase set).
    std::set<Key> keys;
    for (const auto& entry : alt_v) {
        if (entry.first.first == tid) {
            keys.insert(entry.first);
        }
    }
    for (const auto& entry : ct_v) {
        if (entry.first.first == tid) {
            keys.insert(entry.first);
        }
    }
    std::vector<Key> pool;
    for (const Key& k : keys) {
        std::int64_t lo = 1;
        std::int64_t hi = 0;
        if (shared.phased->span(ev.chrom, k.second, lo, hi) && lo <= ev.pos && ev.pos <= hi) {
            pool.push_back(k);
        }
    }
    if (pool.empty()) {
        pool.assign(keys.begin(), keys.end());
    }

    HaplotypeRow row;
    row.id = ev.id;
    row.chrom = ev.chrom;
    row.pos = ev.pos + 1;
    row.kind = ev.kind == EventKind::Breakend ? "breakend" : ev.kind == EventKind::Indel ? "indel" : "snv";
    row.alt_reads = n_alt;
    row.ref_reads = n_ref;
    row.contact_pairs = ct_pairs;
    if (!pool.empty()) {
        const auto total = [&](const Key& k) {
            std::int64_t t = 0;
            const auto a = alt_v.find(k);
            if (a != alt_v.end()) {
                t += a->second.h[1] + a->second.h[2];
            }
            const auto c = ct_v.find(k);
            if (c != ct_v.end()) {
                t += c->second.h[1] + c->second.h[2];
            }
            return t;
        };
        Key best = pool.front();
        std::int64_t best_total = total(best);
        for (const Key& k : pool) {
            if (total(k) > best_total) {
                best = k;
                best_total = total(k);
            }
        }
        const Counts none;
        const auto get = [&](const std::map<Key, Counts>& m) -> const Counts& {
            const auto it = m.find(best);
            return it == m.end() ? none : it->second;
        };
        const Counts& a = get(alt_v);
        const Counts& c = get(ct_v);
        const Counts& r = get(ref_v);
        const std::int64_t n1 = a.h[1] + c.h[1];
        const std::int64_t n2 = a.h[2] + c.h[2];
        row.hap = n1 > n2 ? "1" : n2 > n1 ? "2" : "NA";
        if (row.hap != "NA" && r.h[1] + r.h[2] != 0) {
            // The prototype's expression: "yes" if (r2 > r1) == (hap == 1), else "no" if r1 != r2.
            if ((r.h[2] > r.h[1]) == (row.hap == "1")) {
                row.ref_consistent = "yes";
            } else if (r.h[1] != r.h[2]) {
                row.ref_consistent = "no";
            }
        }
        row.block = best.second;
        row.alt_h1 = a.h[1];
        row.alt_h2 = a.h[2];
        const auto far = far_alt.find(best);
        row.alt_far = far == far_alt.end() ? 0 : far->second;
        row.ref_h1 = r.h[1];
        row.ref_h2 = r.h[2];
        row.ct_h1 = c.h[1];
        row.ct_h2 = c.h[2];
        char buf[64];
        std::snprintf(buf, sizeof buf, "%.3g", stats::binom_test_half(n1, n1 + n2));
        row.p = buf;
    }
    return row;
}

std::vector<std::string> split_tab(const std::string& line) {
    std::vector<std::string> f;
    std::size_t start = 0;
    for (;;) {
        const std::size_t at = line.find('\t', start);
        if (at == std::string::npos) {
            f.push_back(line.substr(start));
            return f;
        }
        f.push_back(line.substr(start, at - start));
        start = at + 1;
    }
}

std::int64_t to_int(const std::string& text, const std::string& path) {
    try {
        std::size_t used = 0;
        const std::int64_t v = std::stoll(text, &used);
        if (used != text.size()) {
            throw std::invalid_argument("trailing");
        }
        return v;
    } catch (const std::exception&) {
        throw std::runtime_error("not an integer: '" + text + "' in " + path);
    }
}

}  // namespace

std::vector<HaplotypeEvent> junction_events(const std::string& path, std::int32_t min_support, std::int32_t top,
                                            const RegionSet* regions, std::int32_t lowered_support) {
    std::vector<HaplotypeEvent> events;
    text::LineReader lines(path);
    std::string line;
    std::int64_t n = 0;
    while (lines.next(line)) {
        if (line.empty() || line[0] == '#' || line.rfind("chrom1", 0) == 0) {
            continue;
        }
        const std::vector<std::string> f = split_tab(line);
        if (f.size() < 8) {
            throw std::runtime_error("junction table '" + path + "': a line has fewer than 8 columns");
        }
        std::int32_t threshold = min_support;
        if (regions != nullptr && lowered_support > 0 &&
            (regions->contains(f[0], to_int(f[1], path)) || regions->contains(f[3], to_int(f[4], path)))) {
            threshold = std::min(threshold, lowered_support);
        }
        if (to_int(f[7], path) < threshold) {
            continue;
        }
        ++n;
        if (top > 0 && n > top) {
            break;
        }
        const std::string jid = "J" + std::to_string(n) + ":" + f[6] + ":" + f[0] + ":" + f[1] + f[2] + "-" + f[3] +
                                ":" + f[4] + f[5];
        HaplotypeEvent a;
        a.id = jid + "/1";
        a.chrom = f[0];
        a.pos = to_int(f[1], path);
        a.kind = EventKind::Breakend;
        a.side = f[2].empty() ? 'L' : f[2][0];
        a.has_partner = true;
        a.partner_chrom = f[3];
        a.partner_pos = to_int(f[4], path);
        a.partner_side = f[5].empty() ? 'L' : f[5][0];
        HaplotypeEvent b;
        b.id = jid + "/2";
        b.chrom = f[3];
        b.pos = a.partner_pos;
        b.kind = EventKind::Breakend;
        b.side = a.partner_side;
        b.has_partner = true;
        b.partner_chrom = a.chrom;
        b.partner_pos = a.pos;
        b.partner_side = a.side;
        events.push_back(std::move(a));
        events.push_back(std::move(b));
    }
    return events;
}

std::vector<HaplotypeEvent> vcf_events(const std::string& path) {
    std::vector<HaplotypeEvent> events;
    VcfReader reader(path);
    VcfRecord record;
    while (reader.read(record)) {
        if (record.alts.empty()) {
            continue;
        }
        HaplotypeEvent ev;
        ev.chrom = record.chrom;
        ev.pos = record.pos - 1;
        ev.ref = record.ref;
        ev.alt = record.alts[0];
        ev.kind = (ev.ref.size() == 1 && ev.alt.size() == 1) ? EventKind::Snv : EventKind::Indel;
        ev.id = record.id.empty()
                    ? record.chrom + ":" + std::to_string(record.pos) + ":" + ev.ref.substr(0, 10) + ">" + ev.alt.substr(0, 10)
                    : record.id;
        events.push_back(std::move(ev));
    }
    return events;
}

HaplotypeResult assign_haplotypes(const HaplotypeOptions& options) {
    PhasedSites phased = PhasedSites::load(options.phased_vcf);
    std::vector<std::string> references;
    SelectedResources selected;
    {
        BamReader header(options.bam);
        header.load_index();
        references = header.references();
        const SelectionRequest& wanted = options.selection;
        if (!wanted.region_files.empty() || !wanted.problem_files.empty() || !wanted.resources.empty() ||
            !wanted.species.empty()) {
            selected = select_resources(wanted, header.references(), header.lengths());
        }
    }
    if (options.region_min_support > 0 && !selected.has_regions) {
        throw std::runtime_error("--regionMinSupport needs intervals (--regionsFile or a region resource)");
    }
    if (!selected.sequences.empty() || !selected.classification.empty()) {
        throw std::runtime_error("hicStructuralVariantHaplotype takes region resources only; a sequence resource was given");
    }
    std::vector<HaplotypeEvent> events;
    if (!options.junctions.empty()) {
        events = junction_events(options.junctions, options.min_support, options.top,
                                 selected.has_regions ? &selected.regions : nullptr, options.region_min_support);
    }
    if (!options.events_vcf.empty()) {
        std::vector<HaplotypeEvent> more = vcf_events(options.events_vcf);
        events.insert(events.end(), std::make_move_iterator(more.begin()), std::make_move_iterator(more.end()));
    }
    std::size_t skipped_outside = 0;
    if (selected.has_regions || selected.has_problem) {
        const auto hit = [](const RegionSet& set, const HaplotypeEvent& ev) {
            return set.contains(ev.chrom, ev.pos) || (ev.has_partner && set.contains(ev.partner_chrom, ev.partner_pos));
        };
        std::vector<HaplotypeEvent> kept;
        for (HaplotypeEvent& ev : events) {
            ev.in_region = selected.has_regions && hit(selected.regions, ev);
            ev.in_problem = selected.has_problem && hit(selected.problem, ev);
            if (selected.has_regions && options.regions_mode != "relax" && !ev.in_region) {
                ++skipped_outside;
                continue;
            }
            kept.push_back(std::move(ev));
        }
        events = std::move(kept);
    }
    if (options.holdout) {
        for (const HaplotypeEvent& ev : events) {
            phased.erase(ev.chrom, ev.pos);
        }
    }
    Shared shared;
    shared.options = &options;
    shared.phased = &phased;
    shared.references = std::move(references);
    shared.sites = phased.by_tid(shared.references);

    HaplotypeResult result;
    result.min_votes = options.min_votes;
    result.skipped_genotypes = phased.skipped();
    result.region_column = selected.has_regions;
    result.problem_column = selected.has_problem;
    result.skipped_outside = skipped_outside;
    result.messages = selected.messages;
    result.rows.resize(events.size());
    parallel_for(events.size(), std::max(1U, options.threads), [&](std::size_t i) {
        result.rows[i] = assess(shared, events[i]);
        result.rows[i].in_region = events[i].in_region;
        result.rows[i].in_problem = events[i].in_problem;
    });
    release_thread_bam_reader();
    return result;
}

std::string format_haplotype_table(const HaplotypeResult& result) {
    std::string out =
        "id\tchrom\tpos\tkind\talt_reads\tref_reads\tblock\talt_h1\talt_h2\talt_far\tp\thap\tref_h1\tref_h2\t"
        "ref_consistent\tcontact_pairs\tct_h1\tct_h2";
    if (result.region_column) {
        out += "\tin_region";
    }
    if (result.problem_column) {
        out += "\tin_problem_region";
    }
    out += '\n';
    const auto block_text = [](const HaplotypeRow& r) { return r.block ? std::to_string(*r.block) : std::string("NA"); };
    for (const HaplotypeRow& r : result.rows) {
        out += r.id + '\t' + r.chrom + '\t' + std::to_string(r.pos) + '\t' + r.kind + '\t' + std::to_string(r.alt_reads) +
               '\t' + std::to_string(r.ref_reads) + '\t' + block_text(r) + '\t' + std::to_string(r.alt_h1) + '\t' +
               std::to_string(r.alt_h2) + '\t' + std::to_string(r.alt_far) + '\t' + r.p + '\t' + r.hap + '\t' +
               std::to_string(r.ref_h1) + '\t' + std::to_string(r.ref_h2) + '\t' + r.ref_consistent + '\t' +
               std::to_string(r.contact_pairs) + '\t' + std::to_string(r.ct_h1) + '\t' + std::to_string(r.ct_h2);
        if (result.region_column) {
            out += r.in_region ? "\t1" : "\t0";
        }
        if (result.problem_column) {
            out += r.in_problem ? "\t1" : "\t0";
        }
        out += '\n';
    }
    out += "\n#cis/trans\tevent1\tevent2\tblock\trelation\n";
    std::vector<const HaplotypeRow*> ok;
    for (const HaplotypeRow& r : result.rows) {
        if (r.hap != "NA" && r.alt_h1 + r.alt_h2 + r.ct_h1 + r.ct_h2 >= result.min_votes) {
            ok.push_back(&r);
        }
    }
    const auto stem = [](const std::string& id) { return id.substr(0, id.find('/')); };
    for (std::size_t i = 0; i < ok.size(); ++i) {
        const std::string xs = stem(ok[i]->id);
        for (std::size_t j = i + 1; j < ok.size(); ++j) {
            const HaplotypeRow& x = *ok[i];
            const HaplotypeRow& y = *ok[j];
            if (x.chrom == y.chrom && x.block == y.block && xs != stem(y.id)) {
                out += "#pair\t" + x.id + '\t' + y.id + '\t' + block_text(x) + '\t' + (x.hap == y.hap ? "cis" : "trans") + '\n';
            }
        }
    }
    return out;
}

}  // namespace hicx::sv
