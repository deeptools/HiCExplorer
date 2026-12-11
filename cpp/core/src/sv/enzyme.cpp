#include "hicx/sv/enzyme.hpp"

#include <algorithm>
#include <stdexcept>

namespace hicx::sv {
namespace {

const std::vector<Enzyme>& table() {
    // Arima: the restriction sites GATC and GANTC (HinfI) are filled in and
    // ligated, so the four ligation products are GATCGATC, GANTGATC, GANTANTC
    // and GATCANTC. MboI and DpnII cut GATC and leave the same ends. NlaIII
    // cuts CATG. HindIII ligation after fill-in is AAGCTAGCTT.
    // arima4 (four-enzyme cocktail, e.g. HPRC HG002 HiC_2): ^GATC, G^ANTC,
    // C^TNAG, T^TAA. Left ends after fill-in GATC, GANT, CTNA, TTA joined to
    // right ends GATC, ANTC, TNAG, TAA give 16 ligation products.
    static const std::vector<Enzyme> enzymes = {
        {"arima", {"GATCGATC", "GA.TGATC", "GA.TA.TC", "GATCA.TC"}, {"GATC", "GA.TC"}},
        {"arima4", {"GATCGATC", "GATCA.TC", "GATCT.AG", "GATCTAA", "GA.TGATC", "GA.TA.TC", "GA.TT.AG", "GA.TTAA", "CT.AGATC", "CT.AA.TC", "CT.AT.AG", "CT.ATAA", "TTAGATC", "TTAA.TC", "TTAT.AG", "TTATAA"},
         {"GATC", "GA.TC", "CT.AG", "TTAA"}},
        {"mboi", {"GATCGATC"}, {"GATC"}},
        {"dpnii", {"GATCGATC"}, {"GATC"}},
        {"nlaiii", {"CATGCATG"}, {"CATG"}},
        {"hindiii", {"AAGCTAGCTT"}, {"AAGCTT"}},
        {"none", {}, {}},
    };
    return enzymes;
}

}  // namespace

const std::vector<std::string>& enzyme_names() {
    static const std::vector<std::string> names = [] {
        std::vector<std::string> out;
        for (const Enzyme& e : table()) {
            out.push_back(e.name);
        }
        return out;
    }();
    return names;
}

const Enzyme& enzyme_by_name(const std::string& name) {
    for (const Enzyme& e : table()) {
        if (e.name == name) {
            return e;
        }
    }
    throw std::runtime_error("unknown enzyme '" + name + "'");
}

bool contains_motif(std::string_view text, const std::vector<std::string>& patterns) {
    for (const std::string& pattern : patterns) {
        if (pattern.size() > text.size()) {
            continue;
        }
        const std::size_t last = text.size() - pattern.size();
        for (std::size_t i = 0; i <= last; ++i) {
            bool match = true;
            for (std::size_t k = 0; k < pattern.size(); ++k) {
                if (pattern[k] != '.' && pattern[k] != text[i + k]) {
                    match = false;
                    break;
                }
            }
            if (match) {
                return true;
            }
        }
    }
    return false;
}

std::string_view motif_window(std::string_view seq, std::int64_t cut) {
    const std::int64_t begin = std::max<std::int64_t>(0, cut - kMotifWindow);
    const std::int64_t end = std::min<std::int64_t>(static_cast<std::int64_t>(seq.size()), cut + kMotifWindow);
    if (begin >= end) {
        return {};
    }
    return seq.substr(static_cast<std::size_t>(begin), static_cast<std::size_t>(end - begin));
}

bool has_ligation_motif(const Enzyme& enzyme, std::string_view seq, std::int64_t cut) {
    return !enzyme.ligation.empty() && contains_motif(motif_window(seq, cut), enzyme.ligation);
}

bool is_fill_in_rotation(std::string_view text) {
    if (text.size() != 4) {
        return false;
    }
    static const std::vector<std::string> kPatterns = {"GATC", "ATCG", "TCGA", "CGAT", "GA.T", "A.TC"};
    for (const std::string& pattern : kPatterns) {
        bool match = true;
        for (std::size_t k = 0; k < 4; ++k) {
            if (pattern[k] != '.' && pattern[k] != text[k]) {
                match = false;
                break;
            }
        }
        if (match) {
            return true;
        }
    }
    return false;
}

}  // namespace hicx::sv
