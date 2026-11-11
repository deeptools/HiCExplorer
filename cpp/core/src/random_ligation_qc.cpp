// The random-ligation QC panel; see hicx/random_ligation_qc.hpp.

#include "hicx/random_ligation_qc.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <sstream>
#include <string>
#include <vector>

namespace hicx::random_ligation {

namespace {

bool finite(double x) { return std::isfinite(x); }

std::string format(const char* pattern, double value) {
    char buffer[64];
    std::snprintf(buffer, sizeof(buffer), pattern, value);
    return buffer;
}

std::string percent(double value) { return finite(value) ? format("%.1f%%", value) : "NA"; }

std::string count_text(double value) {
    if (!finite(value)) {
        return "NA";
    }
    if (value >= 1e6) {
        return format("%.2fM", value / 1e6);
    }
    if (value >= 1e3) {
        return format("%.1fk", value / 1e3);
    }
    return format("%.0f", value);
}

int rank(QcStatus status) {
    switch (status) {
        case QcStatus::Pass:
            return 1;
        case QcStatus::Warn:
            return 2;
        case QcStatus::Fail:
            return 3;
        case QcStatus::NotAssessed:
            break;
    }
    return 0;
}

}  // namespace

const char* status_name(QcStatus status) {
    switch (status) {
        case QcStatus::Pass:
            return "pass";
        case QcStatus::Warn:
            return "warn";
        case QcStatus::Fail:
            return "fail";
        case QcStatus::NotAssessed:
            break;
    }
    return "n/a";
}

// Survey of public libraries (GEO / ENA, human hg19 and mouse mm10), first
// 10M read pairs per library, minibwa, hicBuildMatrixMicroC with MAPQ >= 30,
// libraries with >= 50% mappable pairs and >= 2M contacts, without capture or
// targeted libraries, mitotic samples or samples depleted of cohesin, CTCF or
// condensin. Protocol classes from the library and study descriptions.
// Final survey of 2026-11-11 (5,033 libraries, 1,241 studies).
const std::vector<ProtocolReference>& protocol_references() {
    static const std::vector<ProtocolReference> references = {
        {"any", "all protocols", 5033, 1241, 21.9, 31.0, 44.5, 12.2, 23.3, 32.6, 0.194},
        {"arima", "Arima kit", 922, 251, 17.9, 24.3, 33.0, 17.6, 27.5, 26.9, 0.157},
        {"microc", "Micro-C (MNase)", 638, 143, 21.3, 27.6, 36.7, 15.5, 35.5, 29.9, 0.212},
        {"omnic", "Omni-C (DNase, Dovetail)", 103, 30, 26.3, 33.3, 39.4, 19.4, 26.9, 29.8, 0.242},
        {"hic_4cutter", "Hi-C, 4-cutter (MboI, DpnII, ...)", 1542, 375, 22.9, 31.0, 42.7, 11.7,
         19.5, 33.9, 0.200},
        {"hic_6cutter", "Hi-C, 6-cutter (HindIII, NcoI)", 397, 88, 26.9, 48.7, 61.4, 8.2, 17.7,
         32.6, 0.241},
        {"dnase_hic", "DNase Hi-C", 180, 46, 28.3, 37.1, 46.8, 11.8, 23.4, 32.8, 0.257},
    };
    return references;
}

const ProtocolReference* find_protocol(const std::string& name) {
    for (const ProtocolReference& reference : protocol_references()) {
        if (reference.name == name) {
            return &reference;
        }
    }
    return nullptr;
}

std::string protocol_names() {
    std::string names;
    for (const ProtocolReference& reference : protocol_references()) {
        names += (names.empty() ? "" : ", ") + reference.name;
    }
    return names;
}

double random_trans_probability(const std::vector<double>& sizes) {
    double total = 0.0;
    for (const double size : sizes) {
        total += size;
    }
    if (!(total > 0)) {
        return kQcNaN;
    }
    double same = 0.0;
    for (const double size : sizes) {
        same += (size / total) * (size / total);
    }
    return 1.0 - same;
}

QcPanel assess(const QcInput& in, const ProtocolReference& ref, const QcThresholds& t) {
    QcPanel panel;
    panel.protocol = ref.name;
    const std::string group = " (" + ref.label + ", " + std::to_string(ref.libraries) + " libraries)";

    // trans share
    const double trans_pct = in.contacts > 0 ? 100.0 * in.trans / in.contacts : kQcNaN;
    {
        QcItem item{"trans_pct", "Inter-chromosomal contacts", trans_pct, percent(trans_pct),
                    "median " + percent(ref.trans_p50) + ", 90th percentile " +
                        percent(ref.trans_p90) + group,
                    QcStatus::NotAssessed};
        if (finite(trans_pct)) {
            item.status = trans_pct > ref.trans_p90 ? QcStatus::Warn : QcStatus::Pass;
        }
        panel.items.push_back(item);
    }

    // phi or its upper bound
    const auto phi_status = [&t](double phi) {
        return phi >= t.phi_fail ? QcStatus::Fail
                                 : (phi >= t.phi_warn ? QcStatus::Warn : QcStatus::Pass);
    };
    const std::string phi_reference = "warn at " + format("%.2f", t.phi_warn) + ", fail at " +
                                      format("%.2f", t.phi_fail) + "; median " +
                                      format("%.3f", ref.phi_p50) + group;
    if (finite(in.phi)) {
        panel.items.push_back({"phi", "Random-ligation fraction (phi)", in.phi,
                               format("%.3f", in.phi), phi_reference, phi_status(in.phi)});
        if (finite(in.contacts) && in.contacts < t.phi_min_contacts) {
            panel.notes.push_back("phi is estimated from " + count_text(in.contacts) +
                                  " contacts; below " + count_text(t.phi_min_contacts) +
                                  " contacts the estimate is biased upward.");
        }
        const double effective = finite(in.contacts) ? (1.0 - in.phi) * in.contacts : kQcNaN;
        panel.items.push_back({"effective_contacts", "Effective contacts (1 - phi) x contacts",
                               effective, count_text(effective),
                               "contacts that carry structure", QcStatus::NotAssessed});
    }
    if (finite(in.phi_cap)) {
        QcItem item{"phi_upper_bound", "Upper bound of phi (trans share / q)", in.phi_cap,
                    format("%.3f", in.phi_cap), "", QcStatus::NotAssessed};
        if (!finite(in.phi)) {
            // Without an estimate, a bound below the warning level is a pass;
            // a higher bound says nothing.
            if (in.phi_cap < t.phi_warn) {
                item.status = QcStatus::Pass;
                item.reference = "below the warning level " + format("%.2f", t.phi_warn);
            } else {
                item.reference = "phi itself needs the matrix (hicMatrixQC)";
            }
        } else {
            item.reference = "phi if all trans contacts were random";
        }
        panel.items.push_back(item);
    }

    // short-range share of cis
    const double cis = in.cis_short + in.cis_long;
    const double short_pct = cis > 0 ? 100.0 * in.cis_short / cis : kQcNaN;
    {
        QcItem item{"short_of_cis_pct", "Short-range share of cis contacts (< " +
                                            count_text(static_cast<double>(in.short_range_cutoff)) + " bp)",
                    short_pct, percent(short_pct), "", QcStatus::NotAssessed};
        if (in.exact_distances && in.short_range_cutoff == 20000) {
            item.reference = "10th percentile " + percent(ref.short_of_cis_p10) + ", median " +
                             percent(ref.short_of_cis_p50) + group;
            if (finite(short_pct)) {
                item.status = short_pct < ref.short_of_cis_p10 ? QcStatus::Warn : QcStatus::Pass;
            }
        } else {
            item.reference = in.exact_distances
                                 ? "the survey reference uses 20 kb"
                                 : "distances between bin starts; compared only with read-level QC";
        }
        panel.items.push_back(item);
    }

    // read orientation
    double oriented = 0.0;
    for (const double n : in.orientation) {
        oriented += n;
    }
    if (finite(oriented) && oriented > 0) {
        const double outward = 100.0 * in.orientation[1] / oriented;
        panel.items.push_back({"outward_pct", "Outward read pairs of cis", outward, percent(outward),
                               "warn above " + percent(t.outward_warn) + "; 90th percentile " +
                                   percent(ref.outward_p90) + group,
                               outward > t.outward_warn ? QcStatus::Warn : QcStatus::Pass});
        double deviation = 0.0;
        for (const double n : in.orientation) {
            deviation += std::fabs(100.0 * n / oriented - 25.0);
        }
        deviation /= 2.0;
        panel.items.push_back({"orientation_deviation_pct", "Deviation from equal orientations",
                               deviation, percent(deviation),
                               "share of pairs to move for 25% each", QcStatus::NotAssessed});
    }

    for (const QcItem& item : panel.items) {
        if (rank(item.status) > rank(panel.overall)) {
            panel.overall = item.status;
        }
    }
    return panel;
}

QcInput qc_input_from_log(const std::string& qc_log) {
    QcInput in;
    in.exact_distances = true;
    std::istringstream lines(qc_log);
    std::string line;
    const auto count_of = [](const std::string& text) {
        const std::size_t tab = text.find('\t');
        if (tab == std::string::npos) {
            return kQcNaN;
        }
        try {
            return std::stod(text.substr(tab + 1));
        } catch (const std::exception&) {
            return kQcNaN;
        }
    };
    const auto starts = [](const std::string& text, const char* prefix) {
        return text.rfind(prefix, 0) == 0;
    };
    while (std::getline(lines, line)) {
        if (starts(line, "inter chromosomal\t")) {
            in.trans = count_of(line);
        } else if (starts(line, "Intra short range (< ")) {
            in.cis_short = count_of(line);
            // "Intra short range (< 20kb)": hicBuildMatrix writes the cut-off
            // in kb.
            const std::size_t from = std::string("Intra short range (< ").size();
            const std::size_t kb = line.find("kb)", from);
            if (kb != std::string::npos) {
                try {
                    in.short_range_cutoff =
                        static_cast<std::int64_t>(std::stod(line.substr(from, kb - from)) * 1000.0);
                } catch (const std::exception&) {
                }
            }
        } else if (starts(line, "Intra long range (>= ")) {
            in.cis_long = count_of(line);
        } else if (starts(line, "Read pair type: inward pairs\t")) {
            in.orientation[0] = count_of(line);
        } else if (starts(line, "Read pair type: outward pairs\t")) {
            in.orientation[1] = count_of(line);
        } else if (starts(line, "Read pair type: left pairs\t")) {
            in.orientation[2] = count_of(line);
        } else if (starts(line, "Read pair type: right pairs\t")) {
            in.orientation[3] = count_of(line);
        }
    }
    in.contacts = in.trans + in.cis_short + in.cis_long;
    return in;
}

std::string panel_table(const QcPanel& panel) {
    std::string out = "metric\tvalue\tstatus\treference\n";
    const auto value_text = [](double v) {
        if (!finite(v)) {
            return std::string("NA");
        }
        char buffer[64];
        std::snprintf(buffer, sizeof(buffer), "%.6g", v);
        return std::string(buffer);
    };
    out += "protocol\t" + panel.protocol + "\t\t\n";
    for (const QcItem& item : panel.items) {
        out += item.key + "\t" + value_text(item.value) + "\t" + status_name(item.status) + "\t" +
               item.reference + "\n";
    }
    out += std::string("overall\t\t") + status_name(panel.overall) + "\t\n";
    for (const std::string& note : panel.notes) {
        out += "note\t\t\t" + note + "\n";
    }
    return out;
}

}  // namespace hicx::random_ligation
