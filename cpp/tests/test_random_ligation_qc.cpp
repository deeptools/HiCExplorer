// Unit tests for hicx/random_ligation_qc.hpp, the panel of hicMatrixQC and
// hicQuickQC.

#include <cmath>
#include <string>

#include <doctest/doctest.h>

#include "hicx/random_ligation_qc.hpp"

namespace rl = hicx::random_ligation;

namespace {

const rl::QcItem* item(const rl::QcPanel& panel, const std::string& key) {
    for (const rl::QcItem& i : panel.items) {
        if (i.key == key) {
            return &i;
        }
    }
    return nullptr;
}

rl::QcInput clean_library() {
    rl::QcInput in;
    in.contacts = 1e7;
    in.trans = 1.2e6;      // 12%
    in.cis_short = 2.6e6;  // 29.5% of cis
    in.cis_long = 6.2e6;
    in.exact_distances = true;
    in.orientation = {2.2e6, 2.2e6, 2.2e6, 2.2e6};
    in.phi = 0.11;
    return in;
}

}  // namespace

TEST_CASE("protocol references: any first, names unique, percentiles ordered") {
    const auto& refs = rl::protocol_references();
    REQUIRE(!refs.empty());
    CHECK(refs.front().name == "any");
    for (const auto& r : refs) {
        CHECK(rl::find_protocol(r.name) == &r);
        CHECK(r.trans_p50 <= r.trans_p75);
        CHECK(r.trans_p75 <= r.trans_p90);
        CHECK(r.short_of_cis_p10 <= r.short_of_cis_p50);
        CHECK(r.libraries > 0);
    }
    CHECK(rl::find_protocol("no such protocol") == nullptr);
    CHECK(rl::protocol_names().find("microc") != std::string::npos);
}

TEST_CASE("a clean library passes every assessed item") {
    const rl::QcPanel panel = rl::assess(clean_library(), *rl::find_protocol("any"), {});
    CHECK(panel.overall == rl::QcStatus::Pass);
    REQUIRE(item(panel, "trans_pct") != nullptr);
    CHECK(item(panel, "trans_pct")->value == doctest::Approx(12.0));
    CHECK(item(panel, "effective_contacts")->value == doctest::Approx(0.89e7));
    CHECK(item(panel, "outward_pct")->value == doctest::Approx(25.0));
    CHECK(item(panel, "orientation_deviation_pct")->value == doctest::Approx(0.0));
    CHECK(panel.notes.empty());
}

TEST_CASE("phi thresholds: warn at 0.3, fail at 0.5") {
    rl::QcInput in = clean_library();
    in.phi = 0.35;
    CHECK(rl::assess(in, *rl::find_protocol("any"), {}).overall == rl::QcStatus::Warn);
    in.phi = 0.55;
    const rl::QcPanel panel = rl::assess(in, *rl::find_protocol("any"), {});
    CHECK(panel.overall == rl::QcStatus::Fail);
    CHECK(item(panel, "phi")->status == rl::QcStatus::Fail);
}

TEST_CASE("trans share above the 90th percentile of the protocol warns") {
    rl::QcInput in = clean_library();
    in.trans = 3.4e6;  // 34%: above Arima's 90th percentile, below that of any protocol
    CHECK(item(rl::assess(in, *rl::find_protocol("arima"), {}), "trans_pct")->status ==
          rl::QcStatus::Warn);
    CHECK(item(rl::assess(in, *rl::find_protocol("any"), {}), "trans_pct")->status ==
          rl::QcStatus::Pass);
}

TEST_CASE("short-range share is compared only for read-level distances at 20 kb") {
    rl::QcInput in = clean_library();
    in.cis_short = 0.5e6;  // 7.5% of cis
    const auto exact = rl::assess(in, *rl::find_protocol("any"), {});
    CHECK(item(exact, "short_of_cis_pct")->status == rl::QcStatus::Warn);
    in.exact_distances = false;
    CHECK(item(rl::assess(in, *rl::find_protocol("any"), {}), "short_of_cis_pct")->status ==
          rl::QcStatus::NotAssessed);
    in.exact_distances = true;
    in.short_range_cutoff = 10000;
    CHECK(item(rl::assess(in, *rl::find_protocol("any"), {}), "short_of_cis_pct")->status ==
          rl::QcStatus::NotAssessed);
}

TEST_CASE("outward excess warns; the deviation from equal orientations is reported") {
    rl::QcInput in = clean_library();
    in.orientation = {1e6, 5e6, 2e6, 2e6};
    const rl::QcPanel panel = rl::assess(in, *rl::find_protocol("any"), {});
    CHECK(item(panel, "outward_pct")->value == doctest::Approx(50.0));
    CHECK(item(panel, "outward_pct")->status == rl::QcStatus::Warn);
    CHECK(item(panel, "orientation_deviation_pct")->value == doctest::Approx(25.0));
}

TEST_CASE("without phi: the upper bound passes only below the warning level") {
    rl::QcInput in = clean_library();
    in.phi = rl::kQcNaN;
    in.phi_cap = 0.2;
    rl::QcPanel panel = rl::assess(in, *rl::find_protocol("any"), {});
    CHECK(item(panel, "phi") == nullptr);
    CHECK(item(panel, "effective_contacts") == nullptr);
    CHECK(item(panel, "phi_upper_bound")->status == rl::QcStatus::Pass);
    in.phi_cap = 0.6;
    panel = rl::assess(in, *rl::find_protocol("any"), {});
    CHECK(item(panel, "phi_upper_bound")->status == rl::QcStatus::NotAssessed);
    CHECK(panel.overall == rl::QcStatus::Pass);
}

TEST_CASE("a shallow library gets a note on the phi estimate") {
    rl::QcInput in = clean_library();
    in.contacts = 1e6;
    in.trans = 1.2e5;
    in.cis_short = 2.6e5;
    in.cis_long = 6.2e5;
    const rl::QcPanel panel = rl::assess(in, *rl::find_protocol("any"), {});
    REQUIRE(panel.notes.size() == 1);
    CHECK(panel.notes.front().find("biased upward") != std::string::npos);
}

TEST_CASE("random trans probability and the panel table") {
    CHECK(rl::random_trans_probability({1, 1}) == doctest::Approx(0.5));
    CHECK(rl::random_trans_probability({1, 1, 1, 1}) == doctest::Approx(0.75));
    CHECK(std::isnan(rl::random_trans_probability({})));
    const std::string table = rl::panel_table(rl::assess(clean_library(), *rl::find_protocol("any"), {}));
    CHECK(table.rfind("metric\tvalue\tstatus\treference\n", 0) == 0);
    CHECK(table.find("\nphi\t0.11\tpass\t") != std::string::npos);
    CHECK(table.find("\noverall\t\tpass\t\n") != std::string::npos);
}

TEST_CASE("the panel input from a QC.log") {
    const std::string log =
        "File\tm.mcool\t\t\n"
        "#\tcount\t(percentage w.r.t. total valid pairs used)\n"
        "inter chromosomal\t824791\t(15.08)\n"
        "Intra short range (< 20kb)\t1280765\t(23.42)\n"
        "Intra long range (>= 20kb)\t3362518\t(61.49)\n"
        "Read pair type: inward pairs\t1027540\t(18.79)\n"
        "Read pair type: outward pairs\t1492817\t(27.30)\n"
        "Read pair type: left pairs\t1061455\t(19.41)\n"
        "Read pair type: right pairs\t1061471\t(19.41)\n";
    const rl::QcInput in = rl::qc_input_from_log(log);
    CHECK(in.trans == 824791);
    CHECK(in.cis_short == 1280765);
    CHECK(in.cis_long == 3362518);
    CHECK(in.contacts == 824791 + 1280765 + 3362518);
    CHECK(in.short_range_cutoff == 20000);
    CHECK(in.exact_distances);
    CHECK(in.orientation[1] == 1492817);
    const rl::QcPanel panel = rl::assess(in, *rl::find_protocol("any"), {});
    CHECK(item(panel, "trans_pct")->value == doctest::Approx(15.084).epsilon(1e-4));
    CHECK(item(panel, "outward_pct")->value == doctest::Approx(32.15).epsilon(1e-3));
    const rl::QcInput empty = rl::qc_input_from_log("nothing\n");
    CHECK(std::isnan(empty.contacts));
}
