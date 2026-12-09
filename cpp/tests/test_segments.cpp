// Unit tests of the duplicated or inserted segments of hicAllocateMultimappers (hicx/sv/segments.hpp).

#include <doctest/doctest.h>

#include <string>
#include <vector>

#include "hicx/sv/segments.hpp"

using namespace hicx;
using namespace hicx::sv;

namespace {

// chr0 holds the segment [1000, 1200) and two copies: forward before 5000, reverse before 3000 (both on chr0), and a
// reverse copy on chr1 before 700.
SegmentTable make_table() {
    SegmentTable table;
    DuplicatedSegment s;
    s.name = "S";
    s.tid = 0;
    s.start = 1000;
    s.end = 1200;
    SegmentCopy original;
    original.original = true;
    original.tid = 0;
    s.copies.push_back(original);
    SegmentCopy a;
    a.tid = 0;
    a.cut = 5000;
    SegmentCopy b;
    b.tid = 0;
    b.cut = 3000;
    b.reverse = true;
    SegmentCopy c;
    c.tid = 1;
    c.cut = 700;
    c.reverse = true;
    s.copies.push_back(a);
    s.copies.push_back(b);
    s.copies.push_back(c);
    table.segments.push_back(s);
    return table;
}

}  // namespace

TEST_CASE("segments: the derivative frame shifts positions behind the inserted copies") {
    const SegmentTable table = make_table();
    const DerivativeFrame frame(table);
    CHECK(frame.shift(0, 999) == 0);
    CHECK(frame.shift(0, 2999) == 0);
    CHECK(frame.shift(0, 3000) == 200);
    CHECK(frame.shift(0, 4999) == 200);
    CHECK(frame.shift(0, 5000) == 400);
    CHECK(frame.shift(1, 699) == 0);
    CHECK(frame.shift(1, 700) == 200);
    CHECK(frame.shift(2, 1'000'000) == 0);
    CHECK(frame.site_shift(0, 1) == 200);   // the copy at 5000 follows the copy at 3000
    CHECK(frame.site_shift(0, 2) == 0);
    CHECK(frame.site_shift(0, 0) == 0);
}

TEST_CASE("segments: positions of the copies and the distance to a partner") {
    const SegmentTable table = make_table();
    const DerivativeFrame frame(table);
    std::int32_t tid = -1;
    // original locus: no copy before it
    CHECK(frame.place(0, 0, 1100, &tid) == 1100);
    CHECK(tid == 0);
    // forward copy at 5000, behind the reverse copy at 3000: starts at 5000 + 200; offset of 1100 is 100
    CHECK(frame.place(0, 1, 1100, &tid) == 5300);
    CHECK(tid == 0);
    // reverse copy at 3000: position 1100 is 99 bases from the end (1199)
    CHECK(frame.place(0, 2, 1100, &tid) == 3000 + 99);
    // reverse copy on chr1 at 700
    CHECK(frame.place(0, 3, 1199, &tid) == 700);
    CHECK(tid == 1);
    // a partner at 2900 (reference), left of both: derivative distance to the reverse copy at 3000 is 3099 - 2900
    CHECK(frame.distance(0, 2, 1100, 0, 2900) == 199);
    // a partner at 5100 lies behind both insertions (+400): 5500; the forward copy sits at 5300
    CHECK(frame.distance(0, 1, 1100, 0, 5100) == 200);
    // the original locus: the partner at 5100 is 400 bases further on the derivative chromosome
    CHECK(frame.distance(0, 0, 1100, 0, 5100) == 4000 + 400);
    // different chromosomes
    CHECK(frame.distance(0, 3, 1100, 0, 5100) == -1);
    // interval of a mate in the reverse copy: leftmost derivative base of [1100, 1150) is 50 bases from the end
    CHECK(frame.place_interval(0, 2, 1100, 50, &tid) == 3000 + (1200 - 1150));
}

TEST_CASE("segments: SegmentIndex finds the segment of a position") {
    const SegmentTable table = make_table();
    const SegmentIndex index(table);
    CHECK(index.find(0, 999) == -1);
    CHECK(index.find(0, 1000) == 0);
    CHECK(index.find(0, 1199) == 0);
    CHECK(index.find(0, 1200) == -1);
    CHECK(index.find(1, 1100) == -1);
}

TEST_CASE("segments: segments from junctions, insertion forward and reverse and tandem duplication") {
    const std::vector<std::string> names = {"chrA", "chrB"};
    std::vector<mhic::Junction> junctions;
    const auto add = [&](int c1, std::int64_t p1, char s1, int c2, std::int64_t p2, char s2, std::int64_t support) {
        mhic::Junction j;
        j.a = {c1, p1, s1};
        j.b = {c2, p2, s2};
        j.support = support;
        junctions.push_back(j);
    };
    // forward insertion of chrA:10000-20000 into chrB at 5000 (target site duplication of 40 bp)
    add(1, 5040, 'L', 0, 10000, 'R', 12);
    add(0, 20000, 'L', 1, 5000, 'R', 9);
    // reverse insertion of the same stretch into chrB at 9000
    add(1, 9000, 'L', 0, 20000, 'L', 7);
    add(0, 10000, 'R', 1, 9000, 'R', 8);
    // tandem duplication chrA:30000-40000
    add(0, 40000, 'L', 0, 30000, 'R', 20);
    DeriveOptions options;
    const SegmentTable table = derive_segments(junctions, names, options);
    REQUIRE(table.segments.size() == 2);
    // ordered by support: the tandem duplication (20) before the insertion (min(12, 9) = 9)
    const DuplicatedSegment& tandem = table.segments[0];
    CHECK(tandem.start == 30000);
    CHECK(tandem.end == 40000);
    REQUIRE(tandem.copies.size() == 2);
    CHECK(tandem.copies[1].cut == 40000);
    CHECK(tandem.copies[1].reverse == false);
    const DuplicatedSegment& insertion = table.segments[1];
    CHECK(insertion.tid == 0);
    CHECK(insertion.start == 10000);
    CHECK(insertion.end == 20000);
    REQUIRE(insertion.copies.size() == 3);
    CHECK(insertion.copies[1].tid == 1);
    CHECK(insertion.copies[1].cut == 5020);
    CHECK(insertion.copies[1].reverse == false);
    CHECK(insertion.copies[2].cut == 9000);
    CHECK(insertion.copies[2].reverse == true);
    // the text of the table reads back
    const std::string text = format_segments(table, names);
    CHECK(text.find("chrA:10000-20000\tchrA\t10000\t20000\tchrB\t9000\t-") != std::string::npos);
}

TEST_CASE("segments: EM weights follow the pairs, anchors fix the copy, uniform keeps the weights") {
    const SegmentTable table = make_table();
    std::vector<SegmentPairData> pairs;
    // 80 pairs that clearly belong to the original locus, 20 to copy 1, four copies in total
    for (int i = 0; i < 100; ++i) {
        SegmentPairData p;
        p.segment = 0;
        p.likelihood = i < 80 ? std::vector<double>{1.0, 0.001, 0.001, 0.001} : std::vector<double>{0.001, 1.0, 0.001, 0.001};
        pairs.push_back(p);
    }
    // 50 uninformative pairs: they get the weights
    for (int i = 0; i < 50; ++i) {
        SegmentPairData p;
        p.segment = 0;
        p.likelihood = {1.0, 1.0, 1.0, 1.0};
        pairs.push_back(p);
    }
    const SegmentEmResult r = segment_em(pairs, table, false);
    CHECK(r.weights[0][0] == doctest::Approx(0.8).epsilon(0.02));
    CHECK(r.weights[0][1] == doctest::Approx(0.2).epsilon(0.05));
    CHECK(r.weights[0][2] < 0.01);
    CHECK(r.posterior[120][0] == doctest::Approx(r.weights[0][0]).epsilon(0.001));
    CHECK(r.posterior[0][0] > 0.99);
    // an anchored pair is the copy it is anchored to, whatever its likelihood says
    pairs[0].anchored = 2;
    const SegmentEmResult a = segment_em(pairs, table, false);
    CHECK(a.posterior[0][2] == doctest::Approx(1.0));
    CHECK(a.weights[0][2] > 0.005);
    const SegmentEmResult u = segment_em(pairs, table, true);
    CHECK(u.weights[0][0] == doctest::Approx(0.25));
    CHECK(u.weights[0][3] == doctest::Approx(0.25));
}

TEST_CASE("segments: upper tail of the Poisson distribution") {
    CHECK(poisson_log10_upper_tail(1, 1.0) == doctest::Approx(-0.19920008).epsilon(1e-5));
    CHECK(poisson_log10_upper_tail(10, 2.0) == doctest::Approx(-4.332565).epsilon(1e-5));
    CHECK(poisson_log10_upper_tail(100, 20.0) == doctest::Approx(-36.457314).epsilon(1e-5));
    CHECK(poisson_log10_upper_tail(3, 10.0) == doctest::Approx(-0.0012044).epsilon(1e-3));
    CHECK(poisson_log10_upper_tail(500, 100.0) == doctest::Approx(-177.419217).epsilon(1e-5));
    CHECK(poisson_log10_upper_tail(0, 5.0) == 0.0);
}
