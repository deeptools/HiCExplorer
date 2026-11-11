// Unit tests of the read level structural variant core (hicx::sv). The expected
// values are those of the prototype (call_junctions.py and its
// tests/test_clip_realign.py), which the C++ code is verified against.

#include <doctest/doctest.h>

#include <algorithm>
#include <random>
#include <string>
#include <vector>

#include "hicx/sv/alignment.hpp"
#include "hicx/sv/chrom_table.hpp"
#include "hicx/sv/clip_realign.hpp"
#include "hicx/sv/enzyme.hpp"
#include "hicx/sv/junction.hpp"

using namespace hicx;
using namespace hicx::sv;

namespace {

std::string random_dna(unsigned seed, std::size_t length) {
    std::mt19937 gen(seed);
    std::string out;
    for (std::size_t i = 0; i < length; ++i) {
        out += "ACGT"[gen() % 4];
    }
    return out;
}

std::vector<CigarElement> cigar_of(const std::string& text) {
    std::vector<CigarElement> out;
    parse_cigar_text(text, out);
    return out;
}

}  // namespace

TEST_CASE("sv: chromosome ids follow the byte order of the names") {
    const ChromTable table({"chr2", "chr10", "chrX", "chr1"});
    CHECK(table.name(0) == "chr1");
    CHECK(table.id("chr10") < table.id("chr2"));  // "chr10" < "chr2" as strings
    CHECK(table.id("chr2") < table.id("chrX"));
    CHECK(table.id("clip") == table.clip_id());
    CHECK(table.id("chrM") == -1);
    CHECK(table.id_of_tid(2) == table.id("chrX"));
}

TEST_CASE("sv: cigar extent and SA/XA parsing") {
    const CigarExtent e = cigar_extent(cigar_of("20S50M3I10M2D30M5S"));
    CHECK(e.lead == 20);
    CHECK(e.query_length == 93);
    CHECK(e.reference_length == 92);
    CHECK(cigar_extent(cigar_of("5H40M")).lead == 5);
    { std::vector<CigarElement> scratch; CHECK_THROWS(parse_cigar_text("*", scratch)); }

    std::vector<SaHit> sa;
    parse_sa("chr9,20412831,-,60S40M,60,1;chr1,5,+,10M,3,0;;", sa);
    REQUIRE(sa.size() == 2);
    CHECK(sa[0].chrom == "chr9");
    CHECK(sa[0].pos == 20412830);
    CHECK(sa[0].strand == '-');
    CHECK(sa[0].mapq == 60);
    CHECK(sa[1].cigar == "10M");
    CHECK_THROWS(parse_sa("chr9,1,+,10M,60;", sa));

    std::vector<XaHit> xa;
    parse_xa("chr3,-1000,50M,2;chr4,+7,50M,0;", xa);
    REQUIRE(xa.size() == 2);
    CHECK(xa[0].strand == '-');
    CHECK(xa[0].pos == 999);
    CHECK(xa[0].nm == 2);
    CHECK(xa[1].pos == 6);
}

TEST_CASE("sv: segments in read orientation, breakend side convention") {
    const ChromTable chroms({"chr1", "chr2"});
    // 100 bp read: first 60 bases on chr1 + strand, last 40 bases on chr2 - strand
    const std::vector<CigarElement> primary_cigar = cigar_of("60M40S");
    PrimaryAlignment primary;
    primary.chrom = chroms.id("chr1");
    primary.pos = 1000;
    primary.reverse = false;
    primary.mapq = 60;
    primary.seq_length = 100;
    primary.cigar = &primary_cigar;
    std::vector<Segment> segments;
    std::vector<SaHit> sa_scratch;
    std::vector<CigarElement> cigar_scratch;
    read_segments(primary, "chr2,5001,-,60S40M,30,0;", chroms, segments, sa_scratch, cigar_scratch);
    REQUIRE(segments.size() == 2);
    // sorted by (qs, qe, ...): the mirrored piece (0, 40) comes before the primary (0, 60)
    const Segment& piece = segments[0];
    const Segment& main = segments[1];
    CHECK(main.qs == 0);
    CHECK(main.qe == 60);
    CHECK(main.chrom == chroms.id("chr1"));
    CHECK(main.rs == 1000);
    CHECK(main.re == 1060);
    CHECK(main.same_strand);
    // the other strand: the piece's query interval 60..100 is mirrored into the
    // primary's SEQ orientation, 100 - 100 .. 100 - 60
    CHECK(piece.qs == 0);
    CHECK(piece.qe == 40);
    CHECK(piece.chrom == chroms.id("chr2"));
    CHECK(piece.rs == 5000);
    CHECK(piece.re == 5040);
    CHECK(!piece.same_strand);
    // breakends: the walk leaves a segment at its last base (L) when it is on the
    // primary strand, at its first base (R) otherwise
    CHECK(leaving_breakend(main) == Breakend{main.chrom, 1059, 'L'});
    CHECK(leaving_breakend(piece) == Breakend{piece.chrom, 5000, 'R'});
    CHECK(entering_breakend(main) == Breakend{main.chrom, 1000, 'R'});
    CHECK(entering_breakend(piece) == Breakend{piece.chrom, 5039, 'L'});
}

TEST_CASE("sv: ligation motifs and restriction sites per enzyme") {
    const Enzyme& arima = enzyme_by_name("arima");
    CHECK(contains_motif("AAGATCGATCAA", arima.ligation));
    CHECK(contains_motif("AAGACTGATCAA", arima.ligation));   // GA.TGATC
    CHECK(contains_motif("AAGATTATTCAA", arima.ligation));   // GA.TA.TC
    CHECK(contains_motif("AAGATCAGTCAA", arima.ligation));   // GATCA.TC
    CHECK(!contains_motif("AAGATCGTTCAA", arima.ligation));
    CHECK(contains_motif("TTGATCTT", arima.site));
    CHECK(contains_motif("TTGAGTCTT", arima.site));          // GA.TC
    CHECK(enzyme_by_name("mboi").ligation == std::vector<std::string>{"GATCGATC"});
    CHECK(enzyme_by_name("dpnii").site == std::vector<std::string>{"GATC"});
    CHECK(enzyme_by_name("nlaiii").site == std::vector<std::string>{"CATG"});
    CHECK(enzyme_by_name("hindiii").ligation == std::vector<std::string>{"AAGCTAGCTT"});
    CHECK(enzyme_by_name("none").ligation.empty());
    CHECK(!has_ligation_motif(enzyme_by_name("none"), "GATCGATC", 4));
    CHECK_THROWS(enzyme_by_name("ecori"));
    // the window is seq[max(0, cut - 10) : cut + 10]
    CHECK(motif_window("0123456789ABCDEFGHIJKLMNOP", 12) == "23456789ABCDEFGHIJKL");
    CHECK(motif_window("0123456789", 3) == "0123456789");
    CHECK(motif_window("0123456789", 50).empty());
    // a motif just outside the window is not seen
    CHECK(!has_ligation_motif(arima, std::string(20, 'T') + "GATCGATC" + std::string(20, 'T'), 0));
    CHECK(has_ligation_motif(arima, std::string(20, 'T') + "GATCGATC" + std::string(20, 'T'), 24));
}

TEST_CASE("sv: breakend pairs, types and the dedup key") {
    const Breakend a{1, 100, 'L'};
    const Breakend b{1, 500, 'R'};
    CHECK(canonical_pair(b, a).first == a);
    CHECK(classify(canonical_pair(a, b)) == JunctionType::DeletionLike);
    CHECK(classify(BreakendPair{Breakend{1, 5, 'R'}, Breakend{1, 9, 'L'}}) == JunctionType::DuplicationLike);
    CHECK(classify(BreakendPair{Breakend{1, 5, 'L'}, Breakend{1, 9, 'L'}}) == JunctionType::InversionLike);
    CHECK(classify(BreakendPair{Breakend{1, 5, 'L'}, Breakend{2, 9, 'R'}}) == JunctionType::Interchromosomal);

    std::vector<Segment> segments(2);
    segments[0] = Segment{0, 60, 3, 1000, 1060, true, 60};
    segments[1] = Segment{60, 100, 4, 5000, 5040, false, 60};
    const DedupKey key = molecule_ends(segments);
    CHECK(key.chrom1 == 3);
    CHECK(key.pos1 == 1000);   // first piece forward: its start
    CHECK(key.chrom2 == 4);
    CHECK(key.pos2 == 5000);   // last piece reversed: its start
}

TEST_CASE("sv: clustering collapses duplicates, mixed split and clip keys cluster together") {
    // the prototype test: one split read molecule and three clip reads (two of
    // them with identical keys) on the same junction give 3 molecules, 4 reads
    const std::int32_t chrA = 0;
    const std::int32_t clip = 1;
    const BreakendPair j{Breakend{chrA, 19999, 'L'}, Breakend{chrA, 20500, 'R'}};
    std::vector<JunctionObservation> obs = {
        {j, DedupKey{chrA, 19900, chrA, 20550}, 0},
        {j, DedupKey{chrA, 19900, clip, 0}, 0},
        {j, DedupKey{chrA, 19905, clip, 16}, 0},
        {j, DedupKey{chrA, 19900, clip, 0}, 0},
    };
    std::vector<JunctionCluster> clusters = cluster_junctions(obs, 10);
    REQUIRE(clusters.size() == 1);
    CHECK(clusters[0].support_dedup == 3);
    CHECK(clusters[0].support_reads == 4);

    // positions beyond the tolerance of the lowest member start a new cluster;
    // the most frequent position wins and ties keep the first (lowest) one
    const auto at = [&](int p1, int p2, int pos) {
        return JunctionObservation{BreakendPair{Breakend{chrA, p1, 'L'}, Breakend{chrA, p2, 'R'}},
                                   DedupKey{chrA, pos, chrA, pos + 100}, 0};
    };
    obs = {at(1000, 5000, 1), at(1003, 5000, 2), at(1003, 5002, 3), at(1020, 5000, 4)};
    clusters = cluster_junctions(obs, 10);
    REQUIRE(clusters.size() == 2);
    CHECK(clusters[0].junction.first.pos == 1003);
    CHECK(clusters[0].junction.second.pos == 5000);
    CHECK(clusters[0].support_reads == 3);
    CHECK(clusters[1].junction.first.pos == 1020);

    count_partners(clusters);
    // the two clusters have first breakends in the bins 1003/50 = 20 and 1020/50 = 20
    CHECK(clusters[0].partners_first == 2);
    CHECK(clusters[0].partners_second == 2);
}

TEST_CASE("sv: soft clip realignment finds deletion, duplication and inversion partners") {
    const std::string ref = random_dna(1, 60000);
    const auto realign = [&](const std::string& clip, std::int64_t lo, std::int64_t hi) {
        return realign_clip(std::string_view(ref).substr(static_cast<std::size_t>(lo), static_cast<std::size_t>(hi - lo)),
                            lo, clip);
    };
    // deletion: the read continues at 20500 after ending at 19999 (clip = ref[20500:20550])
    auto hit = realign(ref.substr(20500, 50), 0, 60000);
    REQUIRE(hit);
    CHECK(hit->forward);
    CHECK(hit->start == 20500);
    CHECK(hit->mismatches == 0);
    BreakendPair pair = clip_breakends(0, 19999, true, *hit, 50);
    CHECK(pair.first == Breakend{0, 19999, 'L'});
    CHECK(pair.second == Breakend{0, 20500, 'R'});
    // tandem duplication: the clip repeats an earlier stretch
    hit = realign(ref.substr(30000, 50), 0, 60000);
    REQUIRE(hit);
    pair = clip_breakends(0, 30999, true, *hit, 50);
    CHECK(pair.second == Breakend{0, 30000, 'R'});
    // inversion: the clip is the reverse complement of the partner
    const std::string inverted = reverse_complement_acgtn(ref.substr(45000, 50));
    hit = realign(inverted, 0, 60000);
    REQUIRE(hit);
    CHECK(!hit->forward);
    CHECK(hit->start == 45000);
    pair = clip_breakends(0, 40099, true, *hit, 50);
    CHECK(pair.second == Breakend{0, 45049, 'L'});
    // left clip, inverted: the read starts with the clip
    pair = clip_breakends(0, 45050, false, *realign(reverse_complement_acgtn(ref.substr(40100, 40)), 0, 60000), 40);
    CHECK(pair.first == Breakend{0, 45050, 'R'});
    CHECK(pair.second == Breakend{0, 40100, 'R'});
    // 21 bp clip with one mismatch
    std::string clip = ref.substr(12000, 21);
    clip[10] = clip[10] == 'A' ? 'C' : 'A';
    hit = realign(clip, 0, 60000);
    REQUIRE(hit);
    CHECK(hit->start == 12000);
    CHECK(hit->mismatches == 1);
    // three mismatches in 21 bp: refused
    clip[3] = clip[3] == 'A' ? 'C' : 'A';
    clip[17] = clip[17] == 'A' ? 'C' : 'A';
    CHECK(!realign(clip, 0, 60000));
    // outside the window: nothing
    CHECK(!realign(ref.substr(20500, 50), 0, 20000));
}

TEST_CASE("sv: ambiguous and repetitive clips are not placed") {
    std::string ref = random_dna(7, 4000);
    const std::string unit = ref.substr(1000, 60);
    ref.replace(3000, 60, unit);  // a second exact copy: not unique
    CHECK(!realign_clip(ref, 0, unit.substr(0, 40)));
    // a poly-A clip: more than 64 seed hits
    std::string repeat = random_dna(8, 1000) + std::string(200, 'A') + random_dna(9, 1000);
    CHECK(!realign_clip(repeat, 0, std::string(30, 'A')));
    // a clip with N: seeds with N are skipped, the rest still places it
    std::string clip = ref.substr(2000, 48);
    clip[5] = 'N';
    const auto hit = realign_clip(ref, 0, clip);
    REQUIRE(hit);
    CHECK(hit->start == 2000);
}
