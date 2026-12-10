// Unit tests of the read level structural variant core (hicx::sv). The expected
// values are those of the prototype (call_junctions.py and its
// tests/test_clip_realign.py), which the C++ code is verified against.

#include <doctest/doctest.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <random>
#include <string>
#include <vector>

#include "hicx/sv/alignment.hpp"
#include "hicx/sv/chrom_table.hpp"
#include "hicx/sv/clip_realign.hpp"
#include "hicx/sv/enzyme.hpp"
#include "hicx/sv/junction.hpp"
#include "hicx/sv/text_search.hpp"
#include "hicx/sv/walk.hpp"
#include "hicx/gz_text.hpp"
#include "hicx/stats_ops.hpp"
#include "hicx/sv/phase.hpp"
#include "hicx/vcf_file.hpp"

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

// ---------------------------------------------------------------------------
// Molecule walks (hicMoleculeWalks). Expected values follow caller/molecule_walks.py.

namespace {
// chrom, start, end, plus strand, query span (read frame)
Segment seg(int chrom, long rs, long re, bool plus, int qs, int qe, int mapq = 60) {
    Segment s;
    s.chrom = chrom;
    s.rs = rs;
    s.re = re;
    s.same_strand = plus;
    s.qs = qs;
    s.qe = qe;
    s.mapq = mapq;
    return s;
}
}  // namespace

TEST_CASE("sv walk: the split point is the floor of the middle") {
    CHECK(split_point(60, 60) == 60);
    CHECK(split_point(60, 63) == 61);
    CHECK(split_point(-3, 0) == -2);  // Python: -3 // 2 == -2
}

TEST_CASE("sv walk: the read frame of a reverse primary mirrors the pieces and swaps the strands") {
    // read of 100 bases; the primary is on the - strand with 30S70M, so its SEQ is the reverse
    // complement of the read: the SEQ interval 30..100 is 0..70 of the read, on the + strand
    std::vector<Segment> pieces = {seg(0, 1000, 1070, true, 30, 100), seg(1, 500, 530, false, 0, 30)};
    to_read_frame(pieces, 100, true);
    CHECK(pieces[0].qs == 0);
    CHECK(pieces[0].qe == 70);
    CHECK(!pieces[0].same_strand);
    CHECK(pieces[1].qs == 70);
    CHECK(pieces[1].qe == 100);
    CHECK(pieces[1].same_strand);
    std::vector<Segment> forward = {seg(0, 1000, 1070, true, 0, 70)};
    to_read_frame(forward, 100, false);
    CHECK(forward[0].qs == 0);
    CHECK(forward[0].same_strand);
}

TEST_CASE("sv walk: filter, stable sort by query start, flip") {
    std::vector<Segment> pieces = {seg(0, 0, 50, true, 10, 60, 60), seg(1, 0, 30, true, 10, 40, 5),
                                   seg(2, 0, 10, true, 0, 10, 60), seg(3, 0, 40, true, 10, 50, 60)};
    filter_pieces(pieces, 20, 20);
    REQUIRE(pieces.size() == 2);  // low mapq and short piece removed
    sort_by_query_start(pieces);
    CHECK(pieces[0].chrom == 0);  // equal starts keep the given order
    CHECK(pieces[1].chrom == 3);
    const Segment f = flipped(seg(0, 5, 9, true, 10, 60));
    CHECK(!f.same_strand);
    CHECK(f.qs == -60);
    CHECK(f.qe == -10);
}

TEST_CASE("sv walk: contiguous pieces merge, the edge values follow") {
    // + strand: next starts 20 bp after the end (< 50); - strand: next ends 10 bp before the start
    std::vector<Segment> pieces = {seg(0, 100, 200, true, 0, 100), seg(0, 220, 300, true, 100, 180),
                                   seg(0, 5000, 5100, true, 180, 280), seg(0, 4950, 4990, false, 280, 320),
                                   seg(0, 4800, 4940, false, 320, 460)};
    std::vector<char> flags = {1, 0, 1, 0};
    merge_contiguous(pieces, 50, &flags);
    // 0+1 merge, 2 stays, 3+4 on the - strand: 4 ends at 4940, 3 starts at 4950 (10 bp) merge
    REQUIRE(pieces.size() == 3);
    CHECK(pieces[0].rs == 100);
    CHECK(pieces[0].re == 300);
    CHECK(pieces[0].qe == 180);
    CHECK(pieces[2].rs == 4800);
    CHECK(pieces[2].re == 4990);
    CHECK(pieces[2].qs == 280);
    CHECK(pieces[2].qe == 460);
    REQUIRE(flags.size() == 2);
    CHECK(flags[0] == 0);  // edges 0-1 and 3-4 disappeared; 1-2 (0) and 2-3 (1) stay
    CHECK(flags[1] == 1);
    // a gap of exactly min_event does not merge
    std::vector<Segment> apart = {seg(0, 100, 200, true, 0, 100), seg(0, 250, 300, true, 100, 150)};
    merge_contiguous(apart, 50);
    CHECK(apart.size() == 2);
}

TEST_CASE("sv walk: loci, fold-back and edge symbols") {
    CHECK(count_loci({seg(0, 100, 200, true, 0, 1), seg(0, 1099, 1200, true, 0, 1), seg(0, 1100, 1200, true, 0, 1),
                      seg(1, 100, 200, true, 0, 1)}) == 3);
    const Segment a = seg(0, 100, 200, true, 0, 100);
    CHECK(is_fold_back(a, seg(0, 150, 250, false, 100, 200)));
    CHECK(!is_fold_back(a, seg(0, 150, 250, true, 100, 200)));
    CHECK(!is_fold_back(a, seg(0, 200, 250, false, 100, 200)));  // adjacent, not overlapping
    int calls = 0;
    const auto ligated = [&] { ++calls; return true; };
    CHECK(edge_symbol(a, seg(0, 900, 950, true, 131, 180), 30, ligated) == kEdgeReadGap);
    CHECK(edge_symbol(a, seg(0, 150, 250, false, 100, 200), 30, ligated) == kEdgeFoldBack);
    CHECK(calls == 0);  // only called when needed
    CHECK(edge_symbol(a, seg(2, 900, 950, true, 110, 160), 30, ligated) == kEdgeLigation);
    CHECK(edge_symbol(a, seg(2, 900, 950, true, 110, 160), 30, [] { return false; }) == kEdgeGenomic);
}

TEST_CASE("sv walk: mates are joined, an overlapping locus merges and the mate gap disappears") {
    Walk r1;
    r1.segments = {seg(0, 1000, 1060, true, 0, 60), seg(1, 5000, 5060, true, 60, 120)};
    r1.edges = "=";
    Walk r2;  // read 2 in its own read order: chr2 piece, then chr1 piece on the - strand
    r2.segments = {seg(1, 5200, 5260, false, 0, 60), seg(2, 9000, 9060, false, 60, 120)};
    r2.edges = "=";
    const Walk joined = join_mates(r1, r2, 50);
    // read 1, mate gap, read 2 reversed and flipped
    REQUIRE(joined.segments.size() == 4);
    CHECK(joined.edges == "=|=");
    CHECK(joined.segments[2].chrom == 2);
    CHECK(joined.segments[2].same_strand);
    CHECK(joined.segments[3].rs == 5200);
    // the last piece of read 1 and the flipped first piece of read 2 overlap on the same chromosome and strand
    Walk o2;
    o2.segments = {seg(1, 5030, 5090, false, 0, 60)};
    const Walk merged = join_mates(r1, o2, 50);
    REQUIRE(merged.segments.size() == 2);
    CHECK(merged.edges == "=");
    CHECK(merged.segments[1].rs == 5000);
    CHECK(merged.segments[1].re == 5090);
    // a mate without pieces leaves read 1 alone
    const Walk alone = join_mates(r1, Walk{}, 50);
    CHECK(alone.edges == "=");
    CHECK(alone.segments.size() == 2);
    std::string text;
    const std::vector<std::string> names = {"chr1", "chr2", "chr3"};
    append_walk_text(text, joined, names);
    CHECK(text == "chr1:1000-1060:+=chr2:5000-5060:+|chr3:9000-9060:+=chr2:5200-5260:+");
}

TEST_CASE("sv walk: genomic edge observation and trivial edges") {
    const std::vector<Segment> segs = {seg(0, 100, 200, true, 0, 100), seg(1, 5000, 5100, false, 100, 200)};
    JunctionObservation o;
    REQUIRE(genomic_edge_observation(segs, 0, 50, o));
    CHECK(o.junction.first == Breakend{0, 199, 'L'});
    CHECK(o.junction.second == Breakend{1, 5099, 'L'});  // enters a - strand piece at its last base
    CHECK(o.dedup.pos1 == 100);
    CHECK(o.dedup.pos2 == 5000);
    const std::vector<Segment> near = {seg(0, 100, 200, true, 0, 100), seg(0, 230, 300, true, 100, 170)};
    CHECK(!genomic_edge_observation(near, 0, 50, o));  // 199 and 230 are closer than 50
}

TEST_CASE("sv: single linkage clusters chain beyond the tolerance of the first member") {
    const std::int32_t chr = 0;
    const auto at = [&](int p1, int p2, int pos) {
        return JunctionObservation{BreakendPair{Breakend{chr, p1, 'L'}, Breakend{chr, p2, 'R'}},
                                   DedupKey{chr, pos, chr, pos + 100}, 0};
    };
    // 1000, 1015, 1030, 1045: each 15 from the previous, 45 from the first
    std::vector<JunctionObservation> obs = {at(1000, 5000, 1), at(1015, 5000, 2), at(1030, 5000, 3),
                                            at(1045, 5000, 3), at(1200, 5000, 4)};
    const LinkedClusters chained = cluster_junctions_single_linkage(obs, 20);
    REQUIRE(chained.clusters.size() == 2);
    CHECK(chained.clusters[0].support_reads == 4);
    CHECK(chained.clusters[0].support_dedup == 3);  // observations 2 and 3 share the outer ends
    CHECK(chained.members[0] == std::vector<std::int32_t>{0, 1, 2, 3});
    CHECK(chained.members[1] == std::vector<std::int32_t>{4});
    CHECK(chained.clusters[0].junction.first.pos == 1000);  // most frequent, ties keep the first
    // the greedy variant needs a new cluster after 1000 + 20
    CHECK(cluster_junctions(obs, 20).size() == 3);
    // position 2 must stay within the tolerance of the members' range
    obs = {at(1000, 5000, 1), at(1005, 5030, 2), at(1010, 5010, 3)};
    const LinkedClusters split = cluster_junctions_single_linkage(obs, 20);
    REQUIRE(split.clusters.size() == 2);
    CHECK(split.members[0] == std::vector<std::int32_t>{0, 2});
    CHECK(split.members[1] == std::vector<std::int32_t>{1});
}

TEST_CASE("sv: gzip text writer and reader round trip, plain and compressed") {
    for (const bool compressed : {true, false}) {
        const std::string path = std::string("hicx_gz_text_test") + (compressed ? ".gz" : ".txt");
        {
            text::TextWriter writer(path, compressed);
            writer.write(std::string("first line\n"));
            writer.write('x');
            writer.write(std::string("\nlast line without newline"));
            writer.close();
        }
        text::LineReader reader(path);
        std::string line;
        REQUIRE(reader.next(line));
        CHECK(line == "first line");
        REQUIRE(reader.next(line));
        CHECK(line == "x");
        REQUIRE(reader.next(line));
        CHECK(line == "last line without newline");
        CHECK(!reader.next(line));
        std::remove(path.c_str());
    }
    CHECK_THROWS(text::LineReader("/nonexistent/hicx_no_such_file"));
}

// The small variant pieces. The expected values are those of Python's re.finditer,
// slicing and the FILLIN regular expression of call_small_indels.py.
TEST_CASE("sv small: overlapping occurrences, Python slices, fill-in rotations") {
    std::vector<std::int64_t> hits;
    find_all_overlapping("AAAA", "AA", 100, hits);
    CHECK(hits == std::vector<std::int64_t>{100, 101, 102});
    find_all_overlapping("ACGT", "", 0, hits);
    CHECK(hits == std::vector<std::int64_t>{0, 1, 2, 3, 4});
    find_all_overlapping("ACGT", "TT", 0, hits);
    CHECK(hits.empty());

    CHECK(python_slice("ABCDEFGHIJKL", 2, 5) == "CDE");
    CHECK(python_slice("ABCDEFGHIJKL", -2, 10) == "");      // -2 means 10: [10:10]
    CHECK(python_slice("ABCDEFGHIJKL", -2, 12) == "KL");
    CHECK(python_slice("ABCDEFGHIJKL", -20, 3) == "ABC");   // clamped to 0
    CHECK(python_slice("ABC", 1, 99) == "BC");

    for (const char* ok : {"GATC", "ATCG", "TCGA", "CGAT", "GAAT", "GACT", "AATC", "ACTC"}) {
        CHECK(is_fill_in_rotation(ok));
    }
    for (const char* no : {"GATCA", "GAT", "", "CATG", "TTTT"}) {
        CHECK(!is_fill_in_rotation(no));
    }
}

TEST_CASE("sv haplotype: two sided binomial test at 0.5 agrees with scipy.stats.binomtest") {
    // Reference values from scipy.stats.binomtest(k, n, 0.5).pvalue.
    CHECK(hicx::stats::binom_test_half(0, 1) == 1.0);
    CHECK(hicx::stats::binom_test_half(2, 10) == 0.109375);
    CHECK(hicx::stats::binom_test_half(7, 12) == 0.7744140625);
    CHECK(hicx::stats::binom_test_half(0, 0) == 1.0);
    const auto close = [](double a, double b) { return std::abs(a - b) <= 1e-9 * std::abs(b); };
    CHECK(close(hicx::stats::binom_test_half(40, 100), 0.056887933640980784));
    CHECK(close(hicx::stats::binom_test_half(60, 100), 0.056887933640980784));
    CHECK(close(hicx::stats::binom_test_half(300, 1000), 1.7665678007949568e-37));
    CHECK(close(hicx::stats::binom_test_half(25, 200), 6.551477846194491e-29));
}

TEST_CASE("sv haplotype: phased sites, genotype semantics of pysam") {
    const std::string path = "test_sv_phase.vcf";
    {
        std::FILE* f = std::fopen(path.c_str(), "w");
        std::fputs("##fileformat=VCFv4.2\n##contig=<ID=c,length=1000>\n"
                   "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"g\">\n"
                   "##FORMAT=<ID=PS,Number=1,Type=Integer,Description=\"p\">\n"
                   "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n"
                   "c\t10\t.\tA\tC\t.\t.\t.\tGT:PS\t1|0:5\n"      // phased: h1 C, h2 A
                   "c\t20\t.\tA\tC\t.\t.\t.\tGT:PS\t1/0:5\n"      // unphased
                   "c\t30\t.\tA\tC\t.\t.\t.\tGT:PS\t0|0:5\n"      // homozygous
                   "c\t40\t.\tA\tC\t.\t.\t.\tGT:PS\t.|1:5\n"      // missing allele
                   "c\t50\t.\tA\tC\t.\t.\t.\tGT:PS\t1|0:.\n"      // no PS
                   "c\t60\t.\tAT\tC\t.\t.\t.\tGT:PS\t1|0:5\n"     // not an SNV
                   "c\t70\t.\tA\tC,G\t.\t.\t.\tGT:PS\t2|1:7\n"    // multiallelic
                   "c\t10\t.\tA\tC\t.\t.\t.\tGT:PS\t0|1:6\n",    // replaces position 10
                   f);
        std::fclose(f);
    }
    hicx::sv::PhasedSites sites = hicx::sv::PhasedSites::load(path);
    const auto* list = sites.chromosome("c");
    REQUIRE(list != nullptr);
    REQUIRE(list->size() == 2);
    CHECK((*list)[0].pos == 9);
    CHECK((*list)[0].h1 == "A");
    CHECK((*list)[0].h2 == "C");
    CHECK((*list)[0].ps == 6);
    CHECK((*list)[1].pos == 69);
    CHECK((*list)[1].h1 == "G");
    CHECK((*list)[1].h2 == "C");
    std::int64_t lo = 0;
    std::int64_t hi = 0;
    REQUIRE(sites.span("c", 5, lo, hi));  // the replaced record still counts for the extent
    CHECK(lo == 9);
    CHECK(hi == 9);
    CHECK(!sites.span("c", 99, lo, hi));
    sites.erase("c", 9);
    CHECK(sites.chromosome("c")->size() == 1);
    std::remove(path.c_str());
}

TEST_CASE("sv haplotype: plain region parsing") {
    const auto r = hicx::sv::parse_plain_region("chr1:1,000-2,500");
    CHECK(r.chrom == "chr1");
    CHECK(r.start == 1000);
    CHECK(r.end == 2500);
    CHECK_THROWS(hicx::sv::parse_plain_region("chr1"));
    CHECK_THROWS(hicx::sv::parse_plain_region("chr1:5"));
    CHECK_THROWS(hicx::sv::parse_plain_region("chr1:a-b"));
}

TEST_CASE("sv: a cluster takes the library label that most members have at a breakend") {
    const std::int32_t chrA = 0;
    const BreakendPair j{Breakend{chrA, 1000, 'L'}, Breakend{chrA, 5000, 'R'}};
    const auto member = [&](int pos, std::int32_t label1, std::int32_t label2) {
        JunctionObservation o{j, DedupKey{chrA, pos, chrA, pos + 100}, 0};
        o.label1 = label1;
        o.label2 = label2;
        return o;
    };
    // breakend 1: label 3 twice, label 1 once, no label once; breakend 2: label 2 and label 4 once each (tie: the lower)
    std::vector<JunctionObservation> obs = {member(1, 3, 4), member(2, 1, 2), member(3, 3, -1), member(4, -1, -1)};
    const std::vector<JunctionCluster> clusters = cluster_junctions(obs, 10);
    REQUIRE(clusters.size() == 1);
    CHECK(clusters[0].label1 == 3);
    CHECK(clusters[0].label1_reads == 2);
    CHECK(clusters[0].label2 == 2);
    CHECK(clusters[0].label2_reads == 1);
    // without labels nothing is reported
    obs = {member(1, -1, -1), member(2, -1, -1)};
    const std::vector<JunctionCluster> plain = cluster_junctions(obs, 10);
    REQUIRE(plain.size() == 1);
    CHECK(plain[0].label1 == -1);
    CHECK(plain[0].label2_reads == 0);
}

TEST_CASE("sv: a clip shorter than one seed is not placed and does not throw") {
    const std::string ref = random_dna(11, 4000);
    for (std::size_t n = 1; n < 8; ++n) {
        CHECK_NOTHROW(CHECK(!realign_clip(ref, 0, ref.substr(1500, n))));
    }
    CHECK(realign_clip(ref, 0, ref.substr(1500, 40)));  // a normal clip still places
}
