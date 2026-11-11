// for_each_balanced_raw_pixel_chunk: the raw count next to the balanced value, from a cool
// with a weight column, for a rectangular block between two chromosomes.

#include <doctest/doctest.h>

#include <cmath>
#include <filesystem>
#include <string>
#include <vector>

#include "hicx/cool_adapter.hpp"

TEST_CASE("raw and balanced values of a rectangular inter-chromosomal block") {
    // chr1 bins 0..2, chr2 bins 3..5; weights 2, 0.5, NaN, 1, 4, 1
    hicx::MatrixData data;
    const std::vector<std::int32_t> row{0, 0, 1, 1, 0};
    const std::vector<std::int32_t> col{3, 4, 3, 5, 1};
    // balanced = raw * w_i * w_j; bin 2 has a NaN weight and no pixel
    const std::vector<double> w{2.0, 0.5, std::nan(""), 1.0, 4.0, 1.0};
    std::vector<double> balanced{5 * w[0] * w[3], 3 * w[0] * w[4], 7 * w[1] * w[3], 2 * w[1] * w[5], 4 * w[0] * w[1]};
    data.matrix = hicx::CsrMatrix::from_coo(6, 6, row, col, balanced, "float64");
    for (int c = 0; c < 2; ++c) {
        for (int k = 0; k < 3; ++k) {
            data.cut_intervals.push_back(hicx::CutInterval{c == 0 ? "chr1" : "chr2", k * 1000, (k + 1) * 1000, 1.0, ""});
        }
    }
    data.correction_factors = w;
    hicx::CoolSaveOptions options;
    options.enforce_integer = true;
    const std::string path = std::string(HICX_TEST_OUTPUT_DIR) + "/balanced_raw_toy.cool";
    hicx::write_cool(path, data, options);

    const hicx::CoolFile cool(path);
    const std::optional<hicx::CoolCorrection> correction = hicx::cool_correction(cool, hicx::CoolLoadOptions());
    REQUIRE(correction.has_value());
    std::vector<std::tuple<long, long, double, double>> got;
    hicx::for_each_balanced_raw_pixel_chunk(cool, correction, 0, 3, 3, 6, [&](const hicx::RawBalancedChunk& chunk) {
        for (std::size_t k = 0; k < chunk.bin1.size(); ++k) {
            got.emplace_back(chunk.bin1[k], chunk.bin2[k], chunk.raw[k], chunk.balanced[k]);
        }
    });
    REQUIRE(got.size() == 4);
    CHECK(std::get<0>(got[0]) == 0);
    CHECK(std::get<1>(got[0]) == 3);
    CHECK(std::get<2>(got[0]) == doctest::Approx(5.0));
    CHECK(std::get<3>(got[0]) == doctest::Approx(10.0));
    // the same balanced values as the corrected stream
    std::vector<double> reference;
    hicx::for_each_corrected_pixel_chunk(cool, 0, 3, 3, 6, hicx::CoolLoadOptions(), [&](const hicx::PixelChunk& chunk) {
        for (const double v : chunk.count) reference.push_back(v);
    });
    REQUIRE(reference.size() == got.size());
    for (std::size_t k = 0; k < got.size(); ++k) CHECK(std::get<3>(got[k]) == doctest::Approx(reference[k]));
    // without a correction raw == balanced
    hicx::for_each_balanced_raw_pixel_chunk(cool, std::nullopt, 0, 3, 3, 6, [&](const hicx::RawBalancedChunk& chunk) {
        for (std::size_t k = 0; k < chunk.raw.size(); ++k) CHECK(chunk.raw[k] == chunk.balanced[k]);
    });
    std::filesystem::remove(path);
}
