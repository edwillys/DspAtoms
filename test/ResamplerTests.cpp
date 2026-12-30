#include "DspAtoms/Resampler.h"

#include "ReferenceFile.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstddef>
#include <cstdint>
#include <gtest/gtest.h>
#include <limits>
#include <numbers>
#include <span>
#include <string>
#include <vector>

namespace {
using NDspAtoms::sResamplingRatio;
constexpr std::array<sResamplingRatio, 10> RATIOS{
    {{2, 1}, {3, 1}, {4, 1}, {1, 2}, {1, 3}, {1, 4}, {3, 2}, {2, 3}, {4, 3}, {3, 4}}};
constexpr double PASSBAND_EDGE = 0.4535;

template <typename Scalar>
std::vector<Scalar> resample(NDspAtoms::CResampler<Scalar>& resampler,
                             std::span<const Scalar> input) {
    const auto count = static_cast<std::uint32_t>(input.size());
    std::vector<Scalar> output(resampler.outputCount(count));
    const std::array inputs{input.data()};
    const std::array outputs{output.data()};
    EXPECT_EQ(resampler.process(inputs, count, outputs), output.size());
    return output;
}

template <typename Scalar> std::vector<Scalar> makeTone(std::size_t count, double cycles) {
    std::vector<Scalar> tone(count);
    for (std::size_t sample = 0; sample < count; ++sample)
        tone[sample] = static_cast<Scalar>(
            std::cos(2.0 * std::numbers::pi * cycles * static_cast<double>(sample)));
    return tone;
}

double lowerRate(sResamplingRatio ratio) { // Relative to the input rate.
    return std::min(1.0, static_cast<double>(ratio.mUp) / ratio.mDown);
}

double decibels(double value) {
    constexpr double DB_PER_DECADE = 20.0, FLOOR = 1e-15;
    return DB_PER_DECADE * std::log10(value + FLOOR);
}

/** The gain of a tone, and the level of everything else in the output, both in dB. */
struct sToneResult {
    double mGainDb;
    double mResidueDb;
};

template <typename Scalar> sToneResult measureTone(sResamplingRatio ratio, double cycles) {
    constexpr std::size_t INPUT_COUNT = 12000;
    NDspAtoms::CResampler<Scalar> resampler{ratio};
    const auto output = resample<Scalar>(resampler, makeTone<Scalar>(INPUT_COUNT, cycles));
    const std::size_t settled = std::size_t{2} * resampler.latencyOutputSamples() + 1;
    const auto steady = std::span{output}.subspan(settled);
    // Fits the tone, so the measurement needs no whole number of periods.
    const auto step = 2.0 * std::numbers::pi * cycles * ratio.mDown / ratio.mUp;
    double cosCos = 0.0, cosSin = 0.0, sinSin = 0.0, cosine = 0.0, sine = 0.0;
    for (std::size_t sample = 0; sample < steady.size(); ++sample) {
        const auto wave = std::polar(1.0, step * static_cast<double>(sample));
        cosCos += wave.real() * wave.real();
        cosSin += wave.real() * wave.imag();
        sinSin += wave.imag() * wave.imag();
        cosine += wave.real() * static_cast<double>(steady[sample]);
        sine += wave.imag() * static_cast<double>(steady[sample]);
    }
    const auto determinant = cosCos * sinSin - cosSin * cosSin;
    const auto real = (cosine * sinSin - sine * cosSin) / determinant;
    const auto imaginary = (sine * cosCos - cosine * cosSin) / determinant;
    double peak = 0.0;
    for (std::size_t sample = 0; sample < steady.size(); ++sample) {
        const auto wave = std::polar(1.0, step * static_cast<double>(sample));
        peak = std::max(peak, std::abs(static_cast<double>(steady[sample]) - real * wave.real() -
                                       imaginary * wave.imag()));
    }
    return {decibels(std::hypot(real, imaginary)), decibels(peak)};
}

template <typename Scalar> class Resampler : public testing::Test {};
using tScalars = testing::Types<float, double>;
TYPED_TEST_SUITE(Resampler, tScalars);
} // namespace

// NOLINTNEXTLINE(readability-function-cognitive-complexity) - Assert macros add hidden branches.
TYPED_TEST(Resampler, KeepsThePassbandFlatAndFreeOfImages) {
    constexpr double RIPPLE_DB = 0.001, IMAGE_DB = -100.0;
    for (const auto ratio : RATIOS)
        for (const auto share : {0.013, 0.31, 0.73, 1.0}) {
            const auto tone =
                measureTone<TypeParam>(ratio, share * PASSBAND_EDGE * lowerRate(ratio));
            EXPECT_NEAR(tone.mGainDb, 0.0, RIPPLE_DB) << ratio.mUp << '/' << ratio.mDown;
            EXPECT_LT(tone.mResidueDb, IMAGE_DB) << ratio.mUp << '/' << ratio.mDown;
        }
}

// NOLINTNEXTLINE(readability-function-cognitive-complexity) - Assert macros add hidden branches.
TYPED_TEST(Resampler, MatchesTheReferenceForASquareWave) {
    // The file has nine decimals.
    constexpr auto TOLERANCE = 1e-9 + 20.0 * std::numeric_limits<TypeParam>::epsilon();
    const auto signals = readReferenceFile("Resampler.csv");
    const auto& square = signals.at("input");
    const std::vector<TypeParam> input(square.begin(), square.end());
    for (const auto ratio : {sResamplingRatio{2, 1}, {2, 3}, {4, 3}}) {
        const auto label = std::to_string(ratio.mUp) + '/' + std::to_string(ratio.mDown);
        const auto& expected = signals.at(label);
        NDspAtoms::CResampler<TypeParam> resampler{ratio};
        const auto output = resample<TypeParam>(resampler, input);
        ASSERT_EQ(output.size(), expected.size()) << label;
        for (std::size_t sample = 0; sample < output.size(); ++sample)
            ASSERT_NEAR(output[sample], expected[sample], TOLERANCE) << label << ' ' << sample;
    }
}

TYPED_TEST(Resampler, RemovesWhatTheLowerRateCannotHold) {
    constexpr double ALIAS_DB = -100.0;
    for (const auto ratio : RATIOS) {
        const auto lowest = lowerRate(ratio) / 2.0;
        if (ratio.mUp > ratio.mDown)
            continue;
        for (const auto share : {0.0, 0.2, 0.6, 0.95}) {
            NDspAtoms::CResampler<TypeParam> resampler{ratio};
            const auto cycles = lowest + share * (0.5 - lowest);
            const auto output = resample<TypeParam>(resampler, makeTone<TypeParam>(6000, cycles));
            double peak = 0.0;
            for (auto sample = std::size_t{2} * resampler.latencyOutputSamples() + 1;
                 sample < output.size(); ++sample)
                peak = std::max(peak, std::abs(static_cast<double>(output[sample])));
            EXPECT_LT(decibels(peak), ALIAS_DB) << ratio.mUp << '/' << ratio.mDown;
        }
    }
}

// NOLINTNEXTLINE(readability-function-cognitive-complexity) - Assert macros add hidden branches.
TYPED_TEST(Resampler, DelaysByTheReportedLatency) {
    constexpr std::size_t IMPULSE_LATENCIES = 4;
    for (const auto ratio : RATIOS) {
        NDspAtoms::CResampler<TypeParam> resampler{ratio};
        const auto latency = resampler.latencyOutputSamples();
        EXPECT_EQ(latency * ratio.mDown, resampler.latencyInputSamples() * ratio.mUp);
        std::vector<TypeParam> impulse(IMPULSE_LATENCIES * resampler.latencyInputSamples());
        impulse[0] = TypeParam{1};
        const auto output = resample<TypeParam>(resampler, impulse);
        const auto peak = std::ranges::max_element(output) - output.begin();
        EXPECT_EQ(peak, latency);
        for (std::uint32_t offset = 1; offset <= latency; ++offset)
            EXPECT_NEAR(output[latency - offset], output[latency + offset], 1e-7);
    }
}

// NOLINTNEXTLINE(readability-function-cognitive-complexity) - Assert macros add hidden branches.
TYPED_TEST(Resampler, BlockLengthsDoNotChangeTheOutput) {
    constexpr std::array<std::size_t, 6> BLOCKS{1, 7, 64, 65, 2, 200};
    const auto input = makeTone<TypeParam>(3000, 0.0317);
    for (const auto ratio : RATIOS) {
        NDspAtoms::CResampler<TypeParam> whole{ratio};
        NDspAtoms::CResampler<TypeParam> split{ratio};
        const auto expected = resample<TypeParam>(whole, input);
        EXPECT_EQ(expected.size(), (input.size() * ratio.mUp + ratio.mDown - 1) / ratio.mDown);
        std::vector<TypeParam> joined;
        std::span<const TypeParam> rest{input};
        std::size_t block = 0;
        while (!rest.empty()) {
            const auto length = std::min(BLOCKS[block], rest.size());
            const auto part = resample<TypeParam>(split, rest.first(length));
            EXPECT_LE(part.size(), split.maximumOutputCount(static_cast<std::uint32_t>(length)));
            joined.insert(joined.end(), part.begin(), part.end());
            rest = rest.subspan(length);
            block = block + 1 < BLOCKS.size() ? block + 1 : 0;
        }
        EXPECT_EQ(joined, expected);
    }
}

TYPED_TEST(Resampler, ReducesTheRatioAndPassesEqualRatesThrough) {
    constexpr sResamplingRatio REDUCED{2, 1}, UNREDUCED{4, 2}, EQUAL{3, 3};
    const auto input = makeTone<TypeParam>(500, 0.05);
    NDspAtoms::CResampler<TypeParam> reduced{REDUCED};
    NDspAtoms::CResampler<TypeParam> unreduced{UNREDUCED};
    EXPECT_EQ(resample<TypeParam>(unreduced, input), resample<TypeParam>(reduced, input));
    NDspAtoms::CResampler<TypeParam> equal{EQUAL};
    EXPECT_EQ(resample<TypeParam>(equal, input), input);
    EXPECT_EQ(equal.latencyInputSamples(), 0U);
}

TYPED_TEST(Resampler, ChannelsAreIndependentAndResetClearsThem) {
    constexpr sResamplingRatio RATIO{3, 2};
    const auto left = makeTone<TypeParam>(500, 0.05);
    const auto right = makeTone<TypeParam>(500, 0.11);
    NDspAtoms::CResampler<TypeParam> mono{RATIO};
    const auto expectedLeft = resample<TypeParam>(mono, left);
    mono.reset();
    const auto expectedRight = resample<TypeParam>(mono, right);
    NDspAtoms::CResampler<TypeParam> stereo{RATIO, 2};
    std::vector<TypeParam> outputLeft(expectedLeft.size());
    std::vector<TypeParam> outputRight(expectedRight.size());
    const std::array inputs{left.data(), right.data()};
    const std::array outputs{outputLeft.data(), outputRight.data()};
    stereo.process(inputs, static_cast<std::uint32_t>(left.size()), outputs);
    EXPECT_EQ(outputLeft, expectedLeft);
    EXPECT_EQ(outputRight, expectedRight);
}
