#include "DspAtoms/AtomNoiseGate.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <gtest/gtest.h>
#include <numbers>
#include <span>
#include <vector>

namespace {
constexpr double SAMPLE_RATE_HZ = 48000.0;
constexpr std::uint32_t SECOND = 48000;
constexpr std::uint32_t SETTLED = SECOND / 10; // The end of a second, without the start.
constexpr double THRESHOLD = 0.1;
constexpr double LOUD = 0.5;
constexpr double QUIET = 0.01;          // 20 dB below the threshold.
constexpr double GAIN_OF_QUIET = 0.01;  // A ratio of 3 gives 40 dB less.
constexpr double GAIN_TOLERANCE = 1e-3; // The level of a sine wave stays just below its peak.

template <typename Scalar> std::vector<Scalar> makeTone(double amplitude, std::uint32_t count) {
    constexpr double FREQUENCY_HZ = 100.0;
    std::vector<Scalar> samples(count);
    for (std::uint32_t sample = 0; sample < count; ++sample)
        samples[sample] = static_cast<Scalar>(
            amplitude * std::cos(2.0 * std::numbers::pi * FREQUENCY_HZ * sample / SAMPLE_RATE_HZ));
    return samples;
}

template <typename Scalar> double peakOf(std::span<const Scalar> samples) {
    const auto [lowest, highest] = std::ranges::minmax(samples);
    return static_cast<double>(std::max(-lowest, highest));
}

/** The largest bend between three samples. A click has a high one, and a low tone hardly any. */
template <typename Scalar> double largestBend(std::span<const Scalar> samples) {
    double largest = 0.0;
    for (std::size_t sample = 2; sample < samples.size(); ++sample)
        largest = std::max(
            largest, static_cast<double>(std::abs(
                         samples[sample] - Scalar{2} * samples[sample - 1] + samples[sample - 2])));
    return largest;
}

template <typename Scalar> class AtomNoiseGate : public testing::Test {
  protected:
    AtomNoiseGate() {
        mGate.prepare(static_cast<Scalar>(SAMPLE_RATE_HZ));
    }

    void process(std::span<Scalar> samples) {
        const std::array channels{samples.data()};
        mGate.process(channels, static_cast<std::uint32_t>(samples.size()));
    }

    NDspAtoms::CAtomNoiseGate<Scalar> mGate;
};
using tScalars = testing::Types<float, double>;
TYPED_TEST_SUITE(AtomNoiseGate, tScalars);
} // namespace

TYPED_TEST(AtomNoiseGate, OnlyLowersWhatIsBelowTheThreshold) {
    this->mGate.setThreshold(static_cast<TypeParam>(THRESHOLD));
    for (const auto& [amplitude, gain] :
         {std::array{LOUD, 1.0}, std::array{QUIET, GAIN_OF_QUIET}}) {
        this->mGate.reset();
        auto samples = makeTone<TypeParam>(amplitude, SECOND);
        this->process(samples);
        EXPECT_NEAR(peakOf<TypeParam>(std::span{samples}.last(SETTLED)) / amplitude, gain,
                    GAIN_TOLERANCE);
    }
}

TYPED_TEST(AtomNoiseGate, IsOffAtZero) {
    const auto input = makeTone<TypeParam>(QUIET, SECOND);
    auto samples = input;
    this->process(samples);
    EXPECT_EQ(samples, input);
}

TYPED_TEST(AtomNoiseGate, LoudestChannelOpensTheGateForAll) {
    this->mGate.setThreshold(static_cast<TypeParam>(THRESHOLD));
    auto loud = makeTone<TypeParam>(LOUD, SECOND);
    auto quiet = makeTone<TypeParam>(QUIET, SECOND);
    const std::array channels{quiet.data(), loud.data()};
    this->mGate.process(channels, SECOND);
    EXPECT_NEAR(peakOf<TypeParam>(std::span{quiet}.last(SETTLED)), QUIET, QUIET * GAIN_TOLERANCE);
}

TYPED_TEST(AtomNoiseGate, OpensAndClosesWithoutClicks) {
    constexpr std::uint32_t PART_COUNT = 3; // A note, a pause, and a note.
    constexpr auto HUM_SHARE = static_cast<TypeParam>(0.002);
    constexpr double SILENCE = 1e-5, LARGEST_BEND_RATIO = 1.05;
    auto samples = makeTone<TypeParam>(LOUD, PART_COUNT * SECOND);
    for (auto& sample : std::span{samples}.subspan(SECOND, SECOND))
        sample *= HUM_SHARE;
    const auto input = samples;
    this->mGate.setThreshold(static_cast<TypeParam>(THRESHOLD));
    this->process(samples);
    EXPECT_LT(peakOf<TypeParam>(std::span{samples}.subspan(SECOND + SECOND / 2, SETTLED)), SILENCE);
    EXPECT_LT(largestBend<TypeParam>(samples), LARGEST_BEND_RATIO * largestBend<TypeParam>(input));
    EXPECT_NEAR(samples.back(), input.back(), SILENCE);
}

TYPED_TEST(AtomNoiseGate, SwitchesOnAndOffWithoutClicks) {
    constexpr double LARGEST_BEND = QUIET / 100; // Without a fade, it is the whole tone.
    const auto input = makeTone<TypeParam>(QUIET, 2 * SECOND);
    auto samples = input;
    const std::span span{samples};
    // At a peak of the tone.
    this->process(span.first(SECOND / 2));
    this->mGate.setThreshold(static_cast<TypeParam>(THRESHOLD));
    this->process(span.subspan(SECOND / 2, SECOND));
    EXPECT_LT(peakOf<TypeParam>(span.subspan(SECOND, SETTLED)), QUIET / 2);
    this->mGate.setThreshold(TypeParam{0});
    this->process(span.last(SECOND / 2));
    EXPECT_LT(largestBend<TypeParam>(samples), LARGEST_BEND);
    EXPECT_EQ(samples.back(), input.back());
}

TYPED_TEST(AtomNoiseGate, BlockLengthDoesNotMatter) {
    constexpr std::uint32_t BLOCK = 77;
    const auto input = makeTone<TypeParam>(THRESHOLD, SECOND);
    auto whole = input;
    this->mGate.setThreshold(static_cast<TypeParam>(LOUD));
    this->process(whole);
    this->mGate.setThreshold(TypeParam{0});
    this->mGate.reset();
    this->mGate.setThreshold(static_cast<TypeParam>(LOUD));
    auto parts = input;
    for (std::span rest{parts}; !rest.empty();
         rest = rest.subspan(std::min<std::size_t>(BLOCK, rest.size())))
        this->process(rest.first(std::min<std::size_t>(BLOCK, rest.size())));
    for (std::uint32_t sample = 0; sample < SECOND; ++sample)
        ASSERT_NEAR(parts[sample], whole[sample], 1e-7);
}
