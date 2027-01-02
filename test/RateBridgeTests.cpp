#include "DspAtoms/RateBridge.h"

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
using NDspAtoms::sResamplingRatio;

template <typename Scalar> class RateBridge : public testing::Test {
  protected:
    using tStereo = std::array<std::vector<Scalar>, 2>;
    static constexpr std::size_t COUNT = 4000;

    static Scalar wave(std::size_t channel, double sample) {
        constexpr std::array CYCLES{0.01, 0.023};
        return static_cast<Scalar>(std::sin(2.0 * std::numbers::pi * CYCLES.at(channel) * sample));
    }

    /** Halves the signal at the other rate. */
    tStereo run(std::uint32_t blockSamples) {
        tStereo signal{std::vector<Scalar>(COUNT), std::vector<Scalar>(COUNT)};
        for (std::size_t channel = 0; channel < signal.size(); ++channel)
            for (std::size_t sample = 0; sample < COUNT; ++sample)
                signal[channel][sample] = wave(channel, static_cast<double>(sample));
        mInnerSamples = 0;
        for (std::uint32_t start = 0; start < COUNT; start += blockSamples) {
            const std::array channels{signal[0].data() + start, signal[1].data() + start};
            const auto count = std::min(blockSamples, static_cast<std::uint32_t>(COUNT) - start);
            mBridge.process(channels, count, [&](auto inner, std::uint32_t innerCount) {
                mInnerSamples += innerCount;
                for (auto* const samples : inner)
                    for (auto& sample : std::span{samples, innerCount})
                        sample /= Scalar{2};
            });
        }
        return signal;
    }

    NDspAtoms::CRateBridge<Scalar> mBridge;
    std::size_t mInnerSamples{};
};
using tScalars = testing::Types<float, double>;
TYPED_TEST_SUITE(RateBridge, tScalars);
} // namespace

TYPED_TEST(RateBridge, ReturnsTheSignalAtEveryRatioAndBlockLength) {
    constexpr double TOLERANCE = 1e-4;
    for (std::uint32_t up = 1; up <= 4; ++up)
        for (std::uint32_t down = 1; down <= 4; ++down) {
            this->mBridge.prepare({up, down});
            const auto expected = this->run(1);
            EXPECT_EQ(this->mInnerSamples, (this->COUNT * up + down - 1) / down);
            const auto latency = this->mBridge.latencySamples();
            EXPECT_EQ(latency == 0, up == down);
            EXPECT_EQ(this->mBridge.innerLatencySamples() * down, latency * up);
            for (std::size_t channel = 0; channel < 2; ++channel)
                for (std::size_t sample = std::size_t{2} * latency; sample < this->COUNT; ++sample)
                    ASSERT_NEAR(expected[channel][sample],
                                this->wave(channel, static_cast<double>(sample) - latency) / 2,
                                TOLERANCE)
                        << up << '/' << down;
            for (const std::uint32_t block : {5U, 64U, 333U}) {
                this->mBridge.reset();
                EXPECT_EQ(this->run(block), expected) << up << '/' << down << ' ' << block;
            }
        }
}

TYPED_TEST(RateBridge, FindsTheNearestRatio) {
    struct sCase {
        int mFromHz;
        int mWantedHz;
        sResamplingRatio mExpected;
    };
    constexpr std::array<sCase, 8> CASES{{{48000, 48000, {1, 1}},
                                          {44100, 48000, {1, 1}},
                                          {96000, 48000, {1, 2}},
                                          {88200, 48000, {1, 2}},
                                          {192000, 48000, {1, 4}},
                                          {48000, 32000, {2, 3}},
                                          {32000, 48000, {3, 2}},
                                          {8000, 48000, {4, 1}}}};
    for (const auto& test : CASES) {
        const auto ratio = NDspAtoms::nearestRatio(static_cast<TypeParam>(test.mFromHz),
                                                   static_cast<TypeParam>(test.mWantedHz));
        EXPECT_EQ(ratio.mUp, test.mExpected.mUp) << test.mFromHz;
        EXPECT_EQ(ratio.mDown, test.mExpected.mDown) << test.mFromHz;
    }
}
