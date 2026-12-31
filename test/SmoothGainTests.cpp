#include "DspAtoms/SmoothGain.h"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <gtest/gtest.h>
#include <span>
#include <vector>

namespace {
constexpr std::uint32_t RAMP_SAMPLES = 100; // More than one chunk.
constexpr std::size_t SAMPLE_COUNT = 150;
constexpr double TOLERANCE = 1e-5;

template <typename Scalar> class SmoothGain : public testing::Test {
  protected:
    static constexpr auto TARGET = Scalar{3};

    // From 1 to the target in equal steps.
    static Scalar expectedGain(std::size_t sample) {
        const auto steps = static_cast<Scalar>(std::min<std::size_t>(sample + 1, RAMP_SAMPLES));
        return Scalar{1} + (TARGET - Scalar{1}) * steps / static_cast<Scalar>(RAMP_SAMPLES);
    }

    std::vector<Scalar> mSamples = std::vector<Scalar>(SAMPLE_COUNT, Scalar{2});
    NDspAtoms::CSmoothGain<Scalar> mGain{Scalar{1}};
};
using tScalars = testing::Types<float, double>;
TYPED_TEST_SUITE(SmoothGain, tScalars);
} // namespace

TYPED_TEST(SmoothGain, GlidesAndThenStays) {
    this->mGain.setTarget(this->TARGET, RAMP_SAMPLES);
    this->mGain.multiply(this->mSamples);
    for (std::size_t sample = 0; sample < SAMPLE_COUNT; ++sample)
        ASSERT_NEAR(this->mSamples[sample], TypeParam{2} * this->expectedGain(sample), TOLERANCE);
    EXPECT_FALSE(this->mGain.isGliding());
}

TYPED_TEST(SmoothGain, SameTargetDoesNotRestartTheRamp) {
    const std::span samples{this->mSamples};
    this->mGain.setTarget(this->TARGET, RAMP_SAMPLES);
    this->mGain.multiply(samples.first(RAMP_SAMPLES / 2));
    this->mGain.setTarget(this->TARGET, RAMP_SAMPLES);
    EXPECT_EQ(this->mGain.remainingSamples(), RAMP_SAMPLES / 2);
}

TYPED_TEST(SmoothGain, MixReplacesTheSamplesAtOne) {
    const std::vector<TypeParam> alternate(SAMPLE_COUNT, TypeParam{5});
    this->mGain.mix(this->mSamples, alternate);
    EXPECT_EQ(this->mSamples, alternate);
    this->mSamples.assign(SAMPLE_COUNT, TypeParam{2});
    this->mGain.setTarget(TypeParam{0}, RAMP_SAMPLES);
    this->mGain.mix(this->mSamples, alternate);
    EXPECT_NEAR(this->mSamples[RAMP_SAMPLES / 2 - 1], 3.5, TOLERANCE);
    EXPECT_EQ(this->mSamples.back(), TypeParam{2});
}
