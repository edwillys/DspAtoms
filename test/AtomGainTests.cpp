#include "DspAtoms/AtomGain.h"

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <gtest/gtest.h>
#include <vector>

namespace {
constexpr double SAMPLE_RATE_HZ = 1000.0;
constexpr double RAMP_SECONDS = 0.1;
constexpr std::uint32_t RAMP_SAMPLES = 100; // More than one part of the ramp.
constexpr std::uint32_t SAMPLE_COUNT = 150;
constexpr double TOLERANCE = 1e-5;

template <typename Scalar> class AtomGain : public testing::Test {
  protected:
    static constexpr auto TARGET = Scalar{3};
    static constexpr auto LEFT = Scalar{2}, RIGHT = Scalar{-1};

    AtomGain() {
        mGain.prepare(static_cast<Scalar>(SAMPLE_RATE_HZ));
        mGain.setRampSeconds(static_cast<Scalar>(RAMP_SECONDS));
    }

    void process(std::uint32_t sampleCount) {
        const std::array channels{mLeft.data(), mRight.data()};
        mGain.process(channels, sampleCount);
    }

    // From 1 to the target in equal steps.
    static Scalar expectedGain(std::uint32_t sample) {
        const auto steps = static_cast<Scalar>(std::min(sample + 1, RAMP_SAMPLES));
        return Scalar{1} + (TARGET - Scalar{1}) * steps / static_cast<Scalar>(RAMP_SAMPLES);
    }

    std::vector<Scalar> mLeft = std::vector<Scalar>(SAMPLE_COUNT, LEFT);
    std::vector<Scalar> mRight = std::vector<Scalar>(SAMPLE_COUNT, RIGHT);
    NDspAtoms::CAtomGain<Scalar> mGain;
};
using tScalars = testing::Types<float, double>;
TYPED_TEST_SUITE(AtomGain, tScalars);
} // namespace

TYPED_TEST(AtomGain, GlidesOnAllChannelsAndThenStays) {
    this->mGain.setGain(this->TARGET);
    this->process(SAMPLE_COUNT);
    for (std::uint32_t sample = 0; sample < SAMPLE_COUNT; ++sample) {
        ASSERT_NEAR(this->mLeft[sample], this->LEFT * this->expectedGain(sample), TOLERANCE);
        ASSERT_NEAR(this->mRight[sample], this->RIGHT * this->expectedGain(sample), TOLERANCE);
    }
    EXPECT_FALSE(this->mGain.isGliding());
}

TYPED_TEST(AtomGain, SameGainDoesNotRestartTheRamp) {
    this->mGain.setGain(this->TARGET);
    this->process(RAMP_SAMPLES / 2);
    this->mGain.setGain(this->TARGET);
    EXPECT_NEAR(this->mGain.gain(), this->expectedGain(RAMP_SAMPLES / 2 - 1), TOLERANCE);
    EXPECT_EQ(this->mGain.target(), this->TARGET);
    EXPECT_EQ(this->mGain.remainingSamples(), RAMP_SAMPLES / 2);
}

TYPED_TEST(AtomGain, ResetEndsTheGlide) {
    this->mGain.setGain(this->TARGET);
    this->mGain.reset();
    this->process(1);
    EXPECT_EQ(this->mLeft[0], this->LEFT * this->TARGET);
}
