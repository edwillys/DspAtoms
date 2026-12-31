#include "DspAtoms/Crossfader.h"

#include <cstddef>
#include <gtest/gtest.h>
#include <vector>

namespace {
constexpr double SAMPLE_RATE_HZ = 5000.0;
constexpr std::size_t RAMP_SAMPLES = 100; // 20 ms, and more than one part of the ramp.
constexpr std::size_t SAMPLE_COUNT = 150;
constexpr double TOLERANCE = 1e-5;

template <typename Scalar> class Crossfader : public testing::Test {
  protected:
    static constexpr auto FIRST = Scalar{2}, SECOND = Scalar{5};

    std::vector<Scalar> mSamples = std::vector<Scalar>(SAMPLE_COUNT, FIRST);
    std::vector<Scalar> mAlternate = std::vector<Scalar>(SAMPLE_COUNT, SECOND);
    NDspAtoms::CCrossfader<Scalar> mCrossfader{Scalar{1}};
};
using tScalars = testing::Types<float, double>;
TYPED_TEST_SUITE(Crossfader, tScalars);
} // namespace

TYPED_TEST(Crossfader, ReplacesTheSamplesAtOne) {
    this->mCrossfader.process(this->mSamples, this->mAlternate);
    EXPECT_EQ(this->mSamples, this->mAlternate);
}

TYPED_TEST(Crossfader, GlidesBackToTheSamples) {
    this->mCrossfader.prepare(static_cast<TypeParam>(SAMPLE_RATE_HZ));
    this->mCrossfader.setBlend(TypeParam{0});
    EXPECT_EQ(this->mCrossfader.remainingSamples(), RAMP_SAMPLES);
    this->mCrossfader.process(this->mSamples, this->mAlternate);
    EXPECT_NEAR(this->mSamples[RAMP_SAMPLES / 2 - 1], (this->FIRST + this->SECOND) / 2, TOLERANCE);
    EXPECT_EQ(this->mSamples.back(), this->FIRST);
    EXPECT_FALSE(this->mCrossfader.isGliding());
}
