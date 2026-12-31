#include "DspAtoms/OversamplingCascade.h"

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstddef>
#include <cstdint>
#include <gtest/gtest.h>
#include <numbers>
#include <span>
#include <vector>

namespace {
template <typename Scalar> class OversamplingCascade : public testing::Test {
  protected:
    using tCascade = NDspAtoms::COversamplingCascade<Scalar>;

    // The round trip of an impulse, in blocks of the given length.
    static std::vector<Scalar> impulseResponse(tCascade& cascade, std::size_t blockSize) {
        constexpr std::size_t SAMPLE_COUNT = 512;
        std::vector<Scalar> samples(SAMPLE_COUNT);
        samples[0] = Scalar{1};
        for (std::size_t start = 0; start < SAMPLE_COUNT; start += blockSize) {
            const auto block =
                std::span{samples}.subspan(start, std::min(blockSize, SAMPLE_COUNT - start));
            EXPECT_EQ(cascade.upsample(block).size(), cascade.factor() * block.size());
            cascade.downsample(block);
        }
        return samples;
    }
};
using tScalars = testing::Types<float, double>;
TYPED_TEST_SUITE(OversamplingCascade, tScalars);
} // namespace

TYPED_TEST(OversamplingCascade, RoundTripOnlyDelays) {
    constexpr double SAMPLE_RATE_HZ = 44100.0, TOLERANCE = 0.002;
    for (const std::uint32_t factor : {1U, 2U, 4U, 8U}) {
        typename TestFixture::tCascade cascade;
        cascade.setFactor(factor);
        EXPECT_EQ(cascade.factor(), factor);
        const auto response = this->impulseResponse(cascade, cascade.MAX_BLOCK_SAMPLES);
        for (const auto frequencyHz : {100.0, 5000.0, 15000.0, 20000.0}) {
            const auto step = -2.0 * std::numbers::pi * frequencyHz / SAMPLE_RATE_HZ;
            std::complex<double> sum;
            for (std::size_t sample = 0; sample < response.size(); ++sample)
                sum += static_cast<double>(response[sample]) *
                       std::polar(1.0,
                                  step * (static_cast<double>(sample) - cascade.latencySamples()));
            EXPECT_NEAR(std::abs(sum - 1.0), 0.0, TOLERANCE) << factor << " " << frequencyHz;
        }
    }
}

TYPED_TEST(OversamplingCascade, BlockLengthDoesNotChangeTheSound) {
    for (const std::uint32_t factor : {2U, 4U, 8U}) {
        typename TestFixture::tCascade cascade;
        cascade.setFactor(factor);
        const auto expected = this->impulseResponse(cascade, cascade.MAX_BLOCK_SAMPLES);
        for (const std::size_t blockSize : {1, 7, 33}) {
            cascade.reset();
            const auto actual = this->impulseResponse(cascade, blockSize);
            for (std::size_t sample = 0; sample < expected.size(); ++sample)
                ASSERT_NEAR(actual[sample], expected[sample], 1e-6) << factor << " " << blockSize;
        }
    }
}
