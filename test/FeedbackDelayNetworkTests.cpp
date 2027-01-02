#include "DspAtoms/FeedbackDelayNetwork.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <gtest/gtest.h>
#include <span>
#include <vector>

namespace {
using NDspAtoms::sDecayTimes;
constexpr double RATE_HZ = 8000.0;
constexpr std::array<std::uint32_t, 8> DELAYS{241, 283, 331, 379, 431, 487, 547, 601};

template <typename Scalar> class FeedbackDelayNetwork : public testing::Test {
  protected:
    using tStereo = std::array<std::vector<Scalar>, 2>;

    /** The answer to an impulse at the left input. */
    static tStereo impulseResponse(NDspAtoms::CFeedbackDelayNetwork<Scalar>& network,
                                   double seconds, std::uint32_t blockSamples) {
        const auto count = static_cast<std::uint32_t>(seconds * RATE_HZ);
        tStereo signal{std::vector<Scalar>(count), std::vector<Scalar>(count)};
        signal[0][0] = Scalar{1};
        for (std::uint32_t start = 0; start < count; start += blockSamples) {
            const std::array channels{signal[0].data() + start, signal[1].data() + start};
            network.process(channels, std::min(blockSamples, count - start));
        }
        return signal;
    }

    static double level(const tStereo& signal, double startSeconds, double stopSeconds) {
        double energy = 0.0;
        for (const auto& channel : signal)
            for (auto sample = static_cast<std::size_t>(startSeconds * RATE_HZ);
                 sample < std::min(static_cast<std::size_t>(stopSeconds * RATE_HZ), channel.size());
                 ++sample)
                energy += static_cast<double>(channel[sample]) * channel[sample];
        return 10.0 * std::log10(energy);
    }

    NDspAtoms::CFeedbackDelayNetwork<Scalar> mNetwork;
};
using tScalars = testing::Types<float, double>;
TYPED_TEST_SUITE(FeedbackDelayNetwork, tScalars);
} // namespace

TYPED_TEST(FeedbackDelayNetwork, FallsBySixtyDecibelsInTheDecayTime) {
    constexpr auto DECAY_SECONDS = 1.5;
    for (const std::size_t lines : {std::size_t{2}, std::size_t{4}, DELAYS.size()}) {
        this->mNetwork.prepare(TypeParam{RATE_HZ}, std::span{DELAYS}.first(lines));
        this->mNetwork.setDecay({TypeParam{DECAY_SECONDS}, TypeParam{DECAY_SECONDS}});
        const auto signal = this->impulseResponse(this->mNetwork, 2.5, 512);
        const auto fall = this->level(signal, 0.4, 0.9) -
                          this->level(signal, 0.4 + DECAY_SECONDS, 0.9 + DECAY_SECONDS);
        EXPECT_NEAR(fall, 60.0, 1.0) << lines;
        EXPECT_GT(this->level({signal[1], signal[1]}, 0.0, 0.5), -20.0) << "Both sides sound.";
        EXPECT_NE(signal[0], signal[1]);
    }
}

TYPED_TEST(FeedbackDelayNetwork, HighFrequenciesFallFaster) {
    this->mNetwork.prepare(TypeParam{RATE_HZ}, DELAYS);
    this->mNetwork.setDecay({TypeParam{2}, static_cast<TypeParam>(0.25)});
    auto signal = this->impulseResponse(this->mNetwork, 1.0, 64);
    // Without low frequencies, almost nothing is left.
    const auto early = this->level(signal, 0.0, 0.2);
    const auto late = this->level(signal, 0.8, 1.0);
    for (auto& channel : signal)
        for (auto sample = channel.size() - 1; sample > 0; --sample)
            channel[sample] = (channel[sample] - channel[sample - 1]) / 2;
    EXPECT_GT(early - this->level(signal, 0.0, 0.2), 0.0);
    EXPECT_GT(late - this->level(signal, 0.8, 1.0), early - this->level(signal, 0.0, 0.2) + 6.0);
}

TYPED_TEST(FeedbackDelayNetwork, BlockLengthsDoNotChangeTheOutputAndResetClearsIt) {
    this->mNetwork.prepare(TypeParam{RATE_HZ}, DELAYS);
    this->mNetwork.setDecay({TypeParam{1}, static_cast<TypeParam>(0.5)});
    const auto expected = this->impulseResponse(this->mNetwork, 0.5, 1);
    for (const std::uint32_t block : {7U, 64U, 1000U}) {
        this->mNetwork.reset();
        EXPECT_EQ(this->impulseResponse(this->mNetwork, 0.5, block), expected);
    }
}

TYPED_TEST(FeedbackDelayNetwork, EveryLineFeedsBothSidesAlike) {
    // So close together that the sound of each round stays apart from the next.
    constexpr std::array<std::uint32_t, 16> CLOSE{400, 403, 409, 413, 419, 421, 431, 433,
                                                  439, 443, 449, 457, 461, 463, 467, 479};
    this->mNetwork.prepare(TypeParam{RATE_HZ}, CLOSE);
    this->mNetwork.setDecay({TypeParam{2}, TypeParam{2}});
    const auto signal = this->impulseResponse(this->mNetwork, 0.2, 64);
    constexpr auto START = 2.0 * CLOSE.front() / RATE_HZ, STOP = 2.0 * CLOSE.back() / RATE_HZ;
    EXPECT_NEAR(this->level({signal[0], {}}, START, STOP),
                this->level({signal[1], {}}, START, STOP), 3.0);
}

TYPED_TEST(FeedbackDelayNetwork, KeepsItsDecayForOtherDelays) {
    const sDecayTimes<TypeParam> decay{TypeParam{1}, static_cast<TypeParam>(0.5)};
    this->mNetwork.prepare(TypeParam{RATE_HZ}, DELAYS);
    this->mNetwork.setDecay(decay);
    const auto expected = this->impulseResponse(this->mNetwork, 0.5, 64);
    NDspAtoms::CFeedbackDelayNetwork<TypeParam> other;
    other.setDecay(decay);
    other.prepare(TypeParam{RATE_HZ}, std::span{DELAYS}.last(4));
    other.prepare(TypeParam{RATE_HZ}, DELAYS);
    EXPECT_EQ(this->impulseResponse(other, 0.5, 64), expected);
}
