#include "DspAtoms/FeedbackDelayNetwork.h"

#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <span>

namespace NDspAtoms {
namespace {
/** The gain of a delay whose sound falls by 60 dB in this time. */
template <typename Scalar> Scalar decayGain(Scalar delaySeconds, Scalar decaySeconds) noexcept {
    constexpr auto SIXTY_DB = static_cast<Scalar>(0.001);
    return std::pow(SIXTY_DB, delaySeconds / decaySeconds);
}
} // namespace

template <typename Scalar>
void CFeedbackDelayNetwork<Scalar>::prepare(Scalar sampleRateHz,
                                            std::span<const std::uint32_t> delaysSamples) {
    assert(delaysSamples.size() >= CHANNELS);
    mSampleRateHz = sampleRateHz;
    mLines.resize(delaysSamples.size());
    mBlockSamples = std::min(std::ranges::min(delaysSamples), std::uint32_t{MAXIMUM_BLOCK});
    // Each channel hears half of the lines. Half of those are inverted, so that the sides differ.
    const auto outputGain =
        std::sqrt(static_cast<Scalar>(CHANNELS) / static_cast<Scalar>(mLines.size()));
    constexpr std::size_t INVERTED_BIT = CHANNELS;
    for (std::size_t index = 0; index < mLines.size(); ++index) {
        auto& line = mLines[index];
        line.mDelaySamples = delaysSamples[index];
        line.mDelay.prepare(line.mDelaySamples);
        line.mDamping.reset();
        line.mOutputGain = (index & INVERTED_BIT) != 0 ? -outputGain : outputGain;
    }
}

template <typename Scalar>
void CFeedbackDelayNetwork<Scalar>::setDecay(sDecayTimes<Scalar> times) noexcept {
    assert(times.mHighSeconds <= times.mLowSeconds);
    for (auto& line : mLines) {
        const auto delaySeconds = static_cast<Scalar>(line.mDelaySamples) / mSampleRateHz;
        line.mGain = decayGain(delaySeconds, times.mLowSeconds);
        line.mDamping.setPole(
            dampingPole(decayGain(delaySeconds, times.mHighSeconds) / line.mGain));
    }
}

template <typename Scalar> void CFeedbackDelayNetwork<Scalar>::reset() noexcept {
    for (auto& line : mLines) {
        line.mDelay.reset();
        line.mDamping.reset();
    }
}

template <typename Scalar>
void CFeedbackDelayNetwork<Scalar>::process(std::span<Scalar* const> channels,
                                            std::uint32_t sampleCount) noexcept {
    assert(channels.size() == CHANNELS);
    for (std::uint32_t start = 0; start < sampleCount; start += mBlockSamples) {
        const std::size_t count = std::min(mBlockSamples, sampleCount - start);
        processBlock(
            {std::span{channels[0] + start, count}, std::span{channels[1] + start, count}});
    }
}

template <typename Scalar>
void CFeedbackDelayNetwork<Scalar>::processBlock(
    const std::array<std::span<Scalar>, CHANNELS>& channels) noexcept {
    const auto count = channels[0].size();
    tBlock sum{};
    std::array<tBlock, CHANNELS> outputs{};
    for (std::size_t index = 0; index < mLines.size(); ++index) {
        auto& line = mLines[index];
        const auto samples = std::span{line.mSamples}.first(count);
        line.mDelay.read(line.mDelaySamples, samples);
        line.mDamping.process(samples);
        auto& output = outputs[index & (CHANNELS - 1)];
        for (std::size_t sample = 0; sample < count; ++sample) {
            samples[sample] *= line.mGain;
            sum[sample] += samples[sample];
            output[sample] += line.mOutputGain * samples[sample];
        }
    }
    // A Householder reflection: it keeps the energy, mixes every line into every other, and needs
    // only one sum. See Jot and Chaigne, "Digital delay networks for designing artificial
    // reverberators", AES preprint 3030, 1991.
    const auto reflection = Scalar{-2} / static_cast<Scalar>(mLines.size());
    for (std::size_t index = 0; index < mLines.size(); ++index) {
        auto& line = mLines[index];
        const auto input = channels[index & (CHANNELS - 1)];
        for (std::size_t sample = 0; sample < count; ++sample)
            line.mSamples[sample] += reflection * sum[sample] + input[sample];
        line.mDelay.write(std::span<const Scalar>{line.mSamples}.first(count));
    }
    for (std::size_t channel = 0; channel < CHANNELS; ++channel)
        std::copy_n(outputs[channel].begin(), count, channels[channel].begin());
}

template class CFeedbackDelayNetwork<float>;
template class CFeedbackDelayNetwork<double>;
} // namespace NDspAtoms
