#include "DspAtoms/AtomOpAmpStage.h"

#include "DspAtoms/AtomDiode.h"
#include "DspAtoms/LinearRamp.h"
#include "DspAtoms/Utils.h"

#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <optional>
#include <span>
#include <utility>

namespace NDspAtoms {
template <typename Scalar>
CAtomOpAmpStage<Scalar>::CAtomOpAmpStage(const sOpAmpLeg<Scalar>& leg,
                                         const std::optional<sDiodeModel>& feedbackDiodes,
                                         std::size_t channelCount)
    : mLeg(leg), mChannels(channelCount), mChunk(channelCount) {
    assert(leg.mResistanceOhm > Scalar{0} && leg.mCapacitanceF > Scalar{0});
    if (feedbackDiodes)
        mDiodes.emplace(*feedbackDiodes, channelCount);
    setFeedbackResistance(Scalar{0});
    prepare(DEFAULT_SAMPLE_RATE_HZ);
}

template <typename Scalar> void CAtomOpAmpStage<Scalar>::prepare(Scalar sampleRateHz) noexcept {
    // The trapezoidal rule.
    mCapacitorShare = Scalar{1} / (Scalar{1} + Scalar{2} * mLeg.mResistanceOhm *
                                                   mLeg.mCapacitanceF * sampleRateHz);
    mSampleRateHz = sampleRateHz;
    if (mDiodes)
        mDiodes->prepare(sampleRateHz);
    reset();
}

template <typename Scalar> void CAtomOpAmpStage<Scalar>::reset() noexcept {
    mLogGain.finish();
    if (mDiodes)
        mDiodes->reset();
    std::ranges::fill(mChannels, sChannel{});
}

template <typename Scalar>
void CAtomOpAmpStage<Scalar>::setFeedbackResistance(Scalar ohm) noexcept {
    // The gain needs the same limit as the diodes.
    const auto resistance = mDiodes ? std::min(ohm, CAtomDiode<Scalar>::MAX_RESISTANCE_OHM) : ohm;
    // Without any resistance, the gain is so small that it does not matter.
    const auto logGain = std::log(std::max(resistance, CAtomDiode<Scalar>::MIN_RESISTANCE_OHM) /
                                  mLeg.mResistanceOhm);
    if (isSameValue(logGain, mLogGain.target()))
        return;
    mLogGain.setTarget(logGain, samplesIn(DEFAULT_RAMP_SECONDS<Scalar>, mSampleRateHz));
    // An ideal op-amp sends the current of the leg through the feedback, whatever the diodes do.
    // Current times resistance in front of the resistor gives the same voltage across the diodes.
    if (mDiodes)
        mDiodes->setSettings({.mResistanceOhm = resistance});
}

template <typename Scalar>
void CAtomOpAmpStage<Scalar>::split(std::span<Scalar> samples, sChannel& channel) const noexcept {
    const auto dry = std::span{channel.mDry}.first(samples.size());
    std::ranges::copy(samples, dry.begin());
    auto capacitor = channel.mCapacitorVolt;
    for (auto& sample : samples) {
        const auto change = mCapacitorShare * (sample - capacitor);
        sample -= capacitor + change;
        capacitor += Scalar{2} * change;
    }
    channel.mCapacitorVolt = capacitor;
    if (!mDiodes)
        return;
    // As late as the diodes.
    for (auto& sample : dry)
        sample = (sample + std::exchange(channel.mLastInput, sample)) / Scalar{2};
}

template <typename Scalar>
void CAtomOpAmpStage<Scalar>::applyGain(tChannels channels, std::uint32_t sampleCount) noexcept {
    std::array<Scalar, CHUNK_SAMPLES> gains;
    const auto gliding = std::min(sampleCount, mLogGain.remainingSamples());
    const auto glide = std::span{gains}.first(gliding);
    mLogGain.advance(glide);
    std::ranges::transform(glide, glide.begin(), [](Scalar logGain) { return std::exp(logGain); });
    const auto steady = std::exp(mLogGain.value());
    for (auto* const channel : channels) {
        for (std::uint32_t sample = 0; sample < gliding; ++sample)
            channel[sample] *= gains[sample];
        for (std::uint32_t sample = gliding; sample < sampleCount; ++sample)
            channel[sample] *= steady;
    }
}

template <typename Scalar>
void CAtomOpAmpStage<Scalar>::processChunk(tChannels channels, std::uint32_t sampleCount) noexcept {
    for (std::size_t index = 0; index < channels.size(); ++index)
        split({channels[index], sampleCount}, mChannels[index]);
    applyGain(channels, sampleCount);
    if (mDiodes)
        mDiodes->process(channels, sampleCount);
    for (std::size_t index = 0; index < channels.size(); ++index)
        for (std::uint32_t sample = 0; sample < sampleCount; ++sample)
            channels[index][sample] += mChannels[index].mDry[sample];
}

template <typename Scalar>
void CAtomOpAmpStage<Scalar>::process(tChannels channels, std::uint32_t sampleCount) noexcept {
    assert(channels.size() <= mChannels.size());
    const auto chunk = std::span{mChunk}.first(channels.size());
    for (std::uint32_t start = 0; start < sampleCount; start += CHUNK_SAMPLES) {
        std::ranges::transform(channels, chunk.begin(),
                               [start](Scalar* channel) { return channel + start; });
        processChunk(chunk, std::min(CHUNK_SAMPLES, sampleCount - start));
    }
}

template class CAtomOpAmpStage<float>;
template class CAtomOpAmpStage<double>;
} // namespace NDspAtoms
