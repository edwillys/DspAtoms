#include "DspAtoms/filter/AtomAnalogPhaseEq.h"

#include "DspAtoms/MidSide.h"

#include <algorithm>
#include <complex>
#include <numbers>
#include <span>

namespace NDspAtoms {
template <typename Scalar>
CAtomAnalogPhaseEq<Scalar>::CAtomAnalogPhaseEq(std::uint32_t bandCount,
                                               const sEqLimits<Scalar>& limits)
    : mEq(bandCount, limits), mAnalogEq(bandCount, limits), mBands(bandCount),
      mMinimumFrequencyHz(limits.mMinimumFrequencyHz) {}

template <typename Scalar> void CAtomAnalogPhaseEq<Scalar>::prepare(Scalar sampleRateHz) noexcept {
    // High enough for the filters to be exact up to the highest audible frequency.
    constexpr Scalar ANALOG_OVERSAMPLING = Scalar{1024};
    mSampleRateHz = std::max(sampleRateHz, Scalar{1});
    mEq.prepare(mSampleRateHz * Scalar{ANALOG_PHASE_OVERSAMPLING});
    mAnalogEq.prepare(mSampleRateHz * ANALOG_OVERSAMPLING);
    for (auto& band : mBands)
        band.mLeadChanged = true;
    mChangedLeads = mBands.size();
    reset();
}

template <typename Scalar>
void CAtomAnalogPhaseEq<Scalar>::upsample(sResampler& resampler, std::span<const Scalar> input,
                                          std::span<Scalar> output) noexcept {
    std::array<Scalar, std::size_t{CHUNK_SAMPLES} * 2> buffer;
    const auto doubled = std::span<Scalar>{buffer}.first(input.size() * 2);
    resampler.mFirst.upsample2x(input, doubled);
    resampler.mSecond.upsample2x(doubled, output);
}

template <typename Scalar>
void CAtomAnalogPhaseEq<Scalar>::downsample(sResampler& resampler, std::span<const Scalar> input,
                                            std::span<Scalar> output) noexcept {
    std::array<Scalar, std::size_t{CHUNK_SAMPLES} * 2> buffer;
    const auto doubled = std::span<Scalar>{buffer}.first(output.size() * 2);
    resampler.mSecond.downsample2x(input, doubled);
    resampler.mFirst.downsample2x(doubled, output);
}

template <typename Scalar>
void CAtomAnalogPhaseEq<Scalar>::process(tChannels channels, std::uint32_t sampleCount) noexcept {
    const auto channelCount = std::min(channels.size(), mResamplers.size());
    if (channelCount == 0)
        return;
    std::array<Scalar*, CHANNEL_COUNT> pointers{};
    std::transform(mOversampled.begin(), mOversampled.end(), pointers.begin(),
                   [](auto& samples) { return samples.data(); });
    const auto oversampled = std::span{pointers}.first(channelCount);
    if (!mRunning)
        updateLeads(mBands.size());
    mRunning = true;
    for (std::uint32_t start = 0; start < sampleCount; start += CHUNK_SAMPLES) {
        const auto length = std::min(CHUNK_SAMPLES, sampleCount - start);
        const auto highLength = length * ANALOG_PHASE_OVERSAMPLING;
        for (std::size_t channel = 0; channel < channelCount; ++channel)
            upsample(mResamplers[channel], {channels[channel] + start, length},
                     {oversampled[channel], highLength});
        mEq.process(oversampled, highLength);
        updateLeads(1);
        compensateLead(oversampled, highLength);
        for (std::size_t channel = 0; channel < channelCount; ++channel)
            downsample(mResamplers[channel], {oversampled[channel], highLength},
                       {channels[channel] + start, length});
    }
}

template <typename Scalar>
void CAtomAnalogPhaseEq<Scalar>::setBand(std::uint32_t slot,
                                         const sBandSettings<Scalar>& settings) noexcept {
    if (mBands[slot].mSettings == settings)
        return;
    mEq.setBand(slot, settings, mRunning);
    markChanged(slot, settings);
}

template <typename Scalar>
void CAtomAnalogPhaseEq<Scalar>::takeBand(std::uint32_t slot,
                                          const CAtomAnalogPhaseEq& source) noexcept {
    const auto& settings = source.mBands[slot].mSettings;
    if (mBands[slot].mSettings == settings)
        return;
    mEq.takeBand(slot, source.mEq, mRunning);
    markChanged(slot, settings);
}

template <typename Scalar>
void CAtomAnalogPhaseEq<Scalar>::markChanged(std::uint32_t slot,
                                             const sBandSettings<Scalar>& settings) noexcept {
    auto& band = mBands[slot];
    band.mSettings = settings;
    mChangedLeads += band.mLeadChanged ? 0 : 1;
    band.mLeadChanged = true;
}

template <typename Scalar>
void CAtomAnalogPhaseEq<Scalar>::updateLeads(std::size_t limit) noexcept {
    if (mChangedLeads == 0)
        return;
    for (std::uint32_t slot = 0; slot < mBands.size() && limit != 0; ++slot) {
        auto& band = mBands[slot];
        if (!band.mLeadChanged)
            continue;
        band.mLeadSamples = leadSamples(slot, band.mSettings);
        band.mLeadChanged = false;
        --mChangedLeads;
        --limit;
    }
    updateDelays();
}

template <typename Scalar>
Scalar CAtomAnalogPhaseEq<Scalar>::leadSamples(std::uint32_t slot,
                                               const sBandSettings<Scalar>& settings) noexcept {
    // The lead of these shapes changes sign at the centre, so no single delay reduces it.
    const auto symmetric =
        settings.mShape == eBandShape::NOTCH || settings.mShape == eBandShape::ALL_PASS;
    if (symmetric || !settings.mUsed || settings.mBypassed)
        return Scalar{0};
    constexpr Scalar MAX_PROBE_HZ = Scalar{16000};
    const auto probeHz = std::clamp(settings.mFrequencyHz, mMinimumFrequencyHz, MAX_PROBE_HZ);
    mAnalogEq.setBand(slot, settings);
    const auto digital = mEq.getBandResponse(mEq.makeResponsePoint(probeHz), slot);
    const auto analog = mAnalogEq.getBandResponse(mAnalogEq.makeResponsePoint(probeHz), slot);
    const auto cycles = std::arg(digital / analog) / (Scalar{2} * std::numbers::pi_v<Scalar>);
    return cycles * mSampleRateHz * Scalar{ANALOG_PHASE_OVERSAMPLING} / probeHz;
}

template <typename Scalar> void CAtomAnalogPhaseEq<Scalar>::updateDelays() noexcept {
    mLeftRightDelays.fill(Scalar{ANALOG_PHASE_OVERSAMPLING});
    mMidSideDelays.fill(Scalar{ANALOG_PHASE_OVERSAMPLING});
    for (const auto& band : mBands) {
        const auto lead = band.mLeadSamples;
        const auto placement = band.mSettings.mPlacement;
        const auto midSide = placement == eBandPlacement::MID || placement == eBandPlacement::SIDE;
        auto& delays = midSide ? mMidSideDelays : mLeftRightDelays;
        delays[placementChannel(placement)] += lead;
        if (placement == eBandPlacement::STEREO)
            delays[1] += lead;
    }
}

template <typename Scalar>
void CAtomAnalogPhaseEq<Scalar>::compensateLead(std::span<Scalar* const> channels,
                                                std::uint32_t sampleCount) noexcept {
    for (std::size_t channel = 0; channel < channels.size(); ++channel)
        mLeftRightLines[channel].process({channels[channel], sampleCount},
                                         mLeftRightDelays[channel]);
    if (channels.size() < CHANNEL_COUNT) {
        mMidSideLines[0].process({channels[0], sampleCount}, mMidSideDelays[0]);
        return;
    }
    const std::span<Scalar> first{channels[0], sampleCount};
    const std::span<Scalar> second{channels[1], sampleCount};
    encodeMidSide(first, second);
    mMidSideLines[0].process(first, mMidSideDelays[0]);
    mMidSideLines[1].process(second, mMidSideDelays[1]);
    decodeMidSide(first, second);
}

template <typename Scalar> void CAtomAnalogPhaseEq<Scalar>::reset() noexcept {
    mEq.reset();
    mResamplers = {};
    for (auto* lines : {&mLeftRightLines, &mMidSideLines})
        for (auto& line : *lines)
            line.reset();
    mRunning = false;
}

template <typename Scalar>
Scalar CAtomAnalogPhaseEq<Scalar>::getMagnitude(Scalar frequencyHz) const noexcept {
    return mEq.getMagnitude(frequencyHz);
}

template <typename Scalar>
std::uint32_t CAtomAnalogPhaseEq<Scalar>::latencySamples() const noexcept {
    return ANALOG_PHASE_LATENCY_SAMPLES;
}

template class CAtomAnalogPhaseEq<float>;
template class CAtomAnalogPhaseEq<double>;
} // namespace NDspAtoms
