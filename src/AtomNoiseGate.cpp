#include "DspAtoms/AtomNoiseGate.h"

#include "DspAtoms/Utils.h"

#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <span>

namespace NDspAtoms {
template <typename Scalar>
CAtomNoiseGate<Scalar>::CAtomNoiseGate(const sNoiseGateResponse<Scalar>& response) noexcept
    : mResponse(response), mExponent(response.mRatio - Scalar{1}) {
    prepare(DEFAULT_SAMPLE_RATE_HZ);
}

template <typename Scalar> void CAtomNoiseGate<Scalar>::prepare(Scalar sampleRateHz) noexcept {
    constexpr auto SECONDS_PER_MS = static_cast<Scalar>(0.001);
    mSampleRateHz = sampleRateHz;
    mAttackStep = smoothingStep(mResponse.mAttackMs * SECONDS_PER_MS, sampleRateHz);
    mReleaseStep = smoothingStep(mResponse.mReleaseMs * SECONDS_PER_MS, sampleRateHz);
    mHoldSamples = samplesIn(mResponse.mHoldMs * SECONDS_PER_MS, sampleRateHz);
    reset();
}

template <typename Scalar> void CAtomNoiseGate<Scalar>::reset() noexcept {
    mThreshold.finish();
    mLevel = Scalar{0};
    mRemainingHold = 0;
}

template <typename Scalar> bool CAtomNoiseGate<Scalar>::isOff() const noexcept {
    return mThreshold.remainingSamples() == 0 && mThreshold.value() <= Scalar{0};
}

template <typename Scalar> void CAtomNoiseGate<Scalar>::setThreshold(Scalar threshold) noexcept {
    assert(threshold >= Scalar{0});
    if (isSameValue(threshold, mThreshold.target()))
        return;
    if (isOff()) {
        // Nothing followed the level so far. An open gate closes without a click.
        mLevel = threshold;
        mRemainingHold = mHoldSamples;
    }
    mThreshold.setTarget(threshold, samplesIn(DEFAULT_RAMP_SECONDS<Scalar>, mSampleRateHz));
}

template <typename Scalar>
void CAtomNoiseGate<Scalar>::followLevel(std::span<Scalar> peaks) noexcept {
    for (auto& peak : peaks) {
        if (peak >= mLevel) {
            mLevel += mAttackStep * (peak - mLevel);
            mRemainingHold = mHoldSamples;
        } else if (mRemainingHold > 0) {
            --mRemainingHold;
        } else {
            mLevel += mReleaseStep * (peak - mLevel);
        }
        peak = mLevel;
    }
}

template <typename Scalar>
Scalar CAtomNoiseGate<Scalar>::gainAt(Scalar levelOverThreshold) const noexcept {
    return std::pow(std::min(levelOverThreshold, Scalar{1}), mExponent);
}

template <typename Scalar>
bool CAtomNoiseGate<Scalar>::convertToGains(std::span<Scalar> levels) noexcept {
    if (mThreshold.remainingSamples() > 0) {
        // The ramp to a gate that is off ends at zero.
        constexpr auto LOWEST_THRESHOLD = std::numeric_limits<Scalar>::min();
        std::array<Scalar, CHUNK_SAMPLES> buffer;
        const auto thresholds = std::span{buffer}.first(levels.size());
        mThreshold.advance(thresholds);
        for (std::size_t sample = 0; sample < levels.size(); ++sample)
            levels[sample] =
                gainAt(levels[sample] / std::max(thresholds[sample], LOWEST_THRESHOLD));
        return true;
    }
    // The usual case: somebody plays, and the gate is open.
    if (std::ranges::min(levels) >= mThreshold.value())
        return false;
    const auto perThreshold = Scalar{1} / mThreshold.value();
    for (auto& level : levels)
        level = gainAt(perThreshold * level);
    return true;
}

template <typename Scalar>
void CAtomNoiseGate<Scalar>::processChunk(tChannels channels, std::size_t start,
                                          std::size_t sampleCount) noexcept {
    std::array<Scalar, CHUNK_SAMPLES> buffer{};
    const auto values = std::span{buffer}.first(sampleCount);
    for (const auto* const channel : channels)
        for (std::size_t sample = 0; sample < sampleCount; ++sample)
            values[sample] = std::max(values[sample], std::abs(channel[start + sample]));
    followLevel(values);
    if (!convertToGains(values))
        return;
    for (auto* const channel : channels)
        for (std::size_t sample = 0; sample < sampleCount; ++sample)
            channel[start + sample] *= values[sample];
}

template <typename Scalar>
void CAtomNoiseGate<Scalar>::process(tChannels channels, std::uint32_t sampleCount) noexcept {
    for (std::size_t start = 0; start < sampleCount && !isOff(); start += CHUNK_SAMPLES)
        processChunk(channels, start, std::min(CHUNK_SAMPLES, sampleCount - start));
}

template class CAtomNoiseGate<float>;
template class CAtomNoiseGate<double>;
} // namespace NDspAtoms
