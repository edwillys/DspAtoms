#include "DspAtoms/RateBridge.h"

#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstddef>
#include <cstdint>

namespace NDspAtoms {
template <typename Scalar>
// NOLINTNEXTLINE(bugprone-easily-swappable-parameters) - The names tell them apart.
sResamplingRatio nearestRatio(Scalar sampleRateHz, Scalar wantedRateHz) noexcept {
    constexpr auto MAX_FACTOR = CResampler<Scalar>::MAX_FACTOR;
    sResamplingRatio nearest;
    const auto distance = [&](sResamplingRatio ratio) {
        return std::fabs(std::log(sampleRateHz * static_cast<Scalar>(ratio.mUp) /
                                  (wantedRateHz * static_cast<Scalar>(ratio.mDown))));
    };
    for (std::uint32_t up = 1; up <= MAX_FACTOR; ++up)
        for (std::uint32_t down = 1; down <= MAX_FACTOR; ++down)
            if (distance({up, down}) < distance(nearest))
                nearest = {up, down};
    return nearest;
}

template <typename Scalar> void CRateBridge<Scalar>::prepare(sResamplingRatio ratio) {
    if (ratio.mUp != mRatio.mUp || ratio.mDown != mRatio.mDown) {
        mRatio = ratio;
        mEnter = CResampler<Scalar>{ratio, CHANNELS};
        mLeave = CResampler<Scalar>{sResamplingRatio{ratio.mDown, ratio.mUp}, CHANNELS};
    }
    reset();
}

template <typename Scalar> void CRateBridge<Scalar>::reset() noexcept {
    mEnter.reset();
    mLeave.reset();
    mWaiting = 0;
}

template <typename Scalar> std::uint32_t CRateBridge<Scalar>::latencySamples() const noexcept {
    return mEnter.latencyInputSamples() + mLeave.latencyOutputSamples();
}

template <typename Scalar> std::uint32_t CRateBridge<Scalar>::innerLatencySamples() const noexcept {
    return mEnter.latencyOutputSamples() + mLeave.latencyInputSamples();
}

template <typename Scalar>
std::uint32_t CRateBridge<Scalar>::enter(const tChannels& input, std::uint32_t count) noexcept {
    const std::array<const Scalar*, CHANNELS> inputs{input[0], input[1]};
    const std::array inner{mInner[0].data(), mInner[1].data()};
    return mEnter.process(inputs, count, inner);
}

template <typename Scalar>
void CRateBridge<Scalar>::leave(std::uint32_t innerCount, const tChannels& output,
                                std::uint32_t count) noexcept {
    const std::array<const Scalar*, CHANNELS> inner{mInner[0].data(), mInner[1].data()};
    const std::array outer{mOuter[0].data() + mWaiting, mOuter[1].data() + mWaiting};
    const auto available = mWaiting + mLeave.process(inner, innerCount, outer);
    // Both resamplers round their counts up, so there are always enough.
    assert(available >= count && available <= OUTER_SAMPLES);
    mWaiting = available - count;
    for (std::size_t channel = 0; channel < CHANNELS; ++channel) {
        auto* const samples = mOuter[channel].data();
        std::copy_n(samples, count, output[channel]);
        std::copy_n(samples + count, mWaiting, samples);
    }
}

template sResamplingRatio nearestRatio<float>(float, float) noexcept;
template sResamplingRatio nearestRatio<double>(double, double) noexcept;
template class CRateBridge<float>;
template class CRateBridge<double>;
} // namespace NDspAtoms
