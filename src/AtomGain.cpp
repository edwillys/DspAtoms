#include "DspAtoms/AtomGain.h"

#include "DspAtoms/Utils.h"

#include <cstddef>
#include <cstdint>
#include <span>

namespace NDspAtoms {
template <typename Scalar> CAtomGain<Scalar>::CAtomGain(Scalar gain) noexcept : mGain(gain) {}

template <typename Scalar> void CAtomGain<Scalar>::prepare(Scalar sampleRateHz) noexcept {
    mSampleRateHz = sampleRateHz;
    reset();
}

template <typename Scalar> void CAtomGain<Scalar>::reset() noexcept {
    mGain.finish();
}

template <typename Scalar> void CAtomGain<Scalar>::setRampSeconds(Scalar seconds) noexcept {
    mRampSeconds = seconds;
}

template <typename Scalar> void CAtomGain<Scalar>::setGain(Scalar gain) noexcept {
    mGain.glideTo(gain, samplesIn(mRampSeconds, mSampleRateHz));
}

template <typename Scalar> Scalar CAtomGain<Scalar>::gain() const noexcept {
    return mGain.value();
}

template <typename Scalar> Scalar CAtomGain<Scalar>::target() const noexcept {
    return mGain.target();
}

template <typename Scalar> bool CAtomGain<Scalar>::isGliding() const noexcept {
    return mGain.remainingSamples() > 0;
}

template <typename Scalar> std::uint32_t CAtomGain<Scalar>::remainingSamples() const noexcept {
    return mGain.remainingSamples();
}

template <typename Scalar>
void CAtomGain<Scalar>::process(tChannels channels, std::uint32_t sampleCount) noexcept {
    const auto steadyStart =
        mGain.advanceInParts(sampleCount, [channels](std::size_t start, auto gains) {
            for (auto* const channel : channels)
                for (std::size_t sample = 0; sample < gains.size(); ++sample)
                    channel[start + sample] *= gains[sample];
        });
    const auto gain = mGain.value();
    if (isSameValue(gain, Scalar{1}))
        return;
    for (auto* const channel : channels)
        for (auto& sample : std::span{channel, sampleCount}.subspan(steadyStart))
            sample *= gain;
}

template class CAtomGain<float>;
template class CAtomGain<double>;
} // namespace NDspAtoms
