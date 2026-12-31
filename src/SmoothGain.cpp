#include "DspAtoms/SmoothGain.h"

#include "DspAtoms/Crossfade.h"
#include "DspAtoms/Utils.h"

#include <algorithm>
#include <cassert>
#include <cstddef>
#include <cstdint>
#include <span>

namespace NDspAtoms {
template <typename Scalar>
CSmoothGain<Scalar>::CSmoothGain(Scalar value) noexcept : mTarget(value), mRamp(value) {}

template <typename Scalar>
void CSmoothGain<Scalar>::setTarget(Scalar target, std::uint32_t rampSamples) noexcept {
    if (isSameValue(target, mTarget))
        return;
    mTarget = target;
    mRamp.setTarget(target, rampSamples);
}

template <typename Scalar> void CSmoothGain<Scalar>::finish() noexcept {
    mRamp.finish();
}

template <typename Scalar> bool CSmoothGain<Scalar>::isGliding() const noexcept {
    return mRamp.remainingSamples() > 0;
}

template <typename Scalar> std::uint32_t CSmoothGain<Scalar>::remainingSamples() const noexcept {
    return mRamp.remainingSamples();
}

template <typename Scalar>
template <typename Function>
std::size_t CSmoothGain<Scalar>::forEachRampChunk(std::size_t sampleCount,
                                                  Function&& function) noexcept {
    const auto rampSamples = std::min<std::size_t>(sampleCount, mRamp.remainingSamples());
    for (std::size_t start = 0; start < rampSamples; start += CHUNK_SAMPLES) {
        const auto values = std::span{mValues}.first(std::min(CHUNK_SAMPLES, rampSamples - start));
        mRamp.advance(values);
        function(start, std::span<const Scalar>{values});
    }
    return rampSamples;
}

template <typename Scalar> void CSmoothGain<Scalar>::multiply(std::span<Scalar> samples) noexcept {
    const auto steady = forEachRampChunk(samples.size(), [samples](std::size_t start, auto values) {
        for (std::size_t index = 0; index < values.size(); ++index)
            samples[start + index] *= values[index];
    });
    const auto gain = mRamp.value();
    for (auto& sample : samples.subspan(steady))
        sample *= gain;
}

template <typename Scalar>
void CSmoothGain<Scalar>::mix(std::span<Scalar> samples,
                              std::span<const Scalar> alternate) noexcept {
    assert(samples.size() == alternate.size());
    const auto steady = forEachRampChunk(samples.size(), [&](std::size_t start, auto shares) {
        crossfade(samples.subspan(start, shares.size()), alternate.subspan(start, shares.size()),
                  shares);
    });
    const auto share = mRamp.value();
    for (auto index = steady; index < samples.size(); ++index)
        samples[index] = crossfadeSample(samples[index], alternate[index], share);
}

template class CSmoothGain<float>;
template class CSmoothGain<double>;
} // namespace NDspAtoms
