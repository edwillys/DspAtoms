#include "DspAtoms/Crossfader.h"

#include "DspAtoms/Crossfade.h"
#include "DspAtoms/Utils.h"

#include <cassert>
#include <cstddef>
#include <cstdint>
#include <span>

namespace NDspAtoms {
template <typename Scalar>
CCrossfader<Scalar>::CCrossfader(Scalar blend) noexcept : mBlend(blend) {}

template <typename Scalar> void CCrossfader<Scalar>::prepare(Scalar sampleRateHz) noexcept {
    mSampleRateHz = sampleRateHz;
    reset();
}

template <typename Scalar> void CCrossfader<Scalar>::reset() noexcept {
    mBlend.finish();
}

template <typename Scalar> void CCrossfader<Scalar>::setBlend(Scalar blend) noexcept {
    if (!isSameValue(blend, mBlend.target()))
        mBlend.setTarget(blend, samplesIn(DEFAULT_RAMP_SECONDS<Scalar>, mSampleRateHz));
}

template <typename Scalar> bool CCrossfader<Scalar>::isGliding() const noexcept {
    return mBlend.remainingSamples() > 0;
}

template <typename Scalar> std::uint32_t CCrossfader<Scalar>::remainingSamples() const noexcept {
    return mBlend.remainingSamples();
}

template <typename Scalar>
void CCrossfader<Scalar>::process(std::span<Scalar> samples,
                                  std::span<const Scalar> alternate) noexcept {
    assert(samples.size() == alternate.size());
    const auto steadyStart =
        mBlend.advanceInParts(samples.size(), [&](std::size_t start, auto blends) {
            crossfade(samples.subspan(start, blends.size()),
                      alternate.subspan(start, blends.size()), blends);
        });
    const auto blend = mBlend.value();
    for (auto sample = steadyStart; sample < samples.size(); ++sample)
        samples[sample] = crossfadeSample(samples[sample], alternate[sample], blend);
}

template class CCrossfader<float>;
template class CCrossfader<double>;
} // namespace NDspAtoms
