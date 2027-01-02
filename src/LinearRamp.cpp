#include "DspAtoms/LinearRamp.h"

#include "DspAtoms/Utils.h"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <span>

namespace NDspAtoms {
template <typename Scalar>
CLinearRamp<Scalar>::CLinearRamp(Scalar value) noexcept : mValue(value), mTarget(value) {}

template <typename Scalar>
void CLinearRamp<Scalar>::setTarget(Scalar target, std::uint32_t sampleCount) noexcept {
    mTarget = target;
    mRemaining = sampleCount;
    if (sampleCount == 0)
        finish();
    else
        mStep = (target - mValue) / static_cast<Scalar>(sampleCount);
}

template <typename Scalar>
void CLinearRamp<Scalar>::glideTo(Scalar target, std::uint32_t sampleCount) noexcept {
    if (!isSameValue(target, mTarget))
        setTarget(target, sampleCount);
}

template <typename Scalar> void CLinearRamp<Scalar>::finish() noexcept {
    mValue = mTarget;
    mRemaining = 0;
}

template <typename Scalar> void CLinearRamp<Scalar>::advance(std::span<Scalar> values) noexcept {
    const auto moving = std::min(values.size(), std::size_t{mRemaining});
    for (auto& value : values.first(moving))
        value = mValue += mStep;
    mRemaining -= static_cast<std::uint32_t>(moving);
    if (mRemaining > 0)
        return;
    finish();
    // The last step lands exactly on the target, without the rounding of the steps before it.
    std::ranges::fill(values.subspan(moving > 0 ? moving - 1 : 0), mValue);
}

template <typename Scalar> Scalar CLinearRamp<Scalar>::value() const noexcept {
    return mValue;
}

template <typename Scalar> Scalar CLinearRamp<Scalar>::target() const noexcept {
    return mTarget;
}

template <typename Scalar> std::uint32_t CLinearRamp<Scalar>::remainingSamples() const noexcept {
    return mRemaining;
}

template class CLinearRamp<float>;
template class CLinearRamp<double>;
} // namespace NDspAtoms
