#pragma once

#include <cstdint>

namespace NDspAtoms {
template <typename Scalar> bool isSameValue(Scalar left, Scalar right) noexcept;

/** The factor of a gain in decibels. */
template <typename Scalar> Scalar decibelsToGain(Scalar decibels) noexcept;

/** The length of a time, rounded to whole samples. */
template <typename Scalar> std::uint32_t samplesIn(Scalar seconds, Scalar sampleRateHz) noexcept;

/** The share of the way to its target that a one-pole filter goes in each step. */
template <typename Scalar> Scalar smoothingStep(Scalar timeSeconds, Scalar stepRateHz) noexcept;

extern template bool isSameValue<float>(float, float) noexcept;
extern template bool isSameValue<double>(double, double) noexcept;
extern template float decibelsToGain<float>(float) noexcept;
extern template double decibelsToGain<double>(double) noexcept;
extern template std::uint32_t samplesIn<float>(float, float) noexcept;
extern template std::uint32_t samplesIn<double>(double, double) noexcept;
extern template float smoothingStep<float>(float, float) noexcept;
extern template double smoothingStep<double>(double, double) noexcept;
} // namespace NDspAtoms
