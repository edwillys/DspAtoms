#include "DspAtoms/Utils.h"

#include <cmath>
#include <cstdint>
#include <type_traits>

namespace NDspAtoms {
template <typename Scalar> bool isSameValue(Scalar left, Scalar right) noexcept {
    static_assert(std::is_floating_point_v<Scalar>);
    return std::fabs(left - right) <= Scalar{};
}

template <typename Scalar> Scalar decibelsToGain(Scalar decibels) noexcept {
    constexpr auto DECADE = Scalar{10};
    constexpr auto DECIBELS_PER_DECADE = Scalar{20};
    return std::pow(DECADE, decibels / DECIBELS_PER_DECADE);
}

// NOLINTNEXTLINE(bugprone-easily-swappable-parameters) - The unit is in each name.
template <typename Scalar> std::uint32_t samplesIn(Scalar seconds, Scalar sampleRateHz) noexcept {
    return static_cast<std::uint32_t>(std::lround(seconds * sampleRateHz));
}

// NOLINTNEXTLINE(bugprone-easily-swappable-parameters) - The unit is in each name.
template <typename Scalar> Scalar smoothingStep(Scalar timeSeconds, Scalar stepRateHz) noexcept {
    return -std::expm1(Scalar{-1} / (timeSeconds * stepRateHz));
}

template bool isSameValue<float>(float, float) noexcept;
template bool isSameValue<double>(double, double) noexcept;
template float decibelsToGain<float>(float) noexcept;
template double decibelsToGain<double>(double) noexcept;
template std::uint32_t samplesIn<float>(float, float) noexcept;
template std::uint32_t samplesIn<double>(double, double) noexcept;
template float smoothingStep<float>(float, float) noexcept;
template double smoothingStep<double>(double, double) noexcept;
} // namespace NDspAtoms
