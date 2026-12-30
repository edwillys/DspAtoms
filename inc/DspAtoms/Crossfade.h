#pragma once

#include <span>

namespace NDspAtoms {
template <typename Scalar>
Scalar crossfadeSample(Scalar current, Scalar alternate, Scalar blend) noexcept;

template <typename Scalar>
void crossfade(std::span<Scalar> output, std::span<const Scalar> alternate,
               std::span<const Scalar> blend) noexcept;

extern template float crossfadeSample<float>(float, float, float) noexcept;
extern template double crossfadeSample<double>(double, double, double) noexcept;
extern template void crossfade<float>(std::span<float>, std::span<const float>,
                                      std::span<const float>) noexcept;
extern template void crossfade<double>(std::span<double>, std::span<const double>,
                                       std::span<const double>) noexcept;
} // namespace NDspAtoms
