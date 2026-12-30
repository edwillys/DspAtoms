#pragma once

#include <span>

namespace NDspAtoms {
// Both channels must have the same number of samples.
template <typename Scalar>
void encodeMidSide(std::span<Scalar> left, std::span<Scalar> right) noexcept;
template <typename Scalar>
void decodeMidSide(std::span<Scalar> mid, std::span<Scalar> side) noexcept;

extern template void encodeMidSide(std::span<float>, std::span<float>) noexcept;
extern template void encodeMidSide(std::span<double>, std::span<double>) noexcept;
extern template void decodeMidSide(std::span<float>, std::span<float>) noexcept;
extern template void decodeMidSide(std::span<double>, std::span<double>) noexcept;
} // namespace NDspAtoms
