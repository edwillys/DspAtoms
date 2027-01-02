#pragma once

#include <span>

namespace NDspAtoms {
/**
 * The Wright omega function for real numbers: the w that solves w + log(w) = value. It replaces a
 * whole block, and also writes the logarithms of the results, which it needs anyway. Like the
 * functions in FastMath.h, it has no branches. The exponential of a value must be a normal number
 * or too large for one.
 */
template <typename Scalar>
void wrightOmega(std::span<Scalar> values, std::span<Scalar> logarithms) noexcept;

extern template void wrightOmega<float>(std::span<float>, std::span<float>) noexcept;
extern template void wrightOmega<double>(std::span<double>, std::span<double>) noexcept;
} // namespace NDspAtoms
