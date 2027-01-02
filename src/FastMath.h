#pragma once

#include <span>

/**
 * The exponential function and the logarithm of a whole block in place. They have no branches and
 * do not call the standard library, so the compiler computes several values at once. Both are
 * about as exact as the scalar.
 */
namespace NDspAtoms {
/** The results must be normal numbers: neither zero nor infinity. */
template <typename Scalar> void fastExp(std::span<Scalar> values) noexcept;

/** The values must be normal numbers above zero. */
template <typename Scalar> void fastLog(std::span<Scalar> values) noexcept;

extern template void fastExp<float>(std::span<float>) noexcept;
extern template void fastExp<double>(std::span<double>) noexcept;
extern template void fastLog<float>(std::span<float>) noexcept;
extern template void fastLog<double>(std::span<double>) noexcept;
} // namespace NDspAtoms
