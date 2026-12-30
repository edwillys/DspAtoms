#pragma once

namespace NDspAtoms {
/** The Wright omega function for real numbers: the w that solves w + log(w) = value. */
template <typename Scalar> Scalar wrightOmega(Scalar value) noexcept;

extern template float wrightOmega<float>(float) noexcept;
extern template double wrightOmega<double>(double) noexcept;
} // namespace NDspAtoms
