#pragma once

namespace NDspAtoms {
template <typename Scalar> bool isSameValue(Scalar left, Scalar right) noexcept;

extern template bool isSameValue<float>(float, float) noexcept;
extern template bool isSameValue<double>(double, double) noexcept;
} // namespace NDspAtoms
