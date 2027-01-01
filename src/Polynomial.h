#pragma once

#include <array>
#include <cstddef>

namespace NDspAtoms {
/** Coefficients start with the highest power. */
template <typename Scalar, std::size_t Size>
inline Scalar polynomial(Scalar value, const std::array<Scalar, Size>& coefficients) noexcept {
    auto sum = coefficients[0];
    for (std::size_t power = 1; power < Size; ++power)
        sum = sum * value + coefficients[power];
    return sum;
}
} // namespace NDspAtoms
