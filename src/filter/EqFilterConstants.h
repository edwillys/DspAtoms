#pragma once

#include "DspAtoms/filter/AtomEq.h"

namespace NDspAtoms {
template <typename Scalar> constexpr Scalar FILTER_CENTRE_WARP_LIMIT = Scalar{0.49};
template <typename Scalar> constexpr Scalar AMPLITUDE_DB_SCALE = Scalar{20};
template <typename Scalar> constexpr Scalar SQRT_AMPLITUDE_DB_SCALE = Scalar{40};
template <typename Scalar> constexpr Scalar FILTER_COEFFICIENT_GAIN_LIMIT_DB = Scalar{60.0};
inline constexpr float SLOPE_LANDMARK_TOLERANCE_DB = 0.00001f;

constexpr bool isShelf(eBandShape shape) noexcept {
    return shape == eBandShape::LOW_SHELF || shape == eBandShape::HIGH_SHELF;
}
} // namespace NDspAtoms
