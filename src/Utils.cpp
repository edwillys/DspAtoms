#include "DspAtoms/Utils.h"

#include <cmath>
#include <type_traits>

namespace NDspAtoms {
template <typename Scalar> bool isSameValue(Scalar left, Scalar right) noexcept {
    static_assert(std::is_floating_point_v<Scalar>);
    return std::fabs(left - right) <= Scalar{};
}

template bool isSameValue<float>(float, float) noexcept;
template bool isSameValue<double>(double, double) noexcept;
} // namespace NDspAtoms
