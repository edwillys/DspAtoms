#include "DspAtoms/MidSide.h"

#include <cstddef>

namespace NDspAtoms {
template <typename Scalar>
void encodeMidSide(std::span<Scalar> left, std::span<Scalar> right) noexcept {
    constexpr auto HALF = Scalar{0.5};
    for (std::size_t sample = 0; sample < left.size(); ++sample) {
        const auto first = left[sample];
        const auto second = right[sample];
        left[sample] = (first + second) * HALF;
        right[sample] = (first - second) * HALF;
    }
}

template <typename Scalar>
void decodeMidSide(std::span<Scalar> mid, std::span<Scalar> side) noexcept {
    for (std::size_t sample = 0; sample < mid.size(); ++sample) {
        const auto first = mid[sample];
        const auto second = side[sample];
        mid[sample] = first + second;
        side[sample] = first - second;
    }
}

template void encodeMidSide(std::span<float>, std::span<float>) noexcept;
template void encodeMidSide(std::span<double>, std::span<double>) noexcept;
template void decodeMidSide(std::span<float>, std::span<float>) noexcept;
template void decodeMidSide(std::span<double>, std::span<double>) noexcept;
} // namespace NDspAtoms
