#include "DspAtoms/Crossfade.h"

#include <cassert>
#include <cstddef>

namespace NDspAtoms {
template <typename Scalar>
Scalar crossfadeSample(Scalar current, Scalar alternate, Scalar blend) noexcept {
    return current + blend * (alternate - current);
}

template <typename Scalar>
void crossfade(std::span<Scalar> output, std::span<const Scalar> alternate,
               std::span<const Scalar> blend) noexcept {
    assert(output.size() == alternate.size());
    assert(output.size() == blend.size());
    for (std::size_t sample = 0; sample < output.size(); ++sample)
        output[sample] = crossfadeSample(output[sample], alternate[sample], blend[sample]);
}

template float crossfadeSample<float>(float, float, float) noexcept;
template double crossfadeSample<double>(double, double, double) noexcept;
template void crossfade<float>(std::span<float>, std::span<const float>,
                               std::span<const float>) noexcept;
template void crossfade<double>(std::span<double>, std::span<const double>,
                                std::span<const double>) noexcept;
} // namespace NDspAtoms
