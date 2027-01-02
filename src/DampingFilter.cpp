#include "DspAtoms/DampingFilter.h"

#include <span>

namespace NDspAtoms {
template <typename Scalar> void CDampingFilter<Scalar>::setPole(Scalar pole) noexcept {
    mPole = pole;
}

template <typename Scalar> void CDampingFilter<Scalar>::reset() noexcept {
    mLast = Scalar{0};
}

template <typename Scalar>
void CDampingFilter<Scalar>::process(std::span<Scalar> samples) noexcept {
    auto last = mLast;
    for (auto& sample : samples)
        sample = last = sample + mPole * (last - sample);
    mLast = last;
}

template <typename Scalar> Scalar dampingPole(Scalar highGain) noexcept {
    return (Scalar{1} - highGain) / (Scalar{1} + highGain);
}

template class CDampingFilter<float>;
template class CDampingFilter<double>;
template float dampingPole<float>(float) noexcept;
template double dampingPole<double>(double) noexcept;
} // namespace NDspAtoms
