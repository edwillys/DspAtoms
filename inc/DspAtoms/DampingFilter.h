#pragma once

#include <span>

namespace NDspAtoms {
/** A one-pole lowpass that takes high frequencies out of a loop. Its gain is 1 at 0 Hz. */
template <typename Scalar> class CDampingFilter final {
  public:
    // From 0, which changes nothing, to just below 1, which is the darkest.
    void setPole(Scalar pole) noexcept;
    void process(std::span<Scalar> samples) noexcept;
    void reset() noexcept;

  private:
    Scalar mPole{};
    Scalar mLast{};
};

/** The pole whose gain at half the sample rate is this share of the gain at 0 Hz, from 0 to 1. */
template <typename Scalar> Scalar dampingPole(Scalar highGain) noexcept;

extern template class CDampingFilter<float>;
extern template class CDampingFilter<double>;
extern template float dampingPole<float>(float) noexcept;
extern template double dampingPole<double>(double) noexcept;
} // namespace NDspAtoms
