#pragma once

#include "DspAtoms/LinearRamp.h"

#include <cstdint>
#include <span>

namespace NDspAtoms {
/** Glides between two signals. */
template <typename Scalar> class CCrossfader final {
  public:
    // At 0, only the samples are heard, and at 1, only the alternate.
    explicit CCrossfader(Scalar blend) noexcept;
    // Also ends a glide.
    void prepare(Scalar sampleRateHz) noexcept;
    // The same blend again changes nothing.
    void setBlend(Scalar blend) noexcept;
    // Ends a glide.
    void reset() noexcept;
    bool isGliding() const noexcept;
    std::uint32_t remainingSamples() const noexcept;
    void process(std::span<Scalar> samples, std::span<const Scalar> alternate) noexcept;

  private:
    static constexpr Scalar DEFAULT_SAMPLE_RATE_HZ = Scalar{48000};
    Scalar mSampleRateHz = DEFAULT_SAMPLE_RATE_HZ;
    CLinearRamp<Scalar> mBlend;
};

extern template class CCrossfader<float>;
extern template class CCrossfader<double>;
} // namespace NDspAtoms
