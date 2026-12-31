#pragma once

#include "DspAtoms/LinearRamp.h"

#include <array>
#include <cstddef>
#include <cstdint>
#include <span>

namespace NDspAtoms {
/** A gain, or the share of a second signal, that glides to each new value. */
template <typename Scalar> class CSmoothGain final {
  public:
    explicit CSmoothGain(Scalar value) noexcept;
    // Without samples, the gain changes at once. The same target again changes nothing.
    void setTarget(Scalar target, std::uint32_t rampSamples) noexcept;
    void finish() noexcept;
    bool isGliding() const noexcept;
    std::uint32_t remainingSamples() const noexcept;

    void multiply(std::span<Scalar> samples) noexcept;
    // At 0, the samples stay as they are. At 1, the alternate replaces them.
    void mix(std::span<Scalar> samples, std::span<const Scalar> alternate) noexcept;

  private:
    static constexpr std::size_t CHUNK_SAMPLES = 64;

    // Calls the function for each part of the ramp. Returns the start of the steady rest.
    template <typename Function>
    std::size_t forEachRampChunk(std::size_t sampleCount, Function&& function) noexcept;

    Scalar mTarget;
    CLinearRamp<Scalar> mRamp;
    std::array<Scalar, CHUNK_SAMPLES> mValues{};
};

extern template class CSmoothGain<float>;
extern template class CSmoothGain<double>;
} // namespace NDspAtoms
