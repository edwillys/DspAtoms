#pragma once

#include "DspAtoms/DspAtom.h"
#include "DspAtoms/LinearRamp.h"

#include <cstdint>

namespace NDspAtoms {
/** A gain that glides to each new value. Has no memory, so it takes any number of channels. */
template <typename Scalar> class CAtomGain final : public CDspAtom<Scalar> {
  public:
    using typename CDspAtom<Scalar>::tChannels;

    explicit CAtomGain(Scalar gain = Scalar{1}) noexcept;
    // Also ends a glide.
    void prepare(Scalar sampleRateHz) noexcept override;
    void process(tChannels channels, std::uint32_t sampleCount) noexcept override;
    // A factor. The same gain again changes nothing.
    void setGain(Scalar gain) noexcept;
    // The gain at this point of a glide, and at its end.
    Scalar gain() const noexcept;
    Scalar target() const noexcept;
    // Zero changes the gain at once. Applies from the next change.
    void setRampSeconds(Scalar seconds) noexcept;
    // Ends a glide.
    void reset() noexcept;
    bool isGliding() const noexcept;
    std::uint32_t remainingSamples() const noexcept;

  private:
    static constexpr Scalar DEFAULT_SAMPLE_RATE_HZ = Scalar{48000};
    Scalar mSampleRateHz = DEFAULT_SAMPLE_RATE_HZ;
    Scalar mRampSeconds = DEFAULT_RAMP_SECONDS<Scalar>;
    CLinearRamp<Scalar> mGain;
};

extern template class CAtomGain<float>;
extern template class CAtomGain<double>;
} // namespace NDspAtoms
