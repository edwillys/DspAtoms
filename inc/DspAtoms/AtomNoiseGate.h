#pragma once

#include "DspAtoms/DspAtom.h"
#include "DspAtoms/LinearRamp.h"

#include <array>
#include <cstddef>
#include <cstdint>
#include <span>

namespace NDspAtoms {
inline constexpr float DEFAULT_GATE_RATIO = 3.0f;
inline constexpr float DEFAULT_GATE_ATTACK_MS = 0.5f;
inline constexpr float DEFAULT_GATE_HOLD_MS = 20.0f;
inline constexpr float DEFAULT_GATE_RELEASE_MS = 100.0f;

template <typename Scalar> struct sNoiseGateResponse {
    Scalar mRatio = Scalar{DEFAULT_GATE_RATIO}; // Output dB per input dB below the threshold.
    Scalar mAttackMs = Scalar{DEFAULT_GATE_ATTACK_MS};
    // Longer than half a period of the lowest note, or the gate follows the wave.
    Scalar mHoldMs = Scalar{DEFAULT_GATE_HOLD_MS};
    Scalar mReleaseMs = Scalar{DEFAULT_GATE_RELEASE_MS};
};

/**
 * Downward expander: makes the signal quieter the further its level is below the threshold. The
 * loudest of any number of channels sets the gain of all.
 */
template <typename Scalar> class CAtomNoiseGate final : public CDspAtom<Scalar> {
  public:
    using typename CDspAtom<Scalar>::tChannels;

    explicit CAtomNoiseGate(const sNoiseGateResponse<Scalar>& response = {}) noexcept;
    // Also resets.
    void prepare(Scalar sampleRateHz) noexcept override;
    void process(tChannels channels, std::uint32_t sampleCount) noexcept override;
    // An amplitude, to which the threshold glides. Zero turns the gate off, which costs nothing.
    void setThreshold(Scalar threshold) noexcept;
    // Forgets the level and ends a glide.
    void reset() noexcept;

  private:
    static constexpr std::size_t CHUNK_SAMPLES = 64;
    static constexpr Scalar DEFAULT_SAMPLE_RATE_HZ = Scalar{48000};

    bool isOff() const noexcept;
    void processChunk(tChannels channels, std::size_t start, std::size_t sampleCount) noexcept;
    // Turns the peaks into the level. It follows them, and waits before it falls.
    void followLevel(std::span<Scalar> peaks) noexcept;
    // Turns the levels into gains. Returns whether any of them changes the signal.
    bool convertToGains(std::span<Scalar> levels) noexcept;
    Scalar gainAt(Scalar levelOverThreshold) const noexcept;

    sNoiseGateResponse<Scalar> mResponse;
    Scalar mSampleRateHz = DEFAULT_SAMPLE_RATE_HZ;
    Scalar mExponent;
    Scalar mAttackStep{};
    Scalar mReleaseStep{};
    std::uint32_t mHoldSamples{};
    CLinearRamp<Scalar> mThreshold;
    Scalar mLevel{};
    std::uint32_t mRemainingHold{};
};

extern template class CAtomNoiseGate<float>;
extern template class CAtomNoiseGate<double>;
} // namespace NDspAtoms
