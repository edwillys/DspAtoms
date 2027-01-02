#pragma once

#include "DspAtoms/AtomDiode.h"
#include "DspAtoms/DspAtom.h"
#include "DspAtoms/LinearRamp.h"

#include <array>
#include <cstddef>
#include <cstdint>
#include <optional>
#include <span>
#include <vector>

namespace NDspAtoms {
/** From the inverting input to ground, in series. It keeps the gain of low frequencies at 1. */
template <typename Scalar> struct sOpAmpLeg {
    Scalar mResistanceOhm{};
    Scalar mCapacitanceF{};
};

/**
 * Non-inverting amplifier with an ideal op-amp: a resistor in the feedback, and a resistor with a
 * capacitor to ground. Two diodes across the feedback resistor make it a soft clipper. Samples are
 * volts.
 *
 * The diodes are anti-aliased, which delays the whole stage by half a sample. Run it on oversampled
 * audio.
 */
template <typename Scalar> class CAtomOpAmpStage final : public CDspAtom<Scalar> {
  public:
    using typename CDspAtom<Scalar>::tChannels;

    CAtomOpAmpStage(const sOpAmpLeg<Scalar>& leg, const std::optional<sDiodeModel>& feedbackDiodes,
                    std::size_t channelCount);
    // Also resets.
    void prepare(Scalar sampleRateHz) noexcept override;
    void process(tChannels channels, std::uint32_t sampleCount) noexcept override;
    // The sound glides to the new resistance, by the same ratio for each step. With diodes, the
    // resistance is limited to CAtomDiode::MAX_RESISTANCE_OHM.
    void setFeedbackResistance(Scalar ohm) noexcept;
    // Empties the capacitor and ends a glide.
    void reset() noexcept;

  private:
    static constexpr std::uint32_t CHUNK_SAMPLES = 32;
    static constexpr Scalar DEFAULT_SAMPLE_RATE_HZ = Scalar{48000};

    struct sChannel {
        Scalar mCapacitorVolt{};
        Scalar mLastInput{};
        std::array<Scalar, CHUNK_SAMPLES> mDry{};
    };

    void processChunk(tChannels channels, std::uint32_t sampleCount) noexcept;
    void applyGain(tChannels channels, std::uint32_t sampleCount) noexcept;
    // Keeps the input as the dry part, and replaces it with the voltage across the leg's resistor.
    void split(std::span<Scalar> samples, sChannel& channel) const noexcept;

    sOpAmpLeg<Scalar> mLeg;
    Scalar mSampleRateHz = DEFAULT_SAMPLE_RATE_HZ;
    Scalar mCapacitorShare{}; // Of the voltage across the leg, for half a step.
    // From the leg to the feedback. It glides together with the resistance of the diodes.
    CLinearRamp<Scalar> mLogGain;
    std::optional<CAtomDiode<Scalar>> mDiodes;
    std::vector<sChannel> mChannels;
    std::vector<Scalar*> mChunk; // Start of the chunk in each channel.
};

extern template class CAtomOpAmpStage<float>;
extern template class CAtomOpAmpStage<double>;
} // namespace NDspAtoms
