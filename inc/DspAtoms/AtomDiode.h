#pragma once

#include "DspAtoms/DspAtom.h"
#include "DspAtoms/LinearRamp.h"

#include <array>
#include <cstddef>
#include <cstdint>
#include <span>
#include <vector>

namespace NDspAtoms {
struct sDiodeModel {
    double mSaturationCurrentA{};
    double mEmissionCoefficient{};
    double mSeriesResistanceOhm{};
};

inline constexpr sDiodeModel DIODE_1N4148{
    .mSaturationCurrentA = 4.352e-9, .mEmissionCoefficient = 1.906, .mSeriesResistanceOhm = 0.6458};

template <typename Scalar> struct sDiodeSettings {
    // In front of the diodes. A higher resistance clips more.
    Scalar mResistanceOhm{};
    // Scales the output so that an input of 1 gives an output of 1.
    bool mNormalized{};
};

/**
 * Diode clipper: a resistor, followed by one diode to ground for each polarity. Samples are volts.
 *
 * Without anti-aliasing, it has no memory, so it takes any number of channels and adds no latency.
 * Anti-aliasing averages the curve between two samples. This adds half a sample of delay, and takes
 * highs away near the Nyquist frequency.
 */
template <typename Scalar> class CAtomDiode final : public CDspAtom<Scalar> {
  public:
    using typename CDspAtom<Scalar>::tChannels;
    // The solution takes the logarithm of the resistance.
    static constexpr auto MIN_RESISTANCE_OHM = static_cast<Scalar>(1e-3);
    static constexpr Scalar MAX_RESISTANCE_OHM = Scalar{1e7};
    static constexpr Scalar DEFAULT_RAMP_SECONDS = NDspAtoms::DEFAULT_RAMP_SECONDS<Scalar>;

    // With a channel count, it takes up to that many channels and anti-aliases them.
    explicit CAtomDiode(const sDiodeModel& model = DIODE_1N4148,
                        std::size_t antiAliasedChannels = 0);
    // Also resets.
    void prepare(Scalar sampleRateHz) noexcept override;
    void process(tChannels channels, std::uint32_t sampleCount) noexcept override;
    // Limits the resistance to MAX_RESISTANCE_OHM. The sound ramps to the new settings.
    void setSettings(const sDiodeSettings<Scalar>& settings) noexcept;
    // Forgets the last sample and ends a ramp.
    void reset() noexcept;
    // Zero changes settings at once. Applies from the next change.
    void setRampSeconds(Scalar seconds) noexcept;

  private:
    /** One resistance, in the terms of the solution. */
    struct sLoad {
        // Voltage of the saturation current across the resistance.
        Scalar mOffsetVolt{};
        // Of that voltage to the one of the diode's exponent.
        Scalar mLogRatio{};
        Scalar mRatio{};
    };

    /** The solution for one input, without its sign. */
    struct sSolution {
        // Of one diode alone. The other one then takes the correction away.
        Scalar mVoltage{};
        Scalar mCorrection{};
        // Share of the saturation current that flows through the other diode.
        Scalar mLeakage{};
        // Of the circuit equation over the voltage.
        Scalar mSlope{};
    };

    /** The curve at one input. */
    struct sPoint {
        Scalar mVoltage{};
        Scalar mIntegral{};
    };

    static constexpr std::uint32_t CHUNK_SAMPLES = 64;
    // One more than a chunk, for the sample before it.
    using tInputs = std::array<Scalar, CHUNK_SAMPLES + 1>;

    struct sPoints {
        tInputs mVoltages;
        tInputs mIntegrals;

        sPoint at(std::size_t index) const noexcept {
            return {mVoltages[index], mIntegrals[index]};
        }
    };

    /** The Wright omega function of each input, and its logarithm. */
    struct sOmegas {
        tInputs mValues;
        tInputs mLogarithms;
    };

    sLoad loadAt(Scalar logRatio, Scalar ratio) const noexcept;
    Scalar fullScaleVoltage(Scalar logRatio) const noexcept;
    // These take a chunk, and a function that returns the load of a sample.
    template <typename LoadOf>
    void findOmegas(std::span<const Scalar> inputs, LoadOf loadOf, sOmegas& omegas) const noexcept;
    template <typename LoadOf>
    void findPoints(std::span<const Scalar> inputs, LoadOf loadOf, sPoints& points) const noexcept;
    template <typename LoadOf> void clip(std::span<Scalar> samples, LoadOf loadOf) const noexcept;
    sSolution solve(Scalar magnitude, const sLoad& load, Scalar omega,
                    Scalar logOmega) const noexcept;
    // The curve between two inputs.
    Scalar averageVoltage(Scalar lastInput, const sPoint& last, Scalar input, const sPoint& next,
                          const sLoad& load) const noexcept;
    void processRamp(tChannels channels, std::uint32_t start, std::uint32_t sampleCount) noexcept;
    // Up to one chunk. Without a last input, there is no anti-aliasing.
    void processSteady(std::span<Scalar> samples, Scalar* lastInput) const noexcept;

    static constexpr Scalar DEFAULT_SAMPLE_RATE_HZ = Scalar{48000};
    Scalar mSaturationCurrentA;
    Scalar mSeriesResistanceOhm;
    Scalar mExponentVolt;
    Scalar mExponentPerVolt;
    Scalar mSampleRateHz = DEFAULT_SAMPLE_RATE_HZ;
    Scalar mRampSeconds = DEFAULT_RAMP_SECONDS;
    // Both ramps always run together.
    CLinearRamp<Scalar> mLogRatio;
    CLinearRamp<Scalar> mGain{Scalar{1}};
    std::vector<Scalar> mLastInputs; // Of each channel. Empty without anti-aliasing.
};

extern template class CAtomDiode<float>;
extern template class CAtomDiode<double>;
} // namespace NDspAtoms
