#pragma once

#include "DspAtoms/DspAtom.h"
#include "DspAtoms/LinearRamp.h"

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
        // Voltage of the saturation current across the resistance, and the log of its ratio to the
        // voltage of the diode's exponent.
        Scalar mOffsetVolt{};
        Scalar mLogRatio{};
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

    /** What anti-aliasing remembers of a channel. */
    struct sLast {
        Scalar mInput{};
        Scalar mVoltage{};
        Scalar mIntegral{};
    };

    sLoad loadAt(Scalar logRatio) const noexcept;
    sSolution solve(Scalar magnitude, const sLoad& load) const noexcept;
    Scalar diodeVoltage(Scalar input, const sLoad& load) const noexcept;
    // What to remember of an input.
    sLast pointAt(Scalar input, const sLoad& load) const noexcept;
    // The curve between the last input and this one. Both must have the same load.
    Scalar averageVoltage(Scalar input, const sLoad& load, sLast& last) const noexcept;
    void processRamp(tChannels channels, std::uint32_t start, std::uint32_t sampleCount) noexcept;
    void processSteady(std::span<Scalar> samples, sLast* last) const noexcept;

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
    std::vector<sLast> mLast; // Empty without anti-aliasing.
};

extern template class CAtomDiode<float>;
extern template class CAtomDiode<double>;
} // namespace NDspAtoms
