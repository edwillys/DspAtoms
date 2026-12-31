#pragma once

#include "DspAtoms/DspAtom.h"
#include "DspAtoms/LinearRamp.h"

#include <cstdint>
#include <span>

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
 * Has no memory, so it takes any number of channels and adds no latency.
 */
template <typename Scalar> class CAtomDiode final : public CDspAtom<Scalar> {
  public:
    using typename CDspAtom<Scalar>::tChannels;
    static constexpr Scalar MAX_RESISTANCE_OHM = Scalar{1e7};
    static constexpr Scalar DEFAULT_RAMP_SECONDS = NDspAtoms::DEFAULT_RAMP_SECONDS<Scalar>;

    explicit CAtomDiode(const sDiodeModel& model = DIODE_1N4148) noexcept;
    // Also ends a ramp.
    void prepare(Scalar sampleRateHz) noexcept override;
    void process(tChannels channels, std::uint32_t sampleCount) noexcept override;
    // Limits the resistance to 0 to MAX_RESISTANCE_OHM. The sound ramps to the new settings.
    void setSettings(const sDiodeSettings<Scalar>& settings) noexcept;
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

    sLoad loadAt(Scalar logRatio) const noexcept;
    Scalar diodeVoltage(Scalar input, const sLoad& load) const noexcept;
    void processRamp(tChannels channels, std::uint32_t start, std::uint32_t sampleCount) noexcept;
    void processSteady(std::span<Scalar> samples) const noexcept;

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
};

extern template class CAtomDiode<float>;
extern template class CAtomDiode<double>;
} // namespace NDspAtoms
