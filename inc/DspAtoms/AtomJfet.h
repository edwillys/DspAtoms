#pragma once

#include "DspAtoms/DspAtom.h"

#include <cstddef>
#include <cstdint>
#include <vector>

namespace NDspAtoms {
/** N-channel JFET: the Shichman-Hodges equations and the two diodes of the gate. */
template <typename Scalar> struct sJfetModel {
    Scalar mTransconductanceAPerV2{}; // BETA of SPICE.
    Scalar mThresholdVolt{};          // VTO of SPICE, below zero.
    Scalar mChannelModulationPerVolt{};
    Scalar mGateSaturationCurrentA{};
};

/** The parts around the transistor. */
template <typename Scalar> struct sJfetCircuit {
    Scalar mSupplyVolt{};
    Scalar mInputResistanceOhm{}; // In series with the input capacitor.
    Scalar mInputCapacitanceF{};
    Scalar mGateResistanceOhm{}; // From the gate to ground.
    Scalar mSourceResistanceOhm{};
    Scalar mBypassCapacitanceF{}; // Across the source resistor. Zero leaves it out.
    Scalar mDrainResistanceOhm{};
    Scalar mOutputCapacitanceF{};
    Scalar mLoadResistanceOhm{};
};

/** The circuit without a signal. Voltages are relative to ground. */
template <typename Scalar> struct sJfetOperatingPoint {
    Scalar mGateVolt{};
    Scalar mSourceVolt{};
    Scalar mDrainVolt{};
    Scalar mDrainCurrentA{};
    // An amplifier needs this. Otherwise it has little gain.
    bool mSaturated{};
};

/**
 * Common-source amplifier with one JFET. Samples are volts, and the output is inverted. It has no
 * latency and no anti-aliasing, so run it on oversampled audio.
 */
template <typename Scalar> class CAtomJfet final : public CDspAtom<Scalar> {
  public:
    using typename CDspAtom<Scalar>::tChannels;
    // Higher inputs are limited to this.
    static constexpr Scalar MAX_INPUT_VOLT = Scalar{1000};

    CAtomJfet(const sJfetModel<Scalar>& model, const sJfetCircuit<Scalar>& circuit,
              std::size_t channelCount);
    // Also charges the capacitors to the operating point, so that the output starts at zero.
    void prepare(Scalar sampleRateHz) noexcept override;
    void process(tChannels channels, std::uint32_t sampleCount) noexcept override;

    const sJfetOperatingPoint<Scalar>& operatingPoint() const noexcept;
    // Gain of a quiet signal for which all capacitors are short circuits. Below zero.
    Scalar smallSignalGain() const noexcept;

  private:
    // The unknowns of the circuit.
    struct sJunctions {
        Scalar mGateSource{};
        Scalar mGateDrain{};
    };

    // What the transistor sees at each terminal: a voltage behind a resistance.
    struct sTerminals {
        Scalar mGateVolt{};
        Scalar mGateOhm{};
        Scalar mSourceVolt{};
        Scalar mSourceOhm{};
        Scalar mDrainVolt{};
        Scalar mDrainOhm{};
    };

    // Currents, and their slopes over the voltages of both junctions.
    struct sCurrents {
        Scalar mGateSource{};
        Scalar mGateSourceSlope{};
        Scalar mGateDrain{};
        Scalar mGateDrainSlope{};
        Scalar mChannel{};
        Scalar mChannelSourceSlope{};
        Scalar mChannelDrainSlope{};
    };

    struct sMatrix {
        Scalar mFirstFirst{};
        Scalar mFirstSecond{};
        Scalar mSecondFirst{};
        Scalar mSecondSecond{};

        // Returns the junctions for which the matrix gives these voltages.
        sJunctions solve(const sJunctions& volts) const noexcept;
    };

    // The memory of a capacitor in the trapezoidal rule.
    struct sChannel {
        sJunctions mJunctions;
        Scalar mInputVolt{};
        Scalar mBypassCurrent{};
        // From the operating point. Otherwise, rounding with float would leave an offset.
        Scalar mOutputVolt{};
    };

    sCurrents currentsAt(const sJunctions& junctions) const noexcept;
    static sMatrix slopes(const sTerminals& terminals, const sCurrents& currents) noexcept;
    sJunctions solve(const sTerminals& terminals, sJunctions junctions) const noexcept;
    Scalar limitStep(Scalar next, Scalar previous) const noexcept;
    void findOperatingPoint() noexcept;
    Scalar processSample(sChannel& channel, Scalar input) const noexcept;

    sJfetModel<Scalar> mModel;
    sJfetCircuit<Scalar> mCircuit;
    Scalar mCriticalVolt;
    sJunctions mRest;
    sJfetOperatingPoint<Scalar> mOperatingPoint;

    // The circuit at the current sample rate.
    sTerminals mTerminals;
    Scalar mInputShare{};    // Of the input at the gate.
    Scalar mInputCharge{};   // Of the input capacitor, per volt across it and its resistor.
    Scalar mBypassSiemens{}; // Twice that of the bypass capacitor.
    Scalar mSupplyShare{};   // Of the supply at the drain.
    Scalar mOutputCharge{};  // Of the output capacitor, per volt across it and the load.
    Scalar mLoadShare{};     // Of that voltage at the load.
    std::vector<sChannel> mChannels;
};

extern template class CAtomJfet<float>;
extern template class CAtomJfet<double>;
} // namespace NDspAtoms
