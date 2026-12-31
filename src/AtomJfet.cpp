#include "DspAtoms/AtomJfet.h"

#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <numbers>

namespace NDspAtoms {
namespace {
template <typename Scalar> constexpr auto BOLTZMANN_J_PER_K = static_cast<Scalar>(1.380649e-23);
template <typename Scalar> constexpr auto ELECTRON_CHARGE_C = static_cast<Scalar>(1.602176634e-19);
template <typename Scalar> constexpr auto TEMPERATURE_K = static_cast<Scalar>(293.15);
template <typename Scalar>
constexpr auto THERMAL_VOLT =
    BOLTZMANN_J_PER_K<Scalar> * TEMPERATURE_K<Scalar> / ELECTRON_CHARGE_C<Scalar>;
template <typename Scalar> constexpr auto PER_THERMAL_VOLT = Scalar{1} / THERMAL_VOLT<Scalar>;
// Usually two or three are enough. Loud steps need more.
constexpr int MAX_ITERATIONS = 32;
// Below this multiple of the thermal voltage, the current of a diode no longer changes.
template <typename Scalar> constexpr auto OFF_VOLTAGES = Scalar{-40};

template <typename Scalar> struct sDiodeCurrent {
    Scalar mCurrent;
    Scalar mSlope;
};

template <typename Scalar>
sDiodeCurrent<Scalar> diodeCurrent(Scalar voltage, Scalar saturationCurrent) noexcept {
    const auto exponent = voltage * PER_THERMAL_VOLT<Scalar>;
    if (exponent < OFF_VOLTAGES<Scalar>)
        return {-saturationCurrent, Scalar{0}};
    const auto grown = saturationCurrent * std::exp(exponent);
    return {grown - saturationCurrent, grown * PER_THERMAL_VOLT<Scalar>};
}

template <typename Scalar> struct sChannelCurrent {
    Scalar mCurrent;
    Scalar mGateSlope;
    Scalar mDrainSlope;
};

/** The drain is not below the source here. */
template <typename Scalar>
sChannelCurrent<Scalar> channelCurrent(const sJfetModel<Scalar>& model, Scalar gateSource,
                                       Scalar drainSource) noexcept {
    const auto overdrive = gateSource - model.mThresholdVolt;
    if (overdrive <= Scalar{0})
        return {};
    const auto beta = model.mTransconductanceAPerV2;
    const auto modulation = model.mChannelModulationPerVolt;
    const auto factor = beta * (Scalar{1} + modulation * drainSource);
    if (overdrive <= drainSource) {
        const auto square = overdrive * overdrive;
        return {factor * square, Scalar{2} * factor * overdrive, beta * modulation * square};
    }
    const auto shape = drainSource * (Scalar{2} * overdrive - drainSource);
    return {factor * shape, Scalar{2} * factor * drainSource,
            Scalar{2} * factor * (overdrive - drainSource) + beta * modulation * shape};
}

template <typename Scalar> Scalar parallel(Scalar first, Scalar second) noexcept {
    return first * second / (first + second);
}
} // namespace

template <typename Scalar>
CAtomJfet<Scalar>::CAtomJfet(const sJfetModel<Scalar>& model, const sJfetCircuit<Scalar>& circuit,
                             std::size_t channelCount)
    : mModel(model), mCircuit(circuit),
      mCriticalVolt(THERMAL_VOLT<Scalar> *
                    std::log(THERMAL_VOLT<Scalar> /
                             (std::numbers::sqrt2_v<Scalar> * model.mGateSaturationCurrentA))),
      mChannels(channelCount) {
    constexpr auto NONE = Scalar{0};
    assert(model.mTransconductanceAPerV2 > NONE && model.mThresholdVolt < NONE &&
           model.mGateSaturationCurrentA > NONE);
    assert(circuit.mInputCapacitanceF > NONE && circuit.mOutputCapacitanceF > NONE &&
           circuit.mGateResistanceOhm > NONE && circuit.mSourceResistanceOhm > NONE &&
           circuit.mDrainResistanceOhm > NONE && circuit.mLoadResistanceOhm > NONE);
    constexpr auto DEFAULT_SAMPLE_RATE_HZ = Scalar{48000};
    findOperatingPoint();
    prepare(DEFAULT_SAMPLE_RATE_HZ);
}

template <typename Scalar>
auto CAtomJfet<Scalar>::sMatrix::solve(const sJunctions& volts) const noexcept -> sJunctions {
    const auto scale = Scalar{1} / (mFirstFirst * mSecondSecond - mFirstSecond * mSecondFirst);
    return {scale * (mSecondSecond * volts.mGateSource - mFirstSecond * volts.mGateDrain),
            scale * (mFirstFirst * volts.mGateDrain - mSecondFirst * volts.mGateSource)};
}

template <typename Scalar>
auto CAtomJfet<Scalar>::currentsAt(const sJunctions& junctions) const noexcept -> sCurrents {
    const auto [gateSource, gateDrain] = junctions;
    const auto saturation = mModel.mGateSaturationCurrentA;
    const auto source = diodeCurrent(gateSource, saturation);
    const auto drain = diodeCurrent(gateDrain, saturation);
    sCurrents result{.mGateSource = source.mCurrent,
                     .mGateSourceSlope = source.mSlope,
                     .mGateDrain = drain.mCurrent,
                     .mGateDrainSlope = drain.mSlope};
    const auto drainSource = gateSource - gateDrain;
    if (drainSource >= Scalar{0}) {
        const auto channel = channelCurrent(mModel, gateSource, drainSource);
        result.mChannel = channel.mCurrent;
        result.mChannelSourceSlope = channel.mGateSlope + channel.mDrainSlope;
        result.mChannelDrainSlope = -channel.mDrainSlope;
    } else {
        // The channel is symmetrical, so drain and source change places.
        const auto channel = channelCurrent(mModel, gateDrain, -drainSource);
        result.mChannel = -channel.mCurrent;
        result.mChannelSourceSlope = channel.mDrainSlope;
        result.mChannelDrainSlope = -(channel.mGateSlope + channel.mDrainSlope);
    }
    return result;
}

template <typename Scalar>
auto CAtomJfet<Scalar>::slopes(const sTerminals& terminals, const sCurrents& currents) noexcept
    -> sMatrix {
    const auto gate = terminals.mGateOhm;
    const auto source = terminals.mSourceOhm;
    const auto drain = terminals.mDrainOhm;
    return {Scalar{1} + gate * currents.mGateSourceSlope +
                source * (currents.mChannelSourceSlope + currents.mGateSourceSlope),
            gate * currents.mGateDrainSlope + source * currents.mChannelDrainSlope,
            gate * currents.mGateSourceSlope - drain * currents.mChannelSourceSlope,
            Scalar{1} + gate * currents.mGateDrainSlope -
                drain * (currents.mChannelDrainSlope - currents.mGateDrainSlope)};
}

template <typename Scalar>
Scalar CAtomJfet<Scalar>::limitStep(Scalar next, Scalar previous) const noexcept {
    // The usual limit of SPICE (pnjlim). Without it, the exponential function overflows.
    constexpr auto THERMAL_STEP = THERMAL_VOLT<Scalar>;
    if (next <= mCriticalVolt || std::abs(next - previous) <= Scalar{2} * THERMAL_STEP)
        return next;
    if (previous <= Scalar{0})
        return THERMAL_STEP * std::log(next / THERMAL_STEP);
    const auto ratio = Scalar{1} + (next - previous) / THERMAL_STEP;
    return ratio > Scalar{0} ? previous + THERMAL_STEP * std::log(ratio) : mCriticalVolt;
}

template <typename Scalar>
auto CAtomJfet<Scalar>::solve(const sTerminals& terminals, sJunctions junctions) const noexcept
    -> sJunctions {
    // Newton's method squares the error, so the last step can be this large.
    const auto tolerance = std::sqrt(std::numeric_limits<Scalar>::epsilon());
    for (int iteration = 0; iteration < MAX_ITERATIONS; ++iteration) {
        const auto currents = currentsAt(junctions);
        const auto gate =
            terminals.mGateVolt - terminals.mGateOhm * (currents.mGateSource + currents.mGateDrain);
        const auto source = terminals.mSourceVolt +
                            terminals.mSourceOhm * (currents.mChannel + currents.mGateSource);
        const auto drain =
            terminals.mDrainVolt - terminals.mDrainOhm * (currents.mChannel - currents.mGateDrain);
        const auto step = slopes(terminals, currents)
                              .solve({gate - source - junctions.mGateSource,
                                      gate - drain - junctions.mGateDrain});
        const sJunctions next{
            limitStep(junctions.mGateSource + step.mGateSource, junctions.mGateSource),
            limitStep(junctions.mGateDrain + step.mGateDrain, junctions.mGateDrain)};
        const auto change = std::max(std::abs(next.mGateSource - junctions.mGateSource),
                                     std::abs(next.mGateDrain - junctions.mGateDrain));
        junctions = next;
        if (change < tolerance)
            break;
    }
    return junctions;
}

template <typename Scalar> void CAtomJfet<Scalar>::findOperatingPoint() noexcept {
    // Capacitors carry no direct current.
    const sTerminals terminals{.mGateVolt = Scalar{0},
                               .mGateOhm = mCircuit.mGateResistanceOhm,
                               .mSourceVolt = Scalar{0},
                               .mSourceOhm = mCircuit.mSourceResistanceOhm,
                               .mDrainVolt = mCircuit.mSupplyVolt,
                               .mDrainOhm = mCircuit.mDrainResistanceOhm};
    mRest = solve(terminals, {Scalar{0}, -terminals.mDrainVolt});
    const auto currents = currentsAt(mRest);
    const auto gate = -terminals.mGateOhm * (currents.mGateSource + currents.mGateDrain);
    const auto overdrive = mRest.mGateSource - mModel.mThresholdVolt;
    mOperatingPoint = {.mGateVolt = gate,
                       .mSourceVolt = gate - mRest.mGateSource,
                       .mDrainVolt = gate - mRest.mGateDrain,
                       .mDrainCurrentA = currents.mChannel - currents.mGateDrain,
                       .mSaturated = overdrive > Scalar{0} &&
                                     overdrive <= mRest.mGateSource - mRest.mGateDrain};
}

template <typename Scalar> void CAtomJfet<Scalar>::prepare(Scalar sampleRateHz) noexcept {
    // The trapezoidal rule turns a capacitor into a resistance and a voltage from the past.
    const auto capacitorOhm = [sampleRateHz](Scalar farad) {
        return Scalar{1} / (Scalar{2} * farad * sampleRateHz);
    };
    const auto inputCapacitor = capacitorOhm(mCircuit.mInputCapacitanceF);
    const auto outputCapacitor = capacitorOhm(mCircuit.mOutputCapacitanceF);
    const auto input = mCircuit.mInputResistanceOhm + inputCapacitor;
    const auto output = mCircuit.mLoadResistanceOhm + outputCapacitor;
    const auto bypassSiemens = Scalar{2} * mCircuit.mBypassCapacitanceF * sampleRateHz;
    mInputShare = mCircuit.mGateResistanceOhm / (mCircuit.mGateResistanceOhm + input);
    mInputCharge = Scalar{2} * inputCapacitor / input;
    mBypassSiemens = Scalar{2} * bypassSiemens;
    mSupplyShare = output / (output + mCircuit.mDrainResistanceOhm);
    mOutputCharge = Scalar{2} * outputCapacitor / output;
    mLoadShare = mCircuit.mLoadResistanceOhm / output;
    mTerminals = {.mGateOhm = parallel(input, mCircuit.mGateResistanceOhm),
                  .mSourceOhm =
                      Scalar{1} / (Scalar{1} / mCircuit.mSourceResistanceOhm + bypassSiemens),
                  .mDrainOhm = parallel(output, mCircuit.mDrainResistanceOhm)};
    std::ranges::fill(mChannels,
                      sChannel{.mJunctions = mRest,
                               .mInputVolt = -mOperatingPoint.mGateVolt,
                               .mBypassCurrent = bypassSiemens * mOperatingPoint.mSourceVolt});
}

template <typename Scalar>
Scalar CAtomJfet<Scalar>::processSample(sChannel& channel, Scalar input) const noexcept {
    const auto driven = std::clamp(input, -MAX_INPUT_VOLT, MAX_INPUT_VOLT) - channel.mInputVolt;
    const auto rest = mOperatingPoint.mDrainVolt;
    const auto supply = mCircuit.mSupplyVolt - rest;
    auto terminals = mTerminals;
    terminals.mGateVolt = mInputShare * driven;
    terminals.mSourceVolt = channel.mBypassCurrent * terminals.mSourceOhm;
    terminals.mDrainVolt =
        rest + channel.mOutputVolt + mSupplyShare * (supply - channel.mOutputVolt);
    channel.mJunctions = solve(terminals, channel.mJunctions);

    const auto currents = currentsAt(channel.mJunctions);
    const auto gate =
        terminals.mGateVolt - terminals.mGateOhm * (currents.mGateSource + currents.mGateDrain);
    const auto source = gate - channel.mJunctions.mGateSource;
    const auto drain = gate - channel.mJunctions.mGateDrain;
    const auto output = drain - rest - channel.mOutputVolt;
    channel.mInputVolt += mInputCharge * (driven - gate);
    channel.mBypassCurrent = mBypassSiemens * source - channel.mBypassCurrent;
    channel.mOutputVolt += mOutputCharge * output;
    return mLoadShare * output;
}

template <typename Scalar>
void CAtomJfet<Scalar>::process(tChannels channels, std::uint32_t sampleCount) noexcept {
    assert(channels.size() <= mChannels.size());
    for (std::size_t index = 0; index < channels.size(); ++index) {
        auto state = mChannels[index];
        auto* const samples = channels[index];
        for (std::uint32_t sample = 0; sample < sampleCount; ++sample)
            samples[sample] = processSample(state, samples[sample]);
        mChannels[index] = state;
    }
}

template <typename Scalar>
const sJfetOperatingPoint<Scalar>& CAtomJfet<Scalar>::operatingPoint() const noexcept {
    return mOperatingPoint;
}

template <typename Scalar> Scalar CAtomJfet<Scalar>::smallSignalGain() const noexcept {
    const auto gateOhm = mCircuit.mGateResistanceOhm;
    const auto driven = gateOhm / (gateOhm + mCircuit.mInputResistanceOhm);
    const auto bypassed = mCircuit.mBypassCapacitanceF > Scalar{0};
    const sTerminals terminals{
        .mGateOhm = driven * mCircuit.mInputResistanceOhm,
        .mSourceOhm = bypassed ? Scalar{0} : mCircuit.mSourceResistanceOhm,
        .mDrainOhm = parallel(mCircuit.mDrainResistanceOhm, mCircuit.mLoadResistanceOhm)};
    // The change of each junction for a change of one volt at the input.
    const auto currents = currentsAt(mRest);
    const auto change = slopes(terminals, currents).solve({driven, driven});
    const auto gate =
        driven - terminals.mGateOhm * (currents.mGateSourceSlope * change.mGateSource +
                                       currents.mGateDrainSlope * change.mGateDrain);
    return gate - change.mGateDrain;
}

template class CAtomJfet<float>;
template class CAtomJfet<double>;
} // namespace NDspAtoms
