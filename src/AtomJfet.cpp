#include "DspAtoms/AtomJfet.h"

#include "DspAtoms/LinearRamp.h"
#include "DspAtoms/Utils.h"

#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <numbers>
#include <span>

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
// Below this multiple of the thermal voltage, the current of a diode no longer changes: what is
// left out is 2e-9 of its saturation current.
template <typename Scalar> constexpr auto OFF_VOLTAGES = Scalar{-20};
// Newton's method squares the error, so after a step this small, a nanovolt of it is left.
template <typename Scalar> constexpr auto SMALL_STEP_VOLT = static_cast<Scalar>(1e-5);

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
      mRest{Scalar{0}, -circuit.mSupplyVolt},
      mLogSourceResistance(std::log(circuit.mSourceResistanceOhm)), mChannels(channelCount) {
    constexpr auto NONE = Scalar{0};
    assert(model.mTransconductanceAPerV2 > NONE && model.mThresholdVolt < NONE &&
           model.mGateSaturationCurrentA > NONE);
    assert(circuit.mInputCapacitanceF > NONE && circuit.mOutputCapacitanceF > NONE &&
           circuit.mGateResistanceOhm > NONE && circuit.mSourceResistanceOhm > NONE &&
           circuit.mDrainResistanceOhm > NONE && circuit.mLoadResistanceOhm > NONE);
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
auto CAtomJfet<Scalar>::slopes(const sTerminals& terminals,
                               const sCurrents& currents) noexcept -> sMatrix {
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
auto CAtomJfet<Scalar>::solve(const sTerminals& terminals,
                              sJunctions junctions) const noexcept -> sJunctions {
    // Rounding with float does not allow smaller steps than the root.
    const auto tolerance =
        std::max(std::sqrt(std::numeric_limits<Scalar>::epsilon()), SMALL_STEP_VOLT<Scalar>);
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

template <typename Scalar> void CAtomJfet<Scalar>::findOperatingPoint(Scalar sourceOhm) noexcept {
    // Capacitors carry no direct current.
    const sTerminals terminals{.mGateVolt = Scalar{0},
                               .mGateOhm = mCircuit.mGateResistanceOhm,
                               .mSourceVolt = Scalar{0},
                               .mSourceOhm = sourceOhm,
                               .mDrainVolt = mCircuit.mSupplyVolt,
                               .mDrainOhm = mCircuit.mDrainResistanceOhm};
    mRest = solve(terminals, mRest);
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

template <typename Scalar>
Scalar CAtomJfet<Scalar>::sourceOhm(Scalar resistanceOhm) const noexcept {
    return resistanceOhm / (Scalar{1} + mBypassSiemens / Scalar{2} * resistanceOhm);
}

template <typename Scalar> Scalar CAtomJfet<Scalar>::sourceResistance() const noexcept {
    return std::exp(mLogSourceResistance.value());
}

template <typename Scalar> void CAtomJfet<Scalar>::setSourceResistance(Scalar ohm) noexcept {
    assert(ohm > Scalar{0});
    const auto target = std::log(ohm);
    if (!isSameValue(target, mLogSourceResistance.target()))
        mLogSourceResistance.setTarget(target,
                                       samplesIn(DEFAULT_RAMP_SECONDS<Scalar>, mSampleRateHz));
}

template <typename Scalar> void CAtomJfet<Scalar>::reset() noexcept {
    mLogSourceResistance.finish();
    mPieceRemaining = 0;
    // Always from the same guess, because the search leaves a small error that depends on it.
    mRest = {Scalar{0}, -mCircuit.mSupplyVolt};
    findOperatingPoint(sourceResistance());
    mTerminals.mSourceOhm = sourceOhm(sourceResistance());
    std::ranges::fill(mChannels, sChannel{.mJunctions = mRest,
                                          .mInputVolt = -mOperatingPoint.mGateVolt,
                                          .mBypassCurrent = mBypassSiemens / Scalar{2} *
                                                            mOperatingPoint.mSourceVolt});
}

template <typename Scalar> void CAtomJfet<Scalar>::prepare(Scalar sampleRateHz) noexcept {
    mSampleRateHz = sampleRateHz;
    // The trapezoidal rule turns a capacitor into a resistance and a voltage from the past.
    const auto capacitorOhm = [sampleRateHz](Scalar farad) {
        return Scalar{1} / (Scalar{2} * farad * sampleRateHz);
    };
    const auto inputCapacitor = capacitorOhm(mCircuit.mInputCapacitanceF);
    const auto outputCapacitor = capacitorOhm(mCircuit.mOutputCapacitanceF);
    const auto input = mCircuit.mInputResistanceOhm + inputCapacitor;
    const auto output = mCircuit.mLoadResistanceOhm + outputCapacitor;
    mInputShare = mCircuit.mGateResistanceOhm / (mCircuit.mGateResistanceOhm + input);
    mInputCharge = Scalar{2} * inputCapacitor / input;
    mBypassSiemens = Scalar{2} * (Scalar{2} * mCircuit.mBypassCapacitanceF * sampleRateHz);
    mSupplyShare = output / (output + mCircuit.mDrainResistanceOhm);
    mOutputCharge = Scalar{2} * outputCapacitor / output;
    mLoadShare = mCircuit.mLoadResistanceOhm / output;
    mTerminals = {.mGateOhm = parallel(input, mCircuit.mGateResistanceOhm),
                  .mDrainOhm = parallel(output, mCircuit.mDrainResistanceOhm)};
    reset();
}

template <typename Scalar>
Scalar CAtomJfet<Scalar>::processSample(sChannel& channel, Scalar input,
                                        const sBias& bias) const noexcept {
    const auto driven = std::clamp(input, -MAX_INPUT_VOLT, MAX_INPUT_VOLT) - channel.mInputVolt;
    const auto rest = bias.mDrainVolt;
    const auto supply = mCircuit.mSupplyVolt - rest;
    auto terminals = mTerminals;
    terminals.mGateVolt = mInputShare * driven;
    terminals.mSourceOhm = bias.mSourceOhm;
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

template <typename Scalar> void CAtomJfet<Scalar>::startGlidePiece() noexcept {
    mPieceRemaining = std::min(mLogSourceResistance.remainingSamples(), GLIDE_PIECE_SAMPLES);
    std::array<Scalar, GLIDE_PIECE_SAMPLES> logResistances;
    mLogSourceResistance.advance(std::span{logResistances}.first(mPieceRemaining));
    const auto previousSourceOhm = mTerminals.mSourceOhm;
    const auto previous = mOperatingPoint;
    const auto resistance = sourceResistance();
    findOperatingPoint(resistance);
    mTerminals.mSourceOhm = sourceOhm(resistance);
    // The resistance and the operating point are nearly straight over such a short piece.
    const auto share = Scalar{1} / static_cast<Scalar>(mPieceRemaining);
    mGlideStep = {.mBias = {share * (mTerminals.mSourceOhm - previousSourceOhm),
                            share * (mOperatingPoint.mDrainVolt - previous.mDrainVolt)},
                  // Charges the bypass capacitor to the new operating point, which it would reach
                  // only slowly.
                  .mBypassCurrent = share * mBypassSiemens / Scalar{2} *
                                    (mOperatingPoint.mSourceVolt - previous.mSourceVolt)};
}

template <typename Scalar>
void CAtomJfet<Scalar>::processGlide(tChannels channels, std::uint32_t start,
                                     std::uint32_t sampleCount) noexcept {
    const auto& step = mGlideStep.mBias;
    for (std::size_t index = 0; index < channels.size(); ++index) {
        // Counts down to the end of the piece, so its last sample is exact.
        auto remaining = mPieceRemaining;
        for (auto& sample : std::span{channels[index] + start, sampleCount}) {
            const auto distance = static_cast<Scalar>(--remaining);
            const sBias bias{mTerminals.mSourceOhm - distance * step.mSourceOhm,
                             mOperatingPoint.mDrainVolt - distance * step.mDrainVolt};
            mChannels[index].mBypassCurrent += mGlideStep.mBypassCurrent;
            sample = processSample(mChannels[index], sample, bias);
        }
    }
    mPieceRemaining -= sampleCount;
}

template <typename Scalar>
void CAtomJfet<Scalar>::process(tChannels channels, std::uint32_t sampleCount) noexcept {
    assert(channels.size() <= mChannels.size());
    std::uint32_t start = 0;
    while (start < sampleCount &&
           (mPieceRemaining > 0 || mLogSourceResistance.remainingSamples() > 0)) {
        if (mPieceRemaining == 0)
            startGlidePiece();
        const auto length = std::min(sampleCount - start, mPieceRemaining);
        processGlide(channels, start, length);
        start += length;
    }
    const sBias bias{mTerminals.mSourceOhm, mOperatingPoint.mDrainVolt};
    for (std::size_t index = 0; index < channels.size(); ++index) {
        auto state = mChannels[index];
        for (auto& sample : std::span{channels[index], sampleCount}.subspan(start))
            sample = processSample(state, sample, bias);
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
        .mSourceOhm = bypassed ? Scalar{0} : sourceResistance(),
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
