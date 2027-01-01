#include "DspAtoms/AtomDiode.h"

#include "DspAtoms/LinearRamp.h"
#include "DspAtoms/Utils.h"
#include "FastMath.h"
#include "WrightOmega.h"

#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <span>
#include <utility>

namespace NDspAtoms {
namespace {
constexpr double BOLTZMANN_J_PER_K = 1.380649e-23, ELECTRON_CHARGE_C = 1.602176634e-19;
constexpr double TEMPERATURE_K = 293.15;
constexpr double THERMAL_VOLTAGE = BOLTZMANN_J_PER_K * TEMPERATURE_K / ELECTRON_CHARGE_C;
} // namespace

template <typename Scalar>
CAtomDiode<Scalar>::CAtomDiode(const sDiodeModel& model, std::size_t antiAliasedChannels)
    : mSaturationCurrentA(static_cast<Scalar>(model.mSaturationCurrentA)),
      mSeriesResistanceOhm(static_cast<Scalar>(model.mSeriesResistanceOhm)),
      mExponentVolt(static_cast<Scalar>(model.mEmissionCoefficient * THERMAL_VOLTAGE)),
      mExponentPerVolt(Scalar{1} / mExponentVolt), mLastInputs(antiAliasedChannels) {
    // The solution divides by each of them.
    assert(model.mSaturationCurrentA > 0.0 && model.mEmissionCoefficient > 0.0 &&
           model.mSeriesResistanceOhm >= 0.0);
    setSettings({});
    prepare(DEFAULT_SAMPLE_RATE_HZ);
}

template <typename Scalar> void CAtomDiode<Scalar>::prepare(Scalar sampleRateHz) noexcept {
    mSampleRateHz = sampleRateHz;
    reset();
}

template <typename Scalar> void CAtomDiode<Scalar>::reset() noexcept {
    mLogRatio.finish();
    mGain.finish();
    std::ranges::fill(mLastInputs, Scalar{0});
}

template <typename Scalar> void CAtomDiode<Scalar>::setRampSeconds(Scalar seconds) noexcept {
    mRampSeconds = std::max(seconds, Scalar{0});
}

template <typename Scalar>
void CAtomDiode<Scalar>::setSettings(const sDiodeSettings<Scalar>& settings) noexcept {
    const auto resistance = std::max(
        std::clamp(settings.mResistanceOhm, Scalar{0}, MAX_RESISTANCE_OHM) + mSeriesResistanceOhm,
        MIN_RESISTANCE_OHM);
    const auto logRatio = std::log(mSaturationCurrentA * resistance * mExponentPerVolt);
    const auto gain = settings.mNormalized ? Scalar{1} / fullScaleVoltage(logRatio) : Scalar{1};
    const auto rampSamples = samplesIn(mRampSeconds, mSampleRateHz);
    mLogRatio.setTarget(logRatio, rampSamples);
    mGain.setTarget(gain, rampSamples);
}

template <typename Scalar>
Scalar CAtomDiode<Scalar>::fullScaleVoltage(Scalar logRatio) const noexcept {
    std::array samples{Scalar{1}};
    const auto load = loadAt(logRatio, std::exp(logRatio));
    clip(samples, [&load](std::size_t) { return load; });
    return samples[0];
}

template <typename Scalar>
auto CAtomDiode<Scalar>::loadAt(Scalar logRatio, Scalar ratio) const noexcept -> sLoad {
    return {mExponentVolt * ratio, logRatio, ratio};
}

template <typename Scalar>
template <typename LoadOf>
void CAtomDiode<Scalar>::findOmegas(std::span<const Scalar> inputs, LoadOf loadOf,
                                    sOmegas& omegas) const noexcept {
    // With one diode: input = voltage + offset * (exp(voltage / exponent) - 1).
    for (std::size_t sample = 0; sample < inputs.size(); ++sample) {
        const auto load = loadOf(sample);
        omegas.mValues[sample] =
            mExponentPerVolt * (std::abs(inputs[sample]) + load.mOffsetVolt) + load.mLogRatio;
    }
    wrightOmega(std::span{omegas.mValues}.first(inputs.size()),
                std::span{omegas.mLogarithms}.first(inputs.size()));
}

template <typename Scalar>
auto CAtomDiode<Scalar>::solve(Scalar magnitude, const sLoad& load, Scalar omega,
                               Scalar logOmega) const noexcept -> sSolution {
    const auto driven = magnitude + load.mOffsetVolt;
    // Both forms are the same number. The first one loses its digits at high levels, where it
    // subtracts two large values, and the second one near zero.
    const auto low = driven - omega * mExponentVolt;
    const auto high = mExponentVolt * (logOmega - load.mLogRatio);
    const auto voltage = std::max(omega < Scalar{1} ? low : high, Scalar{0});
    // One step of Newton's method adds the other diode. It is exact for quiet signals, where that
    // diode matters most. Its exponential function is the ratio over omega.
    const auto leakage = std::max(Scalar{1} - load.mRatio / omega, Scalar{0});
    const auto conducted = driven - voltage + load.mOffsetVolt * (Scalar{1} - leakage);
    const auto slope = Scalar{1} + mExponentPerVolt * conducted;
    return {voltage, load.mOffsetVolt * leakage / slope, leakage, slope};
}

template <typename Scalar>
template <typename LoadOf>
void CAtomDiode<Scalar>::clip(std::span<Scalar> samples, LoadOf loadOf) const noexcept {
    sOmegas omegas;
    findOmegas<LoadOf>(samples, loadOf, omegas);
    for (std::size_t sample = 0; sample < samples.size(); ++sample) {
        const auto input = samples[sample];
        const auto solution = solve(std::abs(input), loadOf(sample), omegas.mValues[sample],
                                    omegas.mLogarithms[sample]);
        samples[sample] = std::copysign(solution.mVoltage - solution.mCorrection, input);
    }
}

template <typename Scalar>
template <typename LoadOf>
void CAtomDiode<Scalar>::findPoints(std::span<const Scalar> inputs, LoadOf loadOf,
                                    sPoints& points) const noexcept {
    sOmegas omegas;
    findOmegas(inputs, loadOf, omegas);
    for (std::size_t sample = 0; sample < inputs.size(); ++sample) {
        const auto load = loadOf(sample);
        const auto magnitude = std::abs(inputs[sample]);
        const auto solution =
            solve(magnitude, load, omegas.mValues[sample], omegas.mLogarithms[sample]);
        const auto voltage = solution.mVoltage;
        points.mVoltages[sample] = std::copysign(voltage - solution.mCorrection, inputs[sample]);
        // The integral of the voltage over the input, by parts. It is flat around the solution, so
        // the correction enters only with its square.
        points.mIntegrals[sample] =
            voltage * (magnitude - voltage / Scalar{2}) -
            mExponentVolt * (magnitude - voltage - load.mOffsetVolt * solution.mLeakage) +
            solution.mSlope * solution.mCorrection * solution.mCorrection / Scalar{2};
    }
}

template <typename Scalar>
Scalar CAtomDiode<Scalar>::averageVoltage(Scalar lastInput, const sPoint& last, Scalar input,
                                          const sPoint& next, const sLoad& load) const noexcept {
    // Below this share of the voltages in the integral, the difference has too few digits, and the
    // curve is straight.
    constexpr auto SMALLEST_CHANGE = static_cast<Scalar>(0.01);
    const auto change = input - lastInput;
    const auto scale = mExponentVolt + load.mOffsetVolt + std::abs(input);
    const auto straight = std::abs(change) < SMALLEST_CHANGE * scale;
    const auto middle = (next.mVoltage + last.mVoltage) / Scalar{2};
    // Divides by 1 if the result is not used, so that no branch is needed.
    const auto average = (next.mIntegral - last.mIntegral) / (straight ? Scalar{1} : change);
    return straight ? middle : average;
}

template <typename Scalar>
void CAtomDiode<Scalar>::processRamp(tChannels channels, std::uint32_t start,
                                     std::uint32_t sampleCount) noexcept {
    std::array<Scalar, CHUNK_SAMPLES> logRatios;
    std::array<Scalar, CHUNK_SAMPLES> gains;
    mLogRatio.advance(std::span{logRatios}.first(sampleCount));
    mGain.advance(std::span{gains}.first(sampleCount));
    auto ratios = logRatios;
    fastExp(std::span{ratios}.first(sampleCount));
    const auto loadOf = [&](std::size_t sample) {
        return loadAt(logRatios[sample], ratios[sample]);
    };
    for (std::size_t channel = 0; channel < channels.size(); ++channel) {
        const std::span samples{channels[channel] + start, sampleCount};
        if (mLastInputs.empty()) {
            clip(samples, loadOf);
        } else {
            tInputs inputs;
            inputs[0] = std::exchange(mLastInputs[channel], samples.back());
            std::ranges::copy(samples, inputs.begin() + 1);
            // Both points need the same load, so the last one is not reused.
            sPoints last;
            sPoints next;
            findPoints(std::span<const Scalar>{inputs}.first(sampleCount), loadOf, last);
            findPoints(std::span<const Scalar>{inputs}.subspan(1, sampleCount), loadOf, next);
            for (std::size_t sample = 0; sample < sampleCount; ++sample)
                samples[sample] =
                    averageVoltage(inputs[sample], last.at(sample), inputs[sample + 1],
                                   next.at(sample), loadOf(sample));
        }
        for (std::size_t sample = 0; sample < sampleCount; ++sample)
            samples[sample] *= gains[sample];
    }
}

template <typename Scalar>
void CAtomDiode<Scalar>::processSteady(std::span<Scalar> samples,
                                       Scalar* lastInput) const noexcept {
    const auto load = loadAt(mLogRatio.value(), std::exp(mLogRatio.value()));
    const auto gain = mGain.value();
    const auto loadOf = [&load](std::size_t) { return load; };
    if (lastInput == nullptr) {
        clip(samples, loadOf);
    } else {
        tInputs inputs;
        inputs[0] = std::exchange(*lastInput, samples.back());
        std::ranges::copy(samples, inputs.begin() + 1);
        sPoints points;
        findPoints(std::span<const Scalar>{inputs}.first(samples.size() + 1), loadOf, points);
        for (std::size_t sample = 0; sample < samples.size(); ++sample)
            samples[sample] = averageVoltage(inputs[sample], points.at(sample), inputs[sample + 1],
                                             points.at(sample + 1), load);
    }
    for (auto& sample : samples)
        sample *= gain;
}

template <typename Scalar>
void CAtomDiode<Scalar>::process(tChannels channels, std::uint32_t sampleCount) noexcept {
    assert(mLastInputs.empty() || channels.size() <= mLastInputs.size());
    std::uint32_t start = 0;
    while (start < sampleCount && mLogRatio.remainingSamples() > 0) {
        const auto length =
            std::min({sampleCount - start, mLogRatio.remainingSamples(), CHUNK_SAMPLES});
        processRamp(channels, start, length);
        start += length;
    }
    for (; start < sampleCount; start += CHUNK_SAMPLES)
        for (std::size_t channel = 0; channel < channels.size(); ++channel)
            processSteady({channels[channel] + start, std::min(sampleCount - start, CHUNK_SAMPLES)},
                          mLastInputs.empty() ? nullptr : &mLastInputs[channel]);
}

template class CAtomDiode<float>;
template class CAtomDiode<double>;
} // namespace NDspAtoms
