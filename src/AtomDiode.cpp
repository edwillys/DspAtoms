#include "DspAtoms/AtomDiode.h"

#include "DspAtoms/Utils.h"
#include "WrightOmega.h"

#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <span>

namespace NDspAtoms {
namespace {
constexpr double BOLTZMANN_J_PER_K = 1.380649e-23, ELECTRON_CHARGE_C = 1.602176634e-19;
constexpr double TEMPERATURE_K = 293.15;
constexpr double THERMAL_VOLTAGE = BOLTZMANN_J_PER_K * TEMPERATURE_K / ELECTRON_CHARGE_C;
constexpr std::uint32_t RAMP_CHUNK_SAMPLES = 32;
} // namespace

template <typename Scalar>
CAtomDiode<Scalar>::CAtomDiode(const sDiodeModel& model, std::size_t antiAliasedChannels)
    : mSaturationCurrentA(static_cast<Scalar>(model.mSaturationCurrentA)),
      mSeriesResistanceOhm(static_cast<Scalar>(model.mSeriesResistanceOhm)),
      mExponentVolt(static_cast<Scalar>(model.mEmissionCoefficient * THERMAL_VOLTAGE)),
      mExponentPerVolt(Scalar{1} / mExponentVolt), mLast(antiAliasedChannels) {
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
    std::ranges::fill(mLast, sLast{});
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
    const auto gain =
        settings.mNormalized ? Scalar{1} / diodeVoltage(Scalar{1}, loadAt(logRatio)) : Scalar{1};
    const auto rampSamples = samplesIn(mRampSeconds, mSampleRateHz);
    mLogRatio.setTarget(logRatio, rampSamples);
    mGain.setTarget(gain, rampSamples);
    if (rampSamples > 0)
        return;
    for (auto& last : mLast)
        last = pointAt(last.mInput, loadAt(logRatio));
}

template <typename Scalar>
auto CAtomDiode<Scalar>::loadAt(Scalar logRatio) const noexcept -> sLoad {
    return {mExponentVolt * std::exp(logRatio), logRatio};
}

template <typename Scalar>
auto CAtomDiode<Scalar>::solve(Scalar magnitude, const sLoad& load) const noexcept -> sSolution {
    // With one diode: input = voltage + offset * (exp(voltage / exponent) - 1).
    const auto driven = magnitude + load.mOffsetVolt;
    const auto omega = wrightOmega(mExponentPerVolt * driven + load.mLogRatio);
    // Both forms are the same number. The first one loses its digits at high levels, where it
    // subtracts two large values, and the second one near zero.
    const auto voltage =
        std::max(omega < Scalar{1} ? driven - omega * mExponentVolt
                                   : mExponentVolt * (std::log(omega) - load.mLogRatio),
                 Scalar{0});
    // One step of Newton's method adds the other diode. It is exact for quiet signals, where that
    // diode matters most.
    const auto leakage = -std::expm1(-mExponentPerVolt * voltage);
    const auto conducted = driven - voltage + load.mOffsetVolt * (Scalar{1} - leakage);
    const auto slope = Scalar{1} + mExponentPerVolt * conducted;
    return {voltage, load.mOffsetVolt * leakage / slope, leakage, slope};
}

template <typename Scalar>
Scalar CAtomDiode<Scalar>::diodeVoltage(Scalar input, const sLoad& load) const noexcept {
    const auto solution = solve(std::abs(input), load);
    return std::copysign(solution.mVoltage - solution.mCorrection, input);
}

template <typename Scalar>
auto CAtomDiode<Scalar>::pointAt(Scalar input, const sLoad& load) const noexcept -> sLast {
    const auto magnitude = std::abs(input);
    const auto solution = solve(magnitude, load);
    const auto voltage = solution.mVoltage;
    // The integral of the voltage over the input, by parts. It is flat around the solution, so the
    // correction enters only with its square.
    const auto integral =
        voltage * (magnitude - voltage / Scalar{2}) -
        mExponentVolt * (magnitude - voltage - load.mOffsetVolt * solution.mLeakage) +
        solution.mSlope * solution.mCorrection * solution.mCorrection / Scalar{2};
    return {input, std::copysign(voltage - solution.mCorrection, input), integral};
}

template <typename Scalar>
Scalar CAtomDiode<Scalar>::averageVoltage(Scalar input, const sLoad& load,
                                          sLast& last) const noexcept {
    const auto next = pointAt(input, load);
    const auto change = input - last.mInput;
    // Below this share of the voltages in the integral, the difference has too few digits, and the
    // curve is straight.
    constexpr auto SMALLEST_CHANGE = static_cast<Scalar>(0.01);
    const auto scale = mExponentVolt + load.mOffsetVolt + std::abs(input);
    const auto average = std::abs(change) < SMALLEST_CHANGE * scale
                             ? (next.mVoltage + last.mVoltage) / Scalar{2}
                             : (next.mIntegral - last.mIntegral) / change;
    last = next;
    return average;
}

template <typename Scalar>
void CAtomDiode<Scalar>::processRamp(tChannels channels, std::uint32_t start,
                                     std::uint32_t sampleCount) noexcept {
    std::array<Scalar, RAMP_CHUNK_SAMPLES> logRatios;
    std::array<Scalar, RAMP_CHUNK_SAMPLES> gains;
    std::array<sLoad, RAMP_CHUNK_SAMPLES> loads;
    mLogRatio.advance(std::span{logRatios}.first(sampleCount));
    mGain.advance(std::span{gains}.first(sampleCount));
    std::transform(logRatios.begin(), logRatios.begin() + sampleCount, loads.begin(),
                   [this](Scalar logRatio) { return loadAt(logRatio); });
    for (std::size_t channel = 0; channel < channels.size(); ++channel) {
        const std::span samples{channels[channel] + start, sampleCount};
        if (mLast.empty())
            for (std::size_t sample = 0; sample < samples.size(); ++sample)
                samples[sample] = gains[sample] * diodeVoltage(samples[sample], loads[sample]);
        else
            for (std::size_t sample = 0; sample < samples.size(); ++sample) {
                // The integral of the last input belongs to the load before this one.
                auto last = pointAt(mLast[channel].mInput, loads[sample]);
                samples[sample] =
                    gains[sample] * averageVoltage(samples[sample], loads[sample], last);
                mLast[channel] = last;
            }
    }
}

template <typename Scalar>
void CAtomDiode<Scalar>::processSteady(std::span<Scalar> samples, sLast* last) const noexcept {
    const auto load = loadAt(mLogRatio.value());
    const auto gain = mGain.value();
    if (last == nullptr) {
        for (auto& sample : samples)
            sample = gain * diodeVoltage(sample, load);
        return;
    }
    for (auto& sample : samples)
        sample = gain * averageVoltage(sample, load, *last);
}

template <typename Scalar>
void CAtomDiode<Scalar>::process(tChannels channels, std::uint32_t sampleCount) noexcept {
    assert(mLast.empty() || channels.size() <= mLast.size());
    std::uint32_t start = 0;
    while (start < sampleCount && mLogRatio.remainingSamples() > 0) {
        const auto length =
            std::min({sampleCount - start, mLogRatio.remainingSamples(), RAMP_CHUNK_SAMPLES});
        processRamp(channels, start, length);
        start += length;
    }
    if (start == sampleCount)
        return;
    for (std::size_t channel = 0; channel < channels.size(); ++channel)
        processSteady({channels[channel] + start, sampleCount - start},
                      mLast.empty() ? nullptr : &mLast[channel]);
}

template class CAtomDiode<float>;
template class CAtomDiode<double>;
} // namespace NDspAtoms
