#include "DspAtoms/AtomDiode.h"

#include "WrightOmega.h"

#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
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
CAtomDiode<Scalar>::CAtomDiode(const sDiodeModel& model) noexcept
    : mSaturationCurrentA(static_cast<Scalar>(model.mSaturationCurrentA)),
      mSeriesResistanceOhm(static_cast<Scalar>(model.mSeriesResistanceOhm)),
      mExponentVolt(static_cast<Scalar>(model.mEmissionCoefficient * THERMAL_VOLTAGE)),
      mExponentPerVolt(Scalar{1} / mExponentVolt) {
    // The solution divides by each of them.
    assert(model.mSaturationCurrentA > 0.0 && model.mEmissionCoefficient > 0.0 &&
           model.mSeriesResistanceOhm > 0.0);
    setSettings({});
    prepare(DEFAULT_SAMPLE_RATE_HZ);
}

template <typename Scalar> void CAtomDiode<Scalar>::prepare(Scalar sampleRateHz) noexcept {
    mSampleRateHz = sampleRateHz;
    mLogRatio.finish();
    mGain.finish();
}

template <typename Scalar> void CAtomDiode<Scalar>::setRampSeconds(Scalar seconds) noexcept {
    mRampSeconds = std::max(seconds, Scalar{0});
}

template <typename Scalar>
void CAtomDiode<Scalar>::setSettings(const sDiodeSettings<Scalar>& settings) noexcept {
    const auto resistance =
        std::clamp(settings.mResistanceOhm, Scalar{0}, MAX_RESISTANCE_OHM) + mSeriesResistanceOhm;
    const auto logRatio = std::log(mSaturationCurrentA * resistance * mExponentPerVolt);
    const auto gain =
        settings.mNormalized ? Scalar{1} / diodeVoltage(Scalar{1}, loadAt(logRatio)) : Scalar{1};
    const auto rampSamples = static_cast<std::uint32_t>(std::lround(mRampSeconds * mSampleRateHz));
    mLogRatio.setTarget(logRatio, rampSamples);
    mGain.setTarget(gain, rampSamples);
}

template <typename Scalar>
auto CAtomDiode<Scalar>::loadAt(Scalar logRatio) const noexcept -> sLoad {
    return {mExponentVolt * std::exp(logRatio), logRatio};
}

template <typename Scalar>
Scalar CAtomDiode<Scalar>::diodeVoltage(Scalar input, const sLoad& load) const noexcept {
    // Solves input = resistance * current + exponent * log(1 + current / saturation).
    const auto driven = std::abs(input) + load.mOffsetVolt;
    const auto omega = wrightOmega(mExponentPerVolt * driven + load.mLogRatio);
    // Both forms are the same number. The first one loses its digits at high levels, where it
    // subtracts two large values, and the second one near zero.
    const auto voltage = omega < Scalar{1} ? driven - omega * mExponentVolt
                                           : mExponentVolt * (std::log(omega) - load.mLogRatio);
    return std::copysign(std::max(voltage, Scalar{0}), input);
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
    for (auto* channel : channels) {
        auto* const samples = channel + start;
        for (std::uint32_t sample = 0; sample < sampleCount; ++sample)
            samples[sample] = gains[sample] * diodeVoltage(samples[sample], loads[sample]);
    }
}

template <typename Scalar>
void CAtomDiode<Scalar>::processSteady(std::span<Scalar> samples) const noexcept {
    const auto load = loadAt(mLogRatio.value());
    const auto gain = mGain.value();
    for (auto& sample : samples)
        sample = gain * diodeVoltage(sample, load);
}

template <typename Scalar>
void CAtomDiode<Scalar>::process(tChannels channels, std::uint32_t sampleCount) noexcept {
    std::uint32_t start = 0;
    while (start < sampleCount && mLogRatio.remainingSamples() > 0) {
        const auto length =
            std::min({sampleCount - start, mLogRatio.remainingSamples(), RAMP_CHUNK_SAMPLES});
        processRamp(channels, start, length);
        start += length;
    }
    if (start == sampleCount)
        return;
    for (auto* channel : channels)
        processSteady({channel + start, sampleCount - start});
}

template class CAtomDiode<float>;
template class CAtomDiode<double>;
} // namespace NDspAtoms
