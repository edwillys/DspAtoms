#include "DspAtoms/filter/AtomAnalogPhaseEq.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstdint>
#include <gtest/gtest.h>
#include <numbers>
#include <vector>

namespace {
constexpr std::uint32_t BAND_COUNT = 2;
using NDspAtoms::eBandShape;

/** Gain and phase of a settled tone. */
template <typename Process>
std::complex<double> measureToneResponse(double sampleRateHz, double frequencyHz,
                                         const Process& process) {
    constexpr std::uint32_t BLOCK_SIZE = 257;
    constexpr std::uint32_t MEASURE_START_SAMPLE = 44100;
    constexpr std::uint32_t SAMPLE_COUNT = MEASURE_START_SAMPLE * 2;
    const auto step = 2.0 * std::numbers::pi * frequencyHz / sampleRateHz;
    std::vector<double> samples(SAMPLE_COUNT);
    for (std::uint32_t sample = 0; sample < SAMPLE_COUNT; ++sample)
        samples[sample] = std::sin(step * sample);
    for (std::uint32_t offset = 0; offset < SAMPLE_COUNT; offset += BLOCK_SIZE)
        process(std::array{samples.data() + offset}, std::min(BLOCK_SIZE, SAMPLE_COUNT - offset));
    std::complex<double> response;
    for (std::uint32_t sample = MEASURE_START_SAMPLE; sample < SAMPLE_COUNT; ++sample)
        response +=
            samples[sample] * std::complex{std::sin(step * sample), std::cos(step * sample)};
    return response * (2.0 / MEASURE_START_SAMPLE);
}

std::complex<double> measureToneResponse(NDspAtoms::CAtomAnalogPhaseEq<double>& atom,
                                         double sampleRateHz, double frequencyHz) {
    return measureToneResponse(sampleRateHz, frequencyHz, [&](const auto& channels, auto length) {
        atom.process(channels, length);
    });
}
} // namespace

TEST(AtomAnalogPhaseEq, RepeatedSettingsRemainCorrectAfterResetAndSampleRateChanges) {
    constexpr double FIRST_RATE_HZ = 48000.0;
    constexpr double SECOND_RATE_HZ = 96000.0;
    constexpr double CUTOFF_HZ = 4000.0;
    constexpr double PROBE_HZ = 5000.0;
    constexpr double TOLERANCE = 1.0e-3;
    NDspAtoms::sBandSettings<double> settings{CUTOFF_HZ, 0.0,   1.0,
                                              true,      false, eBandShape::HIGH_CUT};
    settings.mSlopeDb = 48.0;
    NDspAtoms::CAtomAnalogPhaseEq<double> atom(BAND_COUNT);
    NDspAtoms::CAtomEq<double> reference(BAND_COUNT);
    for (const auto rate : {FIRST_RATE_HZ, SECOND_RATE_HZ}) {
        atom.prepare(rate);
        reference.prepare(rate);
        atom.setBand(0, settings);
        atom.setBand(0, settings);
        reference.setBand(0, settings);
        EXPECT_NEAR(atom.getMagnitude(PROBE_HZ), reference.getMagnitude(PROBE_HZ), TOLERANCE);
        atom.reset();
        atom.setBand(0, settings);
        EXPECT_NEAR(atom.getMagnitude(PROBE_HZ), reference.getMagnitude(PROBE_HZ), TOLERANCE);
        settings.mFrequencyHz *= 1.5;
    }
}

// NOLINTNEXTLINE(readability-function-cognitive-complexity) - Assert macros add hidden branches.
TEST(AtomAnalogPhaseEq, FollowsTheAnalogMagnitudeAndPhaseNearNyquist) {
    constexpr double SAMPLE_RATE_HZ = 48000.0;
    constexpr double CUTOFF_HZ = 12000.0;
    constexpr double MAGNITUDE_TOLERANCE_DB = 0.05;
    constexpr double PHASE_TOLERANCE_DEGREES = 1.0;
    NDspAtoms::sBandSettings<double> settings{CUTOFF_HZ, 0.0,   1.0,
                                              true,      false, eBandShape::HIGH_CUT};
    settings.mSlopeDb = NDspAtoms::SLOPE_DB_PER_BIQUAD;
    for (const auto frequencyHz : {1000.0, 5000.0, 12000.0, 18000.0, 20000.0}) {
        NDspAtoms::CAtomAnalogPhaseEq<double> atom(BAND_COUNT);
        atom.prepare(SAMPLE_RATE_HZ);
        atom.setBand(0, settings);
        const auto measured = measureToneResponse(atom, SAMPLE_RATE_HZ, frequencyHz);
        const auto delayPhase =
            2.0 * std::numbers::pi * frequencyHz * atom.latencySamples() / SAMPLE_RATE_HZ;
        const std::complex<double> s{0.0, frequencyHz / CUTOFF_HZ};
        const auto analog = 1.0 / (s * s + std::numbers::sqrt2 * s + 1.0);
        const auto error = measured * std::polar(1.0, delayPhase) / analog;
        SCOPED_TRACE(frequencyHz);
        EXPECT_NEAR(20.0 * std::log10(std::abs(error)), 0.0, MAGNITUDE_TOLERANCE_DB);
        EXPECT_NEAR(std::arg(error) * 180.0 / std::numbers::pi, 0.0, PHASE_TOLERANCE_DEGREES);
    }
}

TEST(AtomAnalogPhaseEq, NotchReachesTheSameNullAsTheEqAtom) {
    constexpr double SAMPLE_RATE_HZ = 48000.0;
    constexpr double CENTRE_HZ = SAMPLE_RATE_HZ * 21.0 / 1024.0;
    constexpr double QUALITY = 10.0;
    constexpr double MAXIMUM_NULL_MAGNITUDE = 0.01;
    const NDspAtoms::sBandSettings<double> settings{CENTRE_HZ, 0.0,   QUALITY,
                                                    true,      false, eBandShape::NOTCH};

    NDspAtoms::CAtomAnalogPhaseEq<double> atom(BAND_COUNT);
    atom.prepare(SAMPLE_RATE_HZ);
    atom.setBand(0, settings);
    NDspAtoms::CAtomEq<double> reference(BAND_COUNT);
    reference.prepare(SAMPLE_RATE_HZ);
    reference.setBand(0, settings);

    const auto measured = measureToneResponse(atom, SAMPLE_RATE_HZ, CENTRE_HZ);
    EXPECT_NEAR(std::abs(measured), reference.getMagnitude(CENTRE_HZ), MAXIMUM_NULL_MAGNITUDE);
}

TEST(AtomAnalogPhaseEq, ReportedLatencyMatchesTheMeasuredImpulseDelay) {
    constexpr std::array SAMPLE_RATES_HZ{44100.0, 48000.0, 96000.0};
    for (const auto sampleRate : SAMPLE_RATES_HZ) {
        NDspAtoms::CAtomAnalogPhaseEq<double> atom(BAND_COUNT);
        atom.prepare(sampleRate);
        const auto latency = atom.latencySamples();
        std::vector<double> samples(2 * static_cast<std::size_t>(latency));
        samples[0] = 1.0;
        const std::array channels{samples.data()};
        atom.process(channels, static_cast<std::uint32_t>(samples.size()));
        const auto peak = std::distance(
            samples.begin(),
            std::max_element(samples.begin(), samples.end(), [](double left, double right) {
                return std::abs(left) < std::abs(right);
            }));
        EXPECT_EQ(peak, latency) << "sampleRate=" << sampleRate;
    }
}

TEST(AtomAnalogPhaseEq, LowFrequencyHighQBellMatchesTheEqAtom) {
    constexpr double SAMPLE_RATE_HZ = 44100.0;
    constexpr double CENTRE_HZ = 200.0;
    constexpr double GAIN_DB = 12.0;
    constexpr double QUALITY = 8.0;
    constexpr double PROBE_FREQUENCY_HZ = 200.0;
    NDspAtoms::CAtomAnalogPhaseEq<double> atom(BAND_COUNT);
    atom.prepare(SAMPLE_RATE_HZ);
    atom.setBand(0, {CENTRE_HZ, GAIN_DB, QUALITY, true, false, eBandShape::BELL});
    const auto measured = measureToneResponse(atom, SAMPLE_RATE_HZ, PROBE_FREQUENCY_HZ);
    NDspAtoms::CAtomEq<double> reference(BAND_COUNT);
    reference.prepare(SAMPLE_RATE_HZ);
    reference.setBand(0, {CENTRE_HZ, GAIN_DB, QUALITY, true, false, eBandShape::BELL});
    const auto expected = reference.getMagnitude(PROBE_FREQUENCY_HZ);
    const auto magnitudeErrorDb = 20.0 * std::log10(std::abs(measured) / expected);
    EXPECT_TRUE(std::isfinite(measured.real()));
    EXPECT_TRUE(std::isfinite(measured.imag()));
    EXPECT_NEAR(magnitudeErrorDb, 0.0, 1.0);
}

namespace {
constexpr double FADE_TONE_HZ = 100.0;

/** Largest step of a steady tone after the band changes, for changes along the whole period. */
double largestStepAfterChange(const NDspAtoms::sBandSettings<double>& before,
                              const NDspAtoms::sBandSettings<double>& after) {
    constexpr double SAMPLE_RATE_HZ = 48000.0;
    constexpr std::uint32_t BLOCK_SIZE = 60;
    constexpr std::uint32_t PERIOD_BLOCKS = 8;
    constexpr std::uint32_t WARMUP_BLOCKS = 20 * PERIOD_BLOCKS;
    constexpr std::uint32_t BLOCK_COUNT = 2 * WARMUP_BLOCKS;
    auto largestStep = 0.0;
    for (std::uint32_t phase = 0; phase < PERIOD_BLOCKS; ++phase) {
        NDspAtoms::CAtomAnalogPhaseEq<double> atom(BAND_COUNT);
        atom.prepare(SAMPLE_RATE_HZ);
        atom.setBand(0, before);
        std::vector<double> samples(std::size_t{BLOCK_COUNT} * BLOCK_SIZE);
        for (std::size_t sample = 0; sample < samples.size(); ++sample)
            samples[sample] = std::sin(2.0 * std::numbers::pi * FADE_TONE_HZ *
                                       static_cast<double>(sample) / SAMPLE_RATE_HZ);
        for (std::uint32_t block = 0; block < BLOCK_COUNT; ++block) {
            if (block == WARMUP_BLOCKS + phase)
                atom.setBand(0, after);
            atom.process(std::array{samples.data() + std::size_t{block} * BLOCK_SIZE}, BLOCK_SIZE);
        }
        for (auto sample = samples.size() / 2; sample < samples.size(); ++sample)
            largestStep = std::max(largestStep, std::abs(samples[sample] - samples[sample - 1]));
    }
    return largestStep;
}
} // namespace

TEST(AtomAnalogPhaseEq, ShapeAndBypassChangesFadeWithoutAStep) {
    constexpr double GAIN_DB = 12.0;
    // The boosted tone alone moves by 0.052 from one sample to the next.
    constexpr double MAX_STEP = 0.1;
    NDspAtoms::sBandSettings<double> bell{FADE_TONE_HZ, GAIN_DB, 1.0,
                                          true,         false,   eBandShape::BELL};
    bell.mSlopeDb = NDspAtoms::SLOPE_DB_PER_BIQUAD;
    auto notch = bell;
    notch.mShape = eBandShape::NOTCH;
    auto bypassed = bell;
    bypassed.mBypassed = true;
    EXPECT_LT(largestStepAfterChange(bell, notch), MAX_STEP);
    EXPECT_LT(largestStepAfterChange(bell, bypassed), MAX_STEP);
    EXPECT_LT(largestStepAfterChange(bypassed, bell), MAX_STEP);
}
