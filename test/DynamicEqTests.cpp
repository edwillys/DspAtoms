#include "DspAtoms/DynamicEq.h"

#include <array>
#include <cmath>
#include <gtest/gtest.h>
#include <numbers>

namespace {
struct sDetectorTone {
    double mSampleRateHz;
    double mFrequencyHz;
    double mAmplitude;
    std::uint32_t mSampleCount;
};

template <std::size_t Channels>
double processSample(NDspAtoms::CDynamicDetector<double>& detector,
                     const std::array<double, Channels>& input) {
    std::array<const double*, Channels> channels;
    for (std::size_t channel = 0; channel < Channels; ++channel)
        channels[channel] = &input[channel];
    detector.process(channels, 1);
    return detector.gainDb();
}

void processDetectorTone(NDspAtoms::CDynamicDetector<double>& detector, const sDetectorTone& tone,
                         double& phase) {
    for (std::uint32_t sample = 0; sample < tone.mSampleCount; ++sample) {
        const std::array input{tone.mAmplitude * std::sin(phase)};
        phase += 2.0 * std::numbers::pi * tone.mFrequencyHz / tone.mSampleRateHz;
        processSample(detector, input);
    }
}
} // namespace

TEST(DynamicEq, NarrowBandDetectorRejectsTonesOutsideItsBand) {
    constexpr double RATE_HZ = 48000.0;
    constexpr double CENTRE_HZ = 1000.0;
    constexpr double HIGH_Q = 30.0;
    constexpr double OFF_BAND_HZ = 4000.0;
    constexpr double AMPLITUDE = 0.5;
    constexpr int SAMPLES = 24000;
    const auto measure = [&](double frequency) {
        NDspAtoms::CDynamicDetector<double> detector;
        detector.prepare(RATE_HZ);
        NDspAtoms::sDynamicEqSettings<double> settings;
        settings.mEnabled = true;
        detector.setSettings(settings, CENTRE_HZ, HIGH_Q);
        for (int index = 0; index < SAMPLES; ++index) {
            const std::array input{AMPLITUDE *
                                   std::sin(2.0 * std::numbers::pi * frequency * index / RATE_HZ)};
            processSample(detector, input);
        }
        return detector.envelopeDb();
    };
    const auto centreLevel = measure(CENTRE_HZ);
    constexpr double MIN_REJECTION_DB = 35.0;
    EXPECT_NEAR(centreLevel, 20.0 * std::log10(AMPLITUDE), 0.5);
    EXPECT_LT(measure(OFF_BAND_HZ), centreLevel - MIN_REJECTION_DB);
}

// NOLINTNEXTLINE(readability-function-cognitive-complexity) - Assert macros add hidden branches.
TEST(DynamicEq, PositiveRangeBoostsAboveTheThreshold) {
    constexpr double THRESHOLD_DB = -24.0;
    constexpr double RANGE_DB = 6.0;
    constexpr double HARD_KNEE_DB = 0.0;
    const auto gain = [](double level, double rangeDb) {
        return NDspAtoms::calculateDynamicGainDb(level, THRESHOLD_DB, rangeDb, HARD_KNEE_DB);
    };
    EXPECT_DOUBLE_EQ(gain(-48.0, RANGE_DB), 0.0);
    EXPECT_DOUBLE_EQ(gain(-21.0, RANGE_DB), 3.0);
    EXPECT_DOUBLE_EQ(gain(-12.0, RANGE_DB), RANGE_DB);
    EXPECT_DOUBLE_EQ(gain(-21.0, -RANGE_DB), -3.0);
}

TEST(DynamicEq, SignedRangeAndSoftKneeRespondToTheSelectedLevel) {
    constexpr double SAMPLE_RATE_HZ = 48000.0;
    constexpr std::uint32_t SAMPLE_COUNT = 12000;
    constexpr double TEST_FREQUENCY_HZ = 1000.0;
    NDspAtoms::CDynamicDetector<double> detector;
    detector.prepare(SAMPLE_RATE_HZ);
    NDspAtoms::sDynamicEqSettings<double> settings;
    settings.mEnabled = true;
    settings.mDetectorMode = NDspAtoms::eDetectorMode::FREE;
    settings.mRangeDb = -6.0;
    settings.mThresholdDb = -24.0;
    settings.mKneeDb = 0.0;
    detector.setSettings(settings, TEST_FREQUENCY_HZ, 1.0);
    auto gainDb = 0.0;
    for (std::uint32_t sample = 0; sample < SAMPLE_COUNT; ++sample) {
        const auto phase = 2.0 * std::numbers::pi * TEST_FREQUENCY_HZ * sample / SAMPLE_RATE_HZ;
        const std::array<double, 1> input{0.5 * std::sin(phase)};
        gainDb = processSample(detector, input);
    }
    EXPECT_NEAR(gainDb, -6.0, 0.1);

    detector.clear();
    settings.mRangeDb = 6.0;
    settings.mThresholdDb = -20.0;
    settings.mKneeDb = 6.0;
    detector.setSettings(settings, TEST_FREQUENCY_HZ, 1.0);
    for (std::uint32_t sample = 0; sample < SAMPLE_COUNT; ++sample) {
        const auto phase = 2.0 * std::numbers::pi * TEST_FREQUENCY_HZ * sample / SAMPLE_RATE_HZ;
        const std::array<double, 1> input{0.1 * std::sin(phase)};
        gainDb = processSample(detector, input);
    }
    EXPECT_GT(gainDb, 0.0);
    EXPECT_LT(gainDb, 6.0);
}

TEST(DynamicEq, DetectorReadsTheSinePeakLevel) {
    constexpr double SAMPLE_RATE_HZ = 48000.0;
    constexpr double TEST_FREQUENCY_HZ = 1000.0;
    constexpr double AMPLITUDE = 0.1;
    constexpr double PEAK_DB = -20.0;
    constexpr double LEVEL_TOLERANCE_DB = 0.5;
    constexpr double GAIN_TOLERANCE_DB = 0.2;
    constexpr double THRESHOLD_DB = -22.0;
    constexpr std::uint32_t SAMPLE_COUNT = 48000;
    NDspAtoms::CDynamicDetector<double> detector;
    detector.prepare(SAMPLE_RATE_HZ);
    NDspAtoms::sDynamicEqSettings<double> settings;
    settings.mEnabled = true;
    settings.mRangeDb = -6.0;
    settings.mThresholdDb = THRESHOLD_DB;
    settings.mKneeDb = 0.0;
    detector.setSettings(settings, TEST_FREQUENCY_HZ, 1.0);
    auto phase = 0.0;
    processDetectorTone(detector, {SAMPLE_RATE_HZ, TEST_FREQUENCY_HZ, AMPLITUDE, SAMPLE_COUNT},
                        phase);
    EXPECT_NEAR(detector.envelopeDb(), PEAK_DB, LEVEL_TOLERANCE_DB);
    EXPECT_NEAR(detector.gainDb(), THRESHOLD_DB - PEAK_DB, GAIN_TOLERANCE_DB);
}

// NOLINTNEXTLINE(readability-function-cognitive-complexity) - Assert macros add hidden branches.
TEST(DynamicEq, ReleaseTimeDoesNotDependOnTheLevelAboveTheThreshold) {
    constexpr double SAMPLE_RATE_HZ = 48000.0;
    constexpr double TEST_FREQUENCY_HZ = 1000.0;
    constexpr double RANGE_DB = -12.0;
    constexpr double RELEASE_MS = 250.0;
    constexpr std::uint32_t LOUD_SAMPLES = 24000;
    constexpr std::uint32_t RELEASE_SAMPLES = 12000;
    constexpr double RELEASED_GAIN_DB = RANGE_DB / std::numbers::e;
    constexpr double TOLERANCE_DB = 1.0;
    for (const auto thresholdDb : {-60.0, -30.0}) {
        NDspAtoms::CDynamicDetector<double> detector;
        detector.prepare(SAMPLE_RATE_HZ);
        NDspAtoms::sDynamicEqSettings<double> settings;
        settings.mEnabled = true;
        settings.mRangeDb = RANGE_DB;
        settings.mThresholdDb = thresholdDb;
        settings.mKneeDb = 0.0;
        settings.mReleaseMs = RELEASE_MS;
        detector.setSettings(settings, TEST_FREQUENCY_HZ, 1.0);
        auto phase = 0.0;
        processDetectorTone(detector, {SAMPLE_RATE_HZ, TEST_FREQUENCY_HZ, 1.0, LOUD_SAMPLES},
                            phase);
        EXPECT_NEAR(detector.gainDb(), RANGE_DB, TOLERANCE_DB);
        processDetectorTone(detector, {SAMPLE_RATE_HZ, TEST_FREQUENCY_HZ, 0.0, RELEASE_SAMPLES},
                            phase);
        EXPECT_NEAR(detector.gainDb(), RELEASED_GAIN_DB, TOLERANCE_DB) << thresholdDb;
    }
}

// NOLINTNEXTLINE(readability-function-cognitive-complexity) - Assert macros add hidden branches.
TEST(DynamicEq, TrackedThresholdHoldsBelowTheRecentPeakAndFadesSlowly) {
    constexpr double SAMPLE_RATE_HZ = 48000.0;
    constexpr double TEST_FREQUENCY_HZ = 1000.0;
    constexpr double RANGE_DB = -12.0;
    constexpr double LOUD_AMPLITUDE = 0.5;
    constexpr double QUIET_AMPLITUDE = 0.05;
    constexpr double TOLERANCE_DB = 0.5;
    constexpr double MIN_RECOVERED_CUT_DB = 6.0;
    constexpr std::uint32_t SHORT_SAMPLES = 96000;
    constexpr std::uint32_t LONG_SAMPLES = 480000;
    NDspAtoms::CDynamicDetector<double> detector;
    detector.prepare(SAMPLE_RATE_HZ);
    NDspAtoms::sDynamicEqSettings<double> settings;
    settings.mEnabled = true;
    settings.mThresholdTracking = true;
    settings.mRangeDb = RANGE_DB;
    settings.mThresholdDb = RANGE_DB;
    settings.mKneeDb = 0.0;
    detector.setSettings(settings, TEST_FREQUENCY_HZ, 1.0);
    auto phase = 0.0;
    const auto gainAfter = [&](double amplitude, std::uint32_t samples) {
        processDetectorTone(detector, {SAMPLE_RATE_HZ, TEST_FREQUENCY_HZ, amplitude, samples},
                            phase);
        return detector.gainDb();
    };
    EXPECT_NEAR(gainAfter(LOUD_AMPLITUDE, SHORT_SAMPLES), RANGE_DB, TOLERANCE_DB);
    EXPECT_NEAR(gainAfter(LOUD_AMPLITUDE, LONG_SAMPLES), RANGE_DB, TOLERANCE_DB);
    const auto quietGainDb = gainAfter(QUIET_AMPLITUDE, SHORT_SAMPLES);
    EXPECT_NEAR(quietGainDb, 0.0, TOLERANCE_DB);
    EXPECT_LT(gainAfter(QUIET_AMPLITUDE, LONG_SAMPLES), quietGainDb - MIN_RECOVERED_CUT_DB);
}

TEST(DynamicEq, AttackAndReleaseTimesControlTheEnvelope) {
    constexpr double SAMPLE_RATE_HZ = 48000.0;
    constexpr double TEST_FREQUENCY_HZ = 1000.0;
    constexpr std::uint32_t ATTACK_SAMPLES = 96;
    constexpr std::uint32_t STEADY_SAMPLES = 24000;
    constexpr std::uint32_t RELEASE_SAMPLES = 2400;
    const auto createDetector = [&](double attackMs, double releaseMs) {
        NDspAtoms::CDynamicDetector<double> detector;
        detector.prepare(SAMPLE_RATE_HZ);
        NDspAtoms::sDynamicEqSettings<double> settings;
        settings.mEnabled = true;
        settings.mDetectorMode = NDspAtoms::eDetectorMode::FREE;
        settings.mRangeDb = -12.0;
        settings.mThresholdDb = -30.0;
        settings.mKneeDb = 0.0;
        settings.mAttackMs = attackMs;
        settings.mReleaseMs = releaseMs;
        detector.setSettings(settings, TEST_FREQUENCY_HZ, 1.0);
        return detector;
    };
    const auto processTone = [&](double attackMs, double releaseMs, std::uint32_t samples,
                                 double amplitude) {
        auto detector = createDetector(attackMs, releaseMs);
        auto gainDb = 0.0;
        for (std::uint32_t sample = 0; sample < samples; ++sample) {
            const auto phase = 2.0 * std::numbers::pi * TEST_FREQUENCY_HZ * sample / SAMPLE_RATE_HZ;
            const std::array<double, 1> input{amplitude * std::sin(phase)};
            gainDb = processSample(detector, input);
        }
        return gainDb;
    };
    const auto fastAttack = processTone(1.0, 100.0, ATTACK_SAMPLES, 0.5);
    const auto slowAttack = processTone(100.0, 100.0, ATTACK_SAMPLES, 0.5);
    EXPECT_LT(fastAttack, slowAttack);

    const auto releaseAfterTone = [&](double releaseMs) {
        auto detector = createDetector(1.0, releaseMs);
        auto gainDb = 0.0;
        for (std::uint32_t sample = 0; sample < STEADY_SAMPLES; ++sample) {
            const auto phase = 2.0 * std::numbers::pi * TEST_FREQUENCY_HZ * sample / SAMPLE_RATE_HZ;
            const std::array<double, 1> input{0.5 * std::sin(phase)};
            gainDb = processSample(detector, input);
        }
        for (std::uint32_t sample = 0; sample < RELEASE_SAMPLES; ++sample) {
            const std::array<double, 1> input{0.0};
            gainDb = processSample(detector, input);
        }
        return gainDb;
    };
    const auto fastRelease = releaseAfterTone(5.0);
    const auto slowRelease = releaseAfterTone(500.0);
    EXPECT_GT(fastRelease, slowRelease);
}
