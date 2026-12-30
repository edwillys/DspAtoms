#include "DspAtoms/AtomCharacter.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstddef>
#include <cstdint>
#include <gtest/gtest.h>
#include <numbers>
#include <numeric>
#include <ranges>
#include <span>
#include <vector>

namespace {
constexpr double RATE_HZ = 48000.0, LOW_HZ = 100.0, REFERENCE_HZ = 1000.0;
// One second: every test frequency completes whole periods.
constexpr std::uint32_t ANALYSIS_SAMPLES = 48000;
constexpr std::size_t HARMONIC_COUNT = 4;
// A limiter with odd harmonics, and a square curve with a second harmonic.
constexpr NDspAtoms::sCharacterCurves CURVES{
    .mSubtle = {.mPositive = {.mStart = 1.1, .mRange = 1.2, .mTanhShare = 0.5},
                .mNegative = {.mStart = 1.4, .mRange = 0.9, .mTanhShare = 1.0},
                .mSquare = 0.0,
                .mGain = 1.0,
                .mBassBoost = 1.6,
                .mBassCornerHz = 180.0,
                .mOffsetBlockerHz = 1.0,
                .mBlocksCleanSignal = false},
    .mWarm = {.mPositive = {.mStart = 5.6, .mRange = 0.1, .mTanhShare = 0.0},
              .mNegative = {.mStart = 1.8, .mRange = 1.7, .mTanhShare = 0.0},
              .mSquare = -0.075,
              .mGain = 1.07,
              .mBassBoost = 2.0,
              .mBassCornerHz = 180.0,
              .mOffsetBlockerHz = 5.0,
              .mBlocksCleanSignal = true}};

std::vector<double> renderTone(NDspAtoms::eCharacterMode mode, double frequencyHz, double level,
                               NDspAtoms::eCharacterOversampling oversampling) {
    std::vector<double> samples(std::size_t{2} * ANALYSIS_SAMPLES);
    for (std::size_t index = 0; index < samples.size(); ++index)
        samples[index] = level * std::sin(2.0 * std::numbers::pi * frequencyHz *
                                          static_cast<double>(index) / RATE_HZ);
    const std::array channels{samples.data()};
    NDspAtoms::CAtomCharacter<double> atom{CURVES};
    atom.setSettings({mode, 0.0, 1.0, oversampling, true});
    atom.prepare(RATE_HZ);
    atom.process(channels, static_cast<std::uint32_t>(samples.size()));
    return samples;
}

/** Levels of the tone and its harmonics relative to the input, in dB. */
std::array<double, HARMONIC_COUNT> harmonicsDb(
    NDspAtoms::eCharacterMode mode, double frequencyHz, double level,
    NDspAtoms::eCharacterOversampling oversampling = NDspAtoms::eCharacterOversampling::X1) {
    const auto samples = renderTone(mode, frequencyHz, level, oversampling);
    const auto settled = std::span{samples}.last(ANALYSIS_SAMPLES);
    std::array<double, HARMONIC_COUNT> result{};
    for (std::size_t harmonic = 0; harmonic < HARMONIC_COUNT; ++harmonic) {
        std::complex<double> sum{};
        const auto step =
            -2.0 * std::numbers::pi * frequencyHz * static_cast<double>(harmonic + 1) / RATE_HZ;
        for (std::size_t index = 0; index < settled.size(); ++index)
            sum += settled[index] * std::polar(1.0, step * static_cast<double>(index));
        constexpr double FLOOR = 1e-12, DB_PER_DECADE = 20.0;
        result[harmonic] =
            DB_PER_DECADE * std::log10(std::abs(sum) * 2.0 / ANALYSIS_SAMPLES / level + FLOOR);
    }
    return result;
}
} // namespace

TEST(AtomCharacter, ModeChangesAndRetargetsDoNotStepTheOutput) {
    using NDspAtoms::eCharacterMode;
    constexpr double SAMPLE_RATE_HZ = 48000.0;
    constexpr double INPUT = 0.5;
    constexpr double DRIVE_DB = 18.0;
    constexpr double MAX_STEP = 0.002;
    constexpr int SETTLE_SAMPLES = 2400;
    constexpr int PARTIAL_FADE_SAMPLES = 120;
    NDspAtoms::CAtomCharacter<double> atom{CURVES};
    atom.prepare(SAMPLE_RATE_HZ);
    double sample{};
    const std::array channels{&sample};
    const auto run = [&](eCharacterMode mode, int samples, double previous) {
        atom.setSettings({mode, DRIVE_DB, 1.0, NDspAtoms::eCharacterOversampling::X1, false});
        for (int index = 0; index < samples; ++index) {
            sample = INPUT;
            atom.process(channels, 1);
            EXPECT_NEAR(sample, previous, MAX_STEP);
            previous = sample;
        }
        return previous;
    };
    auto previous = run(eCharacterMode::SUBTLE, SETTLE_SAMPLES, INPUT);
    previous = run(eCharacterMode::WARM, SETTLE_SAMPLES, previous);
    previous = run(eCharacterMode::CLEAN, PARTIAL_FADE_SAMPLES, previous);
    previous = run(eCharacterMode::SUBTLE, PARTIAL_FADE_SAMPLES, previous);
    EXPECT_DOUBLE_EQ(run(eCharacterMode::CLEAN, SETTLE_SAMPLES, previous), INPUT);
}

TEST(AtomCharacter, CleanModeIsAnExactBypass) {
    constexpr std::uint32_t SAMPLE_COUNT = 8;
    std::array<double, SAMPLE_COUNT> samples{0.1, -0.3, 0.8, -1.0, 0.0, 0.2, -0.7, 0.4};
    const auto original = samples;
    const std::array channels{samples.data()};
    NDspAtoms::CAtomCharacter<double> atom{CURVES};
    atom.prepare(48000.0);
    atom.setSettings(
        {NDspAtoms::eCharacterMode::CLEAN, 18.0, 1.0, NDspAtoms::eCharacterOversampling::X1, true});
    atom.process(channels, SAMPLE_COUNT);
    EXPECT_EQ(samples, original);
}

TEST(AtomCharacter, OversamplingLatencyIsReportedAndCleanSignalStaysFlat) {
    constexpr std::uint32_t SAMPLE_COUNT = 32;
    constexpr std::uint32_t EXPECTED_LATENCY = 16;
    std::array<double, SAMPLE_COUNT> samples{};
    samples[0] = 1.0;
    const std::array channels{samples.data()};
    NDspAtoms::CAtomCharacter<double> atom{CURVES};
    atom.prepare(48000.0);
    atom.setSettings(
        {NDspAtoms::eCharacterMode::CLEAN, 0.0, 1.0, NDspAtoms::eCharacterOversampling::X2, true});
    atom.process(channels, SAMPLE_COUNT);

    ASSERT_EQ(atom.latencySamples(), EXPECTED_LATENCY);
    EXPECT_DOUBLE_EQ(samples[EXPECTED_LATENCY], 1.0);
    for (std::size_t sample = 0; sample < samples.size(); ++sample)
        if (sample != EXPECTED_LATENCY)
            EXPECT_DOUBLE_EQ(samples[sample], 0.0);
}

TEST(AtomCharacter, HalfBandRoundTripRetainsTrebleAtFortyEightKilohertz) {
    constexpr double RATE_HZ = 48000.0;
    constexpr double TONE_HZ = 20000.0;
    constexpr int SAMPLE_COUNT = 4800;
    constexpr int WARMUP_SAMPLES = 480;
    constexpr double MIN_GAIN = 0.98;
    constexpr double MAX_GAIN = 1.02;
    NDspAtoms::CHalfBandOversampler<double> oversampler;
    double outputPower{};
    double inputPower{};
    for (int index = 0; index < SAMPLE_COUNT; ++index) {
        const auto input = std::sin(2.0 * std::numbers::pi * TONE_HZ * index / RATE_HZ);
        std::array<double, 2> highRate;
        double output{};
        oversampler.upsample2x({&input, 1}, highRate);
        oversampler.downsample2x(highRate, {&output, 1});
        if (index < WARMUP_SAMPLES)
            continue;
        inputPower += input * input;
        outputPower += output * output;
    }
    const auto gain = std::sqrt(outputPower / inputPower);
    EXPECT_GT(gain, MIN_GAIN);
    EXPECT_LT(gain, MAX_GAIN);
}

TEST(AtomCharacter, NonlinearModesRemainFiniteAndAttenuateDrivenTones) {
    constexpr double SAMPLE_RATE_HZ = 48000.0;
    constexpr std::uint32_t SAMPLE_COUNT = 2048;
    constexpr double INPUT_LEVEL = 0.8;
    for (const auto mode : {NDspAtoms::eCharacterMode::SUBTLE, NDspAtoms::eCharacterMode::WARM}) {
        std::array<double, SAMPLE_COUNT> samples;
        for (std::uint32_t index = 0; index < SAMPLE_COUNT; ++index)
            samples[index] = INPUT_LEVEL * std::sin(2.0 * std::numbers::pi * REFERENCE_HZ * index /
                                                    SAMPLE_RATE_HZ);
        const std::array channels{samples.data()};
        NDspAtoms::CAtomCharacter<double> atom{CURVES};
        atom.prepare(SAMPLE_RATE_HZ);
        atom.setSettings({mode, 18.0, 1.0});
        atom.process(channels, SAMPLE_COUNT);
        EXPECT_TRUE(std::all_of(samples.begin(), samples.end(),
                                [](double sample) { return std::isfinite(sample); }));
        const auto power = std::inner_product(samples.begin(), samples.end(), samples.begin(), 0.0);
        EXPECT_LT(power / SAMPLE_COUNT, INPUT_LEVEL * INPUT_LEVEL / 2.0);
    }
}

TEST(AtomCharacter, OversamplingReducesThirdHarmonicAliasing) {
    constexpr double SAMPLE_RATE_HZ = 48000.0;
    constexpr double TONE_FREQUENCY_HZ = 10000.0;
    constexpr double ALIAS_FREQUENCY_HZ = 18000.0;
    constexpr std::uint32_t SAMPLE_COUNT = 24000;
    constexpr std::uint32_t MEASURE_SAMPLES = 4800;
    const auto measureAlias = [=](NDspAtoms::eCharacterOversampling oversampling) {
        std::array<double, SAMPLE_COUNT> samples{};
        for (std::uint32_t sample = 0; sample < SAMPLE_COUNT; ++sample)
            samples[sample] = 0.6 * std::sin(2.0 * std::numbers::pi * TONE_FREQUENCY_HZ * sample /
                                             SAMPLE_RATE_HZ);
        const std::array channels{samples.data()};
        NDspAtoms::CAtomCharacter<double> atom{CURVES};
        atom.prepare(SAMPLE_RATE_HZ);
        atom.setSettings({NDspAtoms::eCharacterMode::SUBTLE, 24.0, 1.0, oversampling, true});
        atom.process(channels, SAMPLE_COUNT);
        double inPhase{};
        double quadrature{};
        for (std::uint32_t sample = SAMPLE_COUNT - MEASURE_SAMPLES; sample < SAMPLE_COUNT;
             ++sample) {
            const auto phase =
                2.0 * std::numbers::pi * ALIAS_FREQUENCY_HZ * sample / SAMPLE_RATE_HZ;
            inPhase += samples[sample] * std::sin(phase);
            quadrature += samples[sample] * std::cos(phase);
        }
        return std::hypot(inPhase, quadrature) * 2.0 / MEASURE_SAMPLES;
    };

    const auto directAlias = measureAlias(NDspAtoms::eCharacterOversampling::X1);
    const auto oversampledAlias = measureAlias(NDspAtoms::eCharacterOversampling::X2);
    EXPECT_LT(oversampledAlias, directAlias * 0.4);
}

TEST(AtomCharacter, QuietSignalsKeepTheirTrebleAtEveryOversamplingRate) {
    constexpr double TREBLE_HZ = 15000.0, QUIET_LEVEL = 0.001, TOLERANCE_DB = 0.05;
    for (const auto oversampling :
         {NDspAtoms::eCharacterOversampling::X1, NDspAtoms::eCharacterOversampling::X2}) {
        for (const auto mode :
             {NDspAtoms::eCharacterMode::SUBTLE, NDspAtoms::eCharacterMode::WARM}) {
            const auto level = [&](double frequencyHz) {
                return harmonicsDb(mode, frequencyHz, QUIET_LEVEL, oversampling)[0];
            };
            EXPECT_NEAR(level(TREBLE_HZ), level(REFERENCE_HZ), TOLERANCE_DB);
        }
    }
}

TEST(AtomCharacter, SubtleIsTransparentUntilThePeaksGetHigh) {
    constexpr double SILENT_DB = -110.0;
    for (const auto frequencyHz : {LOW_HZ, REFERENCE_HZ})
        for (const auto level :
             harmonicsDb(NDspAtoms::eCharacterMode::SUBTLE, frequencyHz, 0.5) | std::views::drop(1))
            EXPECT_LT(level, SILENT_DB);
    const auto low = harmonicsDb(NDspAtoms::eCharacterMode::SUBTLE, LOW_HZ, 2.0);
    const auto high = harmonicsDb(NDspAtoms::eCharacterMode::SUBTLE, REFERENCE_HZ, 2.0);
    EXPECT_LT(low[0], high[0]) << "bass saturates first";
    EXPECT_GT(low[2], low[1]) << "mostly third harmonic";
}

TEST(AtomCharacter, WarmAddsASecondHarmonicThatIsStrongerInTheBass) {
    constexpr double SILENT_DB = -110.0, LEVEL_STEP_DB = 6.0, TOLERANCE_DB = 0.3;
    constexpr double MIN_BASS_LIFT_DB = 4.0;
    const auto low = harmonicsDb(NDspAtoms::eCharacterMode::WARM, LOW_HZ, 0.25);
    const auto louder = harmonicsDb(NDspAtoms::eCharacterMode::WARM, LOW_HZ, 0.5);
    const auto high = harmonicsDb(NDspAtoms::eCharacterMode::WARM, REFERENCE_HZ, 0.25);
    EXPECT_NEAR(louder[1] - low[1], LEVEL_STEP_DB, TOLERANCE_DB);
    EXPECT_GT(low[1] - high[1], MIN_BASS_LIFT_DB);
    EXPECT_LT(low[2], SILENT_DB);
    EXPECT_LT(high[2], SILENT_DB);
}

TEST(AtomCharacter, AddedHarmonicsCarryNoOffset) {
    constexpr double MAX_OFFSET = 0.001;
    for (const auto mode : {NDspAtoms::eCharacterMode::SUBTLE, NDspAtoms::eCharacterMode::WARM}) {
        const auto samples = renderTone(mode, LOW_HZ, 2.0, NDspAtoms::eCharacterOversampling::X1);
        const auto settled = std::span{samples}.last(ANALYSIS_SAMPLES);
        EXPECT_NEAR(std::accumulate(settled.begin(), settled.end(), 0.0) / ANALYSIS_SAMPLES, 0.0,
                    MAX_OFFSET);
    }
}

TEST(AtomCharacter, WarmRoundsOffPositivePeaksMoreThanNegativeOnes) {
    constexpr double MIN_DIFFERENCE = 0.05;
    const auto samples = renderTone(NDspAtoms::eCharacterMode::WARM, REFERENCE_HZ, 1.0,
                                    NDspAtoms::eCharacterOversampling::X1);
    const auto [lowest, highest] = std::ranges::minmax(std::span{samples}.last(ANALYSIS_SAMPLES));
    EXPECT_GT(-lowest - highest, MIN_DIFFERENCE);
}
