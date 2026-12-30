#include "DspAtoms/SpectralDynamics.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstdint>
#include <gtest/gtest.h>
#include <vector>

namespace {
constexpr std::uint32_t BAND_COUNT = 2;
constexpr double SAMPLE_RATE_HZ = 48000.0;
constexpr std::uint32_t FFT_SIZE = 4096;
constexpr std::uint32_t HOP_SIZE = 512;
constexpr std::uint32_t WINDOW_SAMPLES = 2560;
constexpr std::size_t BIN_COUNT = FFT_SIZE / 2 + 1;
constexpr double BIN_HZ = SAMPLE_RATE_HZ / FFT_SIZE;
constexpr std::size_t CENTRE_BIN = 96;
constexpr double RANGE_DB = -12.0;
constexpr int SETTLING_FRAMES = 100;

constexpr double THRESHOLD_DB = -40.0;
constexpr double AMPLITUDE_DB_SCALE = 20.0;

NDspAtoms::sSpectralEqSettings<double> bandAtCentreBin() {
    auto settings = NDspAtoms::sSpectralEqSettings<double>{};
    settings.mEnabled = true;
    settings.mTiltEnabled = false;
    settings.mFrequencyHz = BIN_HZ * CENTRE_BIN;
    settings.mQuality = 1.0;
    settings.mRangeDb = RANGE_DB;
    settings.mThresholdDb = THRESHOLD_DB;
    settings.mAttackMs = 0.1;
    settings.mReleaseMs = 5.0;
    settings.mKneeDb = 0.0;
    return settings;
}

double binAmplitude(double levelDb) {
    constexpr double DECIBEL_BASE = 10.0;
    return std::pow(DECIBEL_BASE, levelDb / AMPLITUDE_DB_SCALE) * WINDOW_SAMPLES / 2.0;
}

/** Settled gain in decibels for a spectrum with one tone. */
std::vector<double> toneGainsDb(const NDspAtoms::sSpectralEqSettings<double>& settings,
                                std::size_t toneBin, double levelDb) {
    std::vector<std::complex<double>> spectrum(BIN_COUNT);
    std::vector<double> gains(BIN_COUNT);
    spectrum[toneBin] = binAmplitude(levelDb);
    NDspAtoms::CSpectralDynamics<double> dynamics(BAND_COUNT);
    dynamics.prepare(SAMPLE_RATE_HZ, FFT_SIZE, HOP_SIZE, WINDOW_SAMPLES);
    dynamics.setBand(0, settings);
    const std::array heard{NDspAtoms::sDetectorSpectrum<double>{spectrum, {}, {}}};
    const std::array<NDspAtoms::CSpectralDynamics<double>::tInput, BAND_COUNT> inputs{heard};
    for (int frame = 0; frame < SETTLING_FRAMES; ++frame)
        dynamics.process(inputs);
    dynamics.writeGains(std::array{0u}, gains);
    for (auto& gain : gains)
        gain = AMPLITUDE_DB_SCALE * std::log10(gain);
    return gains;
}
} // namespace

// NOLINTNEXTLINE(readability-function-cognitive-complexity) - Assert macros add hidden branches.
TEST(SpectralDynamics, DensityNarrowsTheAreaAroundATriggeringTone) {
    constexpr double TONE_LEVEL_DB = -10.0;
    constexpr double TOUCHED_DB = -1.0;
    constexpr double MIN_AREA_RATIO = 1.5;
    auto settings = bandAtCentreBin();
    const auto touchedBins = [&](double density) {
        settings.mDensity = density;
        const auto gains = toneGainsDb(settings, CENTRE_BIN, TONE_LEVEL_DB);
        EXPECT_NEAR(gains[CENTRE_BIN], RANGE_DB, 0.1);
        return static_cast<std::size_t>(
            std::ranges::count_if(gains, [](double gain) { return gain < TOUCHED_DB; }));
    };
    const auto wide = touchedBins(0.0);
    const auto medium = touchedBins(0.5);
    const auto narrow = touchedBins(1.0);
    EXPECT_GT(wide, medium);
    EXPECT_GT(medium, narrow);
    EXPECT_GE(static_cast<double>(wide), MIN_AREA_RATIO * static_cast<double>(narrow));
}

TEST(SpectralDynamics, GainFollowsTheBandShapeAwayFromItsCentre) {
    constexpr double TONE_LEVEL_DB = 0.0;
    constexpr double MIN_OFF_CENTRE_CUT_DB = -9.0;
    constexpr double MAX_OFF_CENTRE_CUT_DB = -5.0;
    constexpr std::size_t HALF_OCTAVE_BIN = 136;
    const auto gains = toneGainsDb(bandAtCentreBin(), HALF_OCTAVE_BIN, TONE_LEVEL_DB);
    EXPECT_GT(gains[HALF_OCTAVE_BIN], MIN_OFF_CENTRE_CUT_DB);
    EXPECT_LT(gains[HALF_OCTAVE_BIN], MAX_OFF_CENTRE_CUT_DB);
}

// NOLINTNEXTLINE(readability-function-cognitive-complexity) - Assert macros add hidden branches.
TEST(SpectralDynamics, TiltFavoursHighFrequenciesAroundTheBandCentre) {
    constexpr double TONE_LEVEL_DB = -35.0;
    constexpr double TILT_DB_PER_OCTAVE = 3.0;
    constexpr double TOLERANCE_DB = 0.2;
    constexpr double WIDE_QUALITY = 0.1;
    constexpr std::size_t OCTAVE_BELOW = CENTRE_BIN / 2;
    constexpr std::size_t OCTAVE_ABOVE = CENTRE_BIN * 2;
    auto settings = bandAtCentreBin();
    settings.mQuality = WIDE_QUALITY;
    const auto tiltEffectDb = [&](std::size_t bin) {
        settings.mTiltEnabled = false;
        const auto flat = toneGainsDb(settings, bin, TONE_LEVEL_DB)[bin];
        settings.mTiltEnabled = true;
        return toneGainsDb(settings, bin, TONE_LEVEL_DB)[bin] - flat;
    };
    EXPECT_NEAR(tiltEffectDb(CENTRE_BIN), 0.0, TOLERANCE_DB);
    EXPECT_NEAR(tiltEffectDb(OCTAVE_BELOW), TILT_DB_PER_OCTAVE, TOLERANCE_DB);
    EXPECT_NEAR(tiltEffectDb(OCTAVE_ABOVE), -TILT_DB_PER_OCTAVE, TOLERANCE_DB);
}
