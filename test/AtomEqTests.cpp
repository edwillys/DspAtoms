#include "DspAtoms/filter/AtomEq.h"

#include <array>
#include <cmath>
#include <cstdint>
#include <gtest/gtest.h>
#include <numbers>
#include <span>
#include <stdexcept>

namespace {
constexpr double SAMPLE_RATE_HZ = 48000;
constexpr double TOLERANCE = 1.0e-10;
using tAtom = NDspAtoms::CAtomEq<double>;
using tBand = NDspAtoms::sBandSettings<double>;

void expectSamplesNear(std::array<std::span<const double>, 2> samples) {
    for (std::size_t sample = 0; sample < samples[0].size(); ++sample)
        EXPECT_NEAR(samples[0][sample], samples[1][sample], TOLERANCE);
}

TEST(AtomEq, LastBandProcessesAtEachCapacity) {
    constexpr std::array<std::uint32_t, 6> CAPACITIES{1, 24, 32, 33, 64, 65};
    constexpr std::uint32_t SAMPLE_COUNT = 1024;
    constexpr double TONE_HZ = 1200;
    constexpr double GAIN_DB = 9;
    constexpr double RIGHT_CHANNEL_SCALE = 0.5;
    for (const auto capacity : CAPACITIES) {
        SCOPED_TRACE(capacity);
        tAtom atom(capacity), reference(1);
        const tBand band{TONE_HZ, GAIN_DB, 1, true, false, NDspAtoms::eBandShape::BELL};
        atom.setBand(capacity - 1, band);
        reference.setBand(0, band);
        std::array<double, SAMPLE_COUNT> left{}, right{};
        for (std::uint32_t sample = 0; sample < SAMPLE_COUNT; ++sample) {
            left[sample] = std::sin(2 * std::numbers::pi * TONE_HZ * sample / SAMPLE_RATE_HZ);
            right[sample] = left[sample] * RIGHT_CHANNEL_SCALE;
        }
        auto expectedLeft = left;
        auto expectedRight = right;
        const std::array channels{left.data(), right.data()};
        const std::array expectedChannels{expectedLeft.data(), expectedRight.data()};
        atom.process(channels, SAMPLE_COUNT);
        reference.process(expectedChannels, SAMPLE_COUNT);
        EXPECT_NEAR(atom.getMagnitude(TONE_HZ), reference.getMagnitude(TONE_HZ), TOLERANCE);
        expectSamplesNear({left, expectedLeft});
        expectSamplesNear({right, expectedRight});
    }
}

TEST(AtomEq, MidSideBandsAcrossWordBoundaryMatchSequentialAtoms) {
    constexpr std::uint32_t SAMPLE_COUNT = 256;
    constexpr std::uint32_t MID_SLOT = 31;
    constexpr std::uint32_t SIDE_SLOT = 32;
    constexpr std::uint32_t CAPACITY = SIDE_SLOT + 1;
    constexpr double FREQUENCY_HZ = 1000;
    constexpr double GAIN_DB = 6;
    tAtom atom(CAPACITY), mid(1), side(1);
    tBand band{FREQUENCY_HZ, GAIN_DB, 1, true, false, NDspAtoms::eBandShape::BELL};
    band.mPlacement = NDspAtoms::eBandPlacement::MID;
    atom.setBand(MID_SLOT, band);
    mid.setBand(0, band);
    band.mPlacement = NDspAtoms::eBandPlacement::SIDE;
    atom.setBand(SIDE_SLOT, band);
    side.setBand(0, band);
    std::array<double, SAMPLE_COUNT> left{}, right{};
    left[0] = 1;
    auto expectedLeft = left;
    auto expectedRight = right;
    const std::array channels{left.data(), right.data()};
    const std::array expectedChannels{expectedLeft.data(), expectedRight.data()};
    atom.process(channels, SAMPLE_COUNT);
    mid.process(expectedChannels, SAMPLE_COUNT);
    side.process(expectedChannels, SAMPLE_COUNT);
    expectSamplesNear({left, expectedLeft});
    expectSamplesNear({right, expectedRight});
}

TEST(AtomEq, LeftRightBandsRunBeforeMidSideBandsInEverySlotOrder) {
    using NDspAtoms::eBandPlacement;
    constexpr std::uint32_t SAMPLE_COUNT = 256;
    constexpr std::uint32_t BAND_COUNT = 3;
    constexpr double FREQUENCY_HZ = 1000;
    constexpr double GAIN_DB = 6;
    constexpr std::array GROUPED{eBandPlacement::LEFT, eBandPlacement::RIGHT, eBandPlacement::SIDE};
    constexpr std::array SPLIT{eBandPlacement::LEFT, eBandPlacement::SIDE, eBandPlacement::RIGHT};
    const auto respond = [](const std::array<eBandPlacement, BAND_COUNT>& placements) {
        tAtom atom(BAND_COUNT);
        tBand band{FREQUENCY_HZ, GAIN_DB, 1, true, false, NDspAtoms::eBandShape::BELL};
        for (std::uint32_t slot = 0; slot < BAND_COUNT; ++slot) {
            band.mPlacement = placements[slot];
            atom.setBand(slot, band);
        }
        std::array<std::array<double, SAMPLE_COUNT>, NDspAtoms::CHANNEL_COUNT> samples{};
        samples[0][0] = 1;
        const std::array channels{samples[0].data(), samples[1].data()};
        atom.process(channels, SAMPLE_COUNT);
        return samples;
    };
    const auto expected = respond(GROUPED);
    const auto actual = respond(SPLIT);
    for (std::size_t channel = 0; channel < actual.size(); ++channel)
        expectSamplesNear({actual[channel], expected[channel]});
}

TEST(AtomEq, DesignLimitsCanBeSetByTheCaller) {
    NDspAtoms::sEqLimits<double> limits;
    constexpr double FREQUENCY_HZ = 4;
    constexpr double GAIN_DB = 12;
    constexpr double AMPLITUDE_DB_SCALE = 20;
    constexpr double RESPONSE_TOLERANCE = 0.001;
    limits.mMinimumFrequencyHz = 1;
    tAtom atom(1, limits);
    atom.setBand(0, {FREQUENCY_HZ, GAIN_DB, 1, true, false, NDspAtoms::eBandShape::BELL});
    EXPECT_NEAR(atom.getMagnitude(FREQUENCY_HZ), std::pow(10.0, GAIN_DB / AMPLITUDE_DB_SCALE),
                RESPONSE_TOLERANCE);
}

TEST(AtomEq, ExplicitTiltBoostsHighAndCutsLowByTheRequestedGain) {
    constexpr double GAIN_DB = 6;
    constexpr double DB_PER_DECADE = 20;
    constexpr double CENTRE_HZ = 1000;
    constexpr double PLATEAU_TOLERANCE = 0.002;
    const auto boost = std::pow(10.0, GAIN_DB / DB_PER_DECADE);
    for (const auto slope : {12.0, 24.0}) {
        tAtom atom(1);
        tBand band{CENTRE_HZ, GAIN_DB, 1, true, false, NDspAtoms::eBandShape::TILT_SHELF};
        band.mSlopeDb = slope;
        atom.setBand(0, band);
        EXPECT_NEAR(atom.getMagnitude(0), 1 / boost, TOLERANCE);
        EXPECT_NEAR(atom.getMagnitude(SAMPLE_RATE_HZ / 2), boost, PLATEAU_TOLERANCE);
    }
}

TEST(AtomEq, ExplicitAllPassUsesButterworthDampingAtUnitQ) {
    constexpr double CENTRE_HZ = 1000;
    constexpr double TEST_HZ = 500;
    constexpr double SLOPE_DB = 12;
    const auto ratio = std::tan(std::numbers::pi * TEST_HZ / SAMPLE_RATE_HZ) /
                       std::tan(std::numbers::pi * CENTRE_HZ / SAMPLE_RATE_HZ);
    const std::complex<double> denominator{1 - ratio * ratio, std::numbers::sqrt2 * ratio};
    tAtom atom(1);
    tBand band{CENTRE_HZ, 0, 1, true, false, NDspAtoms::eBandShape::ALL_PASS};
    band.mSlopeDb = SLOPE_DB;
    atom.setBand(0, band);
    const auto actual = atom.getBandResponse(atom.makeResponsePoint(TEST_HZ), 0);
    EXPECT_NEAR(std::abs(actual - std::conj(denominator) / denominator), 0, TOLERANCE);
}

TEST(AtomEq, SteepNotchUsesAnAnalogButterworthStopband) {
    constexpr double CENTRE_HZ = 8000, QUALITY = 0.5, SLOPE_DB = 24;
    constexpr double SKIRT_TOLERANCE_DB = 0.15, TRANSITION_TOLERANCE = 0.001;
    constexpr double SLOPE_STEP_DB = 0.0001;
    tAtom atom(1);
    tBand band{CENTRE_HZ, 0, QUALITY, true, false, NDspAtoms::eBandShape::NOTCH};
    band.mSlopeDb = SLOPE_DB;
    atom.setBand(0, band);
    const auto bandwidth = std::numbers::sqrt2 / QUALITY;
    const auto skirtRatio = bandwidth / (2 - 0.5);
    const auto expectedDb = -10 * std::log10(1 + std::pow(skirtRatio, 4));
    const auto skirt = atom.getMagnitude(CENTRE_HZ / 2);
    EXPECT_NEAR(20 * std::log10(skirt), expectedDb, SKIRT_TOLERANCE_DB);
    EXPECT_LT(atom.getMagnitude(CENTRE_HZ), TOLERANCE);
    for (const auto offset : {-SLOPE_STEP_DB, SLOPE_STEP_DB}) {
        band.mSlopeDb = SLOPE_DB + offset;
        atom.setBand(0, band);
        EXPECT_NEAR(atom.getMagnitude(CENTRE_HZ / 2), skirt, TRANSITION_TOLERANCE);
    }
}

TEST(AtomEq, SteepBandPassKeepsTheCentreAndBothButterworthSkirts) {
    constexpr double CENTRE_HZ = 120, QUALITY = 2, SLOPE_DB = 24;
    constexpr double RESPONSE_TOLERANCE = 0.002;
    tAtom atom(1);
    tBand band{CENTRE_HZ, 0, QUALITY, true, false, NDspAtoms::eBandShape::BAND_PASS};
    band.mSlopeDb = SLOPE_DB;
    for (const auto offset : {-0.0001, 0.0, 0.0001}) {
        band.mSlopeDb = SLOPE_DB + offset;
        atom.setBand(0, band);
        EXPECT_NEAR(atom.getMagnitude(CENTRE_HZ), 1, RESPONSE_TOLERANCE);
        for (const auto ratio : {0.5, 2.0}) {
            const auto skirt = (ratio - 1 / ratio) * QUALITY / std::numbers::sqrt2;
            const auto expected = 1 / std::sqrt(1 + std::pow(skirt, 4));
            EXPECT_NEAR(atom.getMagnitude(CENTRE_HZ * ratio), expected, RESPONSE_TOLERANCE);
        }
    }
}

TEST(AtomEq, SteepAllPassUsesButterworthSectionsAndQuality) {
    constexpr double CENTRE_HZ = 8000;
    constexpr double TEST_HZ = 6000;
    constexpr double QUALITY = 0.5;
    constexpr double SLOPE_DB = 48;
    constexpr double ROUNDING_DB = 0.000004;
    constexpr std::uint32_t SECTIONS = 4;
    const auto ratio = std::tan(std::numbers::pi * TEST_HZ / SAMPLE_RATE_HZ) /
                       std::tan(std::numbers::pi * CENTRE_HZ / SAMPLE_RATE_HZ);
    std::complex<double> expected{1, 0};
    for (std::uint32_t section = 0; section < SECTIONS; ++section) {
        auto quality = 1.0 / (2 * std::cos(std::numbers::pi * (2 * section + 1) / (4 * SECTIONS)));
        if (section + 1 == SECTIONS)
            quality *= QUALITY;
        const std::complex<double> denominator{1 - ratio * ratio, ratio / quality};
        expected *= std::conj(denominator) / denominator;
    }
    for (const auto slope : {SLOPE_DB - ROUNDING_DB, SLOPE_DB, SLOPE_DB + ROUNDING_DB}) {
        tAtom atom(1);
        tBand band{CENTRE_HZ, 0, QUALITY, true, false, NDspAtoms::eBandShape::ALL_PASS};
        band.mSlopeDb = slope;
        atom.setBand(0, band);
        const auto actual = atom.getBandResponse(atom.makeResponsePoint(TEST_HZ), 0);
        EXPECT_NEAR(std::abs(actual - expected), 0, TOLERANCE);
    }
}

// NOLINTNEXTLINE(readability-function-cognitive-complexity) - Assert macros add hidden branches.
TEST(AtomEq, RoundedCutSlopeMatchesItsLandmark) {
    constexpr double CENTRE_HZ = 1000;
    constexpr double TEST_HZ = 800;
    constexpr double SLOPE_DB = 24;
    constexpr double ROUNDING_DB = 0.000004;
    for (const auto shape : {NDspAtoms::eBandShape::LOW_CUT, NDspAtoms::eBandShape::HIGH_CUT}) {
        tAtom reference(1);
        tBand band{CENTRE_HZ, 0, 1, true, false, shape};
        band.mSlopeDb = SLOPE_DB;
        reference.setBand(0, band);
        const auto expected = reference.getBandResponse(reference.makeResponsePoint(TEST_HZ), 0);
        for (const auto slope : {SLOPE_DB - ROUNDING_DB, SLOPE_DB + ROUNDING_DB}) {
            tAtom atom(1);
            band.mSlopeDb = slope;
            atom.setBand(0, band);
            const auto actual = atom.getBandResponse(atom.makeResponsePoint(TEST_HZ), 0);
            EXPECT_NEAR(std::abs(actual - expected), 0, TOLERANCE);
        }
    }
}

TEST(AtomEq, SteepCutQualityScalesOnlyTheResonantSection) {
    constexpr double CENTRE_HZ = 1000;
    constexpr double SLOPE_DB = 24;
    constexpr double QUALITY = 2;
    for (const auto shape : {NDspAtoms::eBandShape::LOW_CUT, NDspAtoms::eBandShape::HIGH_CUT}) {
        tAtom atom(1);
        tBand band{CENTRE_HZ, 0, 1, true, false, shape};
        band.mSlopeDb = SLOPE_DB;
        atom.setBand(0, band);
        const auto neutral = atom.getMagnitude(CENTRE_HZ);
        band.mQ = QUALITY;
        atom.setBand(0, band);
        EXPECT_NEAR(atom.getMagnitude(CENTRE_HZ), neutral * QUALITY, TOLERANCE);
    }
}

TEST(AtomEq, FractionalCutSlopeChangesContinuouslyAcrossLandmarks) {
    constexpr double CENTRE_HZ = 1000;
    constexpr double TEST_HZ = 800;
    constexpr double QUALITY = 2;
    // The zero of an in-between slope moves with the square root of the slope.
    constexpr double SLOPE_STEP_DB = 0.00002;
    constexpr double MAX_RESPONSE_STEP = 0.002;
    for (const auto shape : {NDspAtoms::eBandShape::LOW_CUT, NDspAtoms::eBandShape::HIGH_CUT}) {
        for (const auto slope : {12.0, 18.0, 24.0, 30.0, 36.0, 42.0}) {
            tAtom atom(1);
            tBand band{CENTRE_HZ, 0, QUALITY, true, false, shape};
            band.mSlopeDb = slope - SLOPE_STEP_DB;
            atom.setBand(0, band);
            const auto point = atom.makeResponsePoint(TEST_HZ);
            const auto before = atom.getBandResponse(point, 0);
            band.mSlopeDb = slope;
            atom.setBand(0, band);
            const auto atLandmark = atom.getBandResponse(point, 0);
            band.mSlopeDb = slope + SLOPE_STEP_DB;
            atom.setBand(0, band);
            EXPECT_LT(std::abs(atLandmark - before), MAX_RESPONSE_STEP);
            EXPECT_LT(std::abs(atom.getBandResponse(point, 0) - atLandmark), MAX_RESPONSE_STEP);
        }
    }
}

TEST(AtomEq, TakingABandSoundsLikeSettingIt) {
    constexpr double RATE_HZ = 48000.0;
    constexpr std::uint32_t BLOCK_SIZE = 64;
    using NDspAtoms::eBandPlacement;
    using NDspAtoms::eBandShape;
    tBand boost{.mFrequencyHz = 1000.0, .mGainDb = 6.0, .mQ = 1.0, .mUsed = true};
    auto cut = boost;
    cut.mGainDb = -9.0;
    auto left = cut;
    left.mPlacement = eBandPlacement::LEFT;
    auto shelf = left;
    shelf.mShape = eBandShape::LOW_SHELF;
    auto bypassed = shelf;
    bypassed.mBypassed = true;
    tAtom source(1), taking(1), setting(1);
    for (auto* atom : {&source, &taking, &setting})
        atom->prepare(RATE_HZ);
    // Each change starts while the last one still fades.
    for (const auto& band : {boost, cut, left, shelf, bypassed, boost, tBand{}, left}) {
        source.setBand(0, band);
        taking.takeBand(0, source, true);
        setting.setBand(0, band, true);
        std::array<std::array<double, BLOCK_SIZE>, 2> taken, set;
        for (std::uint32_t sample = 0; sample < BLOCK_SIZE; ++sample) {
            taken[0][sample] = set[0][sample] = std::sin(0.1 * sample);
            taken[1][sample] = set[1][sample] = std::cos(0.2 * sample);
        }
        taking.process(std::array{taken[0].data(), taken[1].data()}, BLOCK_SIZE);
        setting.process(std::array{set[0].data(), set[1].data()}, BLOCK_SIZE);
        EXPECT_EQ(taken, set);
        EXPECT_EQ(taking.getBandSettings(0), band);
    }
}

TEST(AtomEq, EmptyCapacityIsRejected) {
    EXPECT_THROW(tAtom(0), std::invalid_argument);
}

TEST(AtomEq, InvalidDesignLimitsAreRejected) {
    NDspAtoms::sEqLimits<double> limits;
    limits.mMinimumQ = limits.mMaximumQ + 1;
    EXPECT_THROW(tAtom(1, limits), std::invalid_argument);
}

TEST(AtomEq, InvalidSlopeDesignIsRejected) {
    NDspAtoms::sEqLimits<double> design;
    design.mShelfQExponent = 0;
    EXPECT_THROW(tAtom(1, design), std::invalid_argument);
}
} // namespace
