#include "DspAtoms/filter/AtomEq.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstdint>
#include <gtest/gtest.h>
#include <limits>
#include <numbers>

namespace {
using NDspAtoms::eBandShape;
using tAtom = NDspAtoms::CAtomEq<double>;
using tBand = NDspAtoms::sBandSettings<double>;
using tComplex = std::complex<double>;

constexpr double SAMPLE_RATE_HZ = 48000;
constexpr double DB_PER_POLE = 6;
constexpr double AMPLITUDE_DB_SCALE = 20;
constexpr double LOW_CENTRE_HZ = 300; // Far below Nyquist, where the analog response applies.
constexpr double ANALOG_TOLERANCE_DB = 0.02;

double toDb(double magnitude) {
    return AMPLITUDE_DB_SCALE * std::log10(magnitude);
}

// NOLINTNEXTLINE(bugprone-easily-swappable-parameters) - Same order as the band settings.
tBand makeBand(eBandShape shape, double frequencyHz, double slopeDb, double gainDb = 0,
               double quality = 1) {
    tBand band{frequencyHz, gainDb, quality, true, false, shape};
    band.mSlopeDb = slopeDb;
    return band;
}

tComplex response(const tBand& band, double frequencyHz) {
    tAtom atom(1);
    atom.setBand(0, band);
    return atom.getBandResponse(atom.makeResponsePoint(frequencyHz), 0);
}

double responseDb(const tBand& band, double frequencyHz) {
    return toDb(std::abs(response(band, frequencyHz)));
}

// Damping of a Butterworth pole pair, with the pole spacing of a fractional order.
double pairDamping(std::uint32_t pair, double order) {
    return 2 * std::cos(std::numbers::pi / 2 * (1 - (2 * pair + 1) / order));
}

// The last pair of an even pole count splits into the real poles of the order below.
// NOLINTNEXTLINE(bugprone-easily-swappable-parameters) - Test helper; the names carry the units.
double shelfDamping(std::uint32_t pair, double order, double gainDb) {
    constexpr double LOG_AMPLITUDE_PER_PAIR_DB = std::numbers::ln10 / 80;
    const auto poles = static_cast<std::uint32_t>(std::ceil(order));
    if (poles != 2 * (pair + 1))
        return pairDamping(pair, order);
    const auto split = 2 * std::cosh(gainDb * LOG_AMPLITUDE_PER_PAIR_DB / (poles - 1));
    auto product = std::pow(split, poles - order) * std::pow(2, (order - poles + 1) / 2);
    for (std::uint32_t other = 0; other < pair; ++other)
        product /= pairDamping(other, order);
    return product;
}

// High shelf in s with the order's poles sharing the gain evenly.
tComplex analogShelf(tComplex s, double order, double gainDb) {
    constexpr double DB_LOG_BASE = 10;
    constexpr double PAIR_SCALE = 80;
    const auto poles = static_cast<std::uint32_t>(std::ceil(order));
    const auto pairCount = poles / 2;
    tComplex result{1, 0};
    for (std::uint32_t pair = 0; pair < pairCount; ++pair) {
        const auto weight = std::min(2.0, order - 2 * pair);
        const auto radius = std::pow(DB_LOG_BASE, gainDb * weight / order / PAIR_SCALE);
        const auto damping = shelfDamping(pair, order, gainDb);
        result *= (1.0 + damping * radius * s + radius * radius * s * s) /
                  (1.0 + damping / radius * s + s * s / (radius * radius));
    }
    if (poles != 2 * pairCount) {
        const auto weight = order - 2 * pairCount;
        const auto radius = std::pow(DB_LOG_BASE, 2 * gainDb * weight / order / PAIR_SCALE);
        result *= (1.0 + radius * s) / (1.0 + s / radius);
    }
    return result;
}

// NOLINTNEXTLINE(readability-function-cognitive-complexity) - Assert macros add hidden branches.
TEST(EqSlope, WholeOrderHighCutsKeepTheAnalogStopbandUpToNyquist) {
    constexpr double CENTRE_HZ = 9000, NYQUIST_HZ = SAMPLE_RATE_HZ / 2;
    // The biquad fit bends slightly between the cutoff and Nyquist.
    constexpr double TOLERANCE_PER_POLE_DB = 0.2;
    for (const auto order : {1, 2, 3, 4, 5, 8, 16}) {
        for (const auto frequencyHz : {4000.0, CENTRE_HZ, 15000.0, NYQUIST_HZ}) {
            SCOPED_TRACE(testing::Message() << "order=" << order << " Hz=" << frequencyHz);
            const auto expected =
                -toDb(std::sqrt(1 + std::pow(frequencyHz / CENTRE_HZ, 2 * order)));
            const auto band = makeBand(eBandShape::HIGH_CUT, CENTRE_HZ, DB_PER_POLE * order);
            EXPECT_NEAR(responseDb(band, frequencyHz), expected, TOLERANCE_PER_POLE_DB * order);
        }
    }
}

// NOLINTNEXTLINE(readability-function-cognitive-complexity) - Assert macros add hidden branches.
TEST(EqSlope, WholeOrderLowCutsKeepTheAnalogResponse) {
    constexpr double CENTRE_HZ = 4000;
    constexpr double RESPONSE_TOLERANCE_DB = 0.2;
    for (const auto order : {1, 2, 3, 5, 8}) {
        for (const auto frequencyHz : {2000.0, CENTRE_HZ, 12000.0}) {
            SCOPED_TRACE(testing::Message() << "order=" << order << " Hz=" << frequencyHz);
            const auto expected =
                -toDb(std::sqrt(1 + std::pow(CENTRE_HZ / frequencyHz, 2 * order)));
            const auto band = makeBand(eBandShape::LOW_CUT, CENTRE_HZ, DB_PER_POLE * order);
            EXPECT_NEAR(responseDb(band, frequencyHz), expected, RESPONSE_TOLERANCE_DB);
        }
    }
}

// NOLINTNEXTLINE(readability-function-cognitive-complexity) - Assert macros add hidden branches.
TEST(EqSlope, InBetweenCutsKeepTheCutoffAtMinusThreeDecibels) {
    const auto cutoffDb = -toDb(std::numbers::sqrt2);
    for (const auto shape : {eBandShape::LOW_CUT, eBandShape::HIGH_CUT})
        for (const auto slopeDb : {7.0, 9.0, 11.0, 15.0, 20.0, 33.0, 84.5}) {
            SCOPED_TRACE(slopeDb);
            EXPECT_NEAR(responseDb(makeBand(shape, LOW_CENTRE_HZ, slopeDb), LOW_CENTRE_HZ),
                        cutoffDb, ANALOG_TOLERANCE_DB);
        }
}

// NOLINTNEXTLINE(readability-function-cognitive-complexity) - Assert macros add hidden branches.
TEST(EqSlope, NotchKeepsItsAnalogWidthAtHighFrequencies) {
    constexpr double CENTRE_HZ = 6400, SLOPE_DB = 12, QUALITY = 6.75, TOLERANCE_DB = 0.05;
    for (const auto ratio : {0.5, 0.9, 0.95, 1.05, 1.1, 1.5}) {
        const auto bandwidth = std::numbers::sqrt2 / QUALITY * ratio;
        const auto stop = 1 - ratio * ratio;
        EXPECT_NEAR(responseDb(makeBand(eBandShape::NOTCH, CENTRE_HZ, SLOPE_DB, 0, QUALITY),
                               ratio * CENTRE_HZ),
                    toDb(std::abs(stop) / std::hypot(stop, bandwidth)), TOLERANCE_DB)
            << ratio;
    }
}

TEST(EqSlope, FiltersAboveNyquistKeepTheAudiblePartOfTheirAnalogCurve) {
    constexpr double SLOPE_DB = 12, GAIN_DB = 6, REFERENCE_RATE_HZ = 384000;
    constexpr std::uint32_t PROBE_COUNT = 10;
    constexpr double PROBE_STEP_HZ = 2000;
    constexpr double TOLERANCE_DB = 0.3;
    for (const auto centreHz : {24000.0, 27000.0, 30000.0})
        for (const auto shape : {eBandShape::HIGH_SHELF, eBandShape::LOW_SHELF, eBandShape::BELL,
                                 eBandShape::HIGH_CUT}) {
            const auto band = makeBand(shape, centreHz, SLOPE_DB, GAIN_DB);
            tAtom reference(1);
            reference.prepare(REFERENCE_RATE_HZ);
            reference.setBand(0, band);
            for (std::uint32_t probe = 1; probe <= PROBE_COUNT; ++probe) {
                const auto frequencyHz = probe * PROBE_STEP_HZ;
                EXPECT_NEAR(responseDb(band, frequencyHz),
                            toDb(reference.getMagnitude(frequencyHz)), TOLERANCE_DB)
                    << static_cast<int>(shape) << " at " << centreHz << ", " << frequencyHz;
            }
        }
}

TEST(EqSlope, GentleCutsFallEvenlyOverSeveralOctaves) {
    constexpr double SLOPE_TOLERANCE_DB = 0.3;
    constexpr double SPAN_OCTAVES = 5;
    for (const auto slopeDb : {1.0, 3.0, 5.0}) {
        SCOPED_TRACE(slopeDb);
        const auto high = makeBand(eBandShape::HIGH_CUT, 100, slopeDb);
        EXPECT_NEAR(responseDb(high, 200) - responseDb(high, 200 * std::exp2(SPAN_OCTAVES)),
                    slopeDb * SPAN_OCTAVES, slopeDb * SLOPE_TOLERANCE_DB);
        const auto low = makeBand(eBandShape::LOW_CUT, 3200, slopeDb);
        EXPECT_NEAR(responseDb(low, 1600) - responseDb(low, 1600 / std::exp2(SPAN_OCTAVES)),
                    slopeDb * SPAN_OCTAVES, slopeDb * SLOPE_TOLERANCE_DB);
    }
}

// NOLINTNEXTLINE(readability-function-cognitive-complexity) - Assert macros add hidden branches.
TEST(EqSlope, ShelvesShareTheGainBetweenButterworthPoles) {
    constexpr double GAIN_DB = 9;
    for (const auto slopeDb : {6.0, 9.0, 12.0, 15.0, 24.0, 40.0}) {
        for (const auto ratio : {0.5, 0.9, 1.0, 1.5}) {
            SCOPED_TRACE(testing::Message() << "slope=" << slopeDb << " ratio=" << ratio);
            const auto order = slopeDb / DB_PER_POLE;
            const tComplex s{0, ratio};
            const auto frequencyHz = LOW_CENTRE_HZ * ratio;
            EXPECT_NEAR(
                responseDb(makeBand(eBandShape::HIGH_SHELF, LOW_CENTRE_HZ, slopeDb, GAIN_DB),
                           frequencyHz),
                toDb(std::abs(analogShelf(s, order, GAIN_DB))), ANALOG_TOLERANCE_DB);
            EXPECT_NEAR(responseDb(makeBand(eBandShape::LOW_SHELF, LOW_CENTRE_HZ, slopeDb, GAIN_DB),
                                   frequencyHz),
                        GAIN_DB + toDb(std::abs(analogShelf(s, order, -GAIN_DB))),
                        ANALOG_TOLERANCE_DB);
        }
    }
}

// NOLINTNEXTLINE(readability-function-cognitive-complexity) - Assert macros add hidden branches.
TEST(EqSlope, BellsTransformTheShelfToABandAroundTheCentre) {
    constexpr double GAIN_DB = 12, QUALITY = 1.5;
    constexpr double BELL_POLE_DB = 2 * DB_PER_POLE;
    for (const auto slopeDb : {12.0, 18.0, 24.0, 36.0, 96.0}) {
        for (const auto ratio : {0.4, 0.8, 1.0, 1.6}) {
            SCOPED_TRACE(testing::Message() << "slope=" << slopeDb << " ratio=" << ratio);
            const tComplex s{0, ratio};
            // The low-pass counterpart of the shelf has its gain at DC.
            const auto position = s * std::numbers::sqrt2 / QUALITY / (s * s + 1.0);
            const auto finite = std::isfinite(std::abs(position)) ? position : tComplex{0, 1e9};
            const auto expected =
                toDb(std::abs(analogShelf(finite, slopeDb / BELL_POLE_DB, GAIN_DB)));
            const auto frequencyHz = LOW_CENTRE_HZ * ratio;
            const auto boost = responseDb(
                makeBand(eBandShape::BELL, LOW_CENTRE_HZ, slopeDb, GAIN_DB, QUALITY), frequencyHz);
            const auto cut = responseDb(
                makeBand(eBandShape::BELL, LOW_CENTRE_HZ, slopeDb, -GAIN_DB, QUALITY), frequencyHz);
            EXPECT_NEAR(boost, expected, ANALOG_TOLERANCE_DB);
            EXPECT_NEAR(boost, -cut, ANALOG_TOLERANCE_DB);
        }
    }
}

// NOLINTNEXTLINE(readability-function-cognitive-complexity) - Assert macros add hidden branches.
TEST(EqSlope, GentleBandPassKeepsUnityGainAtTheCentreAndEvenSkirts) {
    constexpr double SLOPE_DB = 6, SKIRT_TOLERANCE_DB = 1;
    const auto band = makeBand(eBandShape::BAND_PASS, 1000, SLOPE_DB);
    EXPECT_NEAR(responseDb(band, 1000), 0, ANALOG_TOLERANCE_DB);
    // Each skirt takes half of the slope.
    EXPECT_NEAR(responseDb(band, 250) - responseDb(band, 62.5), SLOPE_DB, SKIRT_TOLERANCE_DB);
    EXPECT_NEAR(responseDb(band, 2000) - responseDb(band, 8000), SLOPE_DB, SKIRT_TOLERANCE_DB);
}

// NOLINTNEXTLINE(readability-function-cognitive-complexity) - Assert macros add hidden branches.
TEST(EqSlope, AllPassUsesOneRealPoleForAnOddPoleCount) {
    constexpr double TOLERANCE = 0.001, TEST_RATIO = 0.7;
    const tComplex s{0, TEST_RATIO};
    for (const auto slopeDb : {12.0, 15.0, 18.0, 21.0}) {
        SCOPED_TRACE(slopeDb);
        const auto order = slopeDb / DB_PER_POLE;
        const auto poles = static_cast<std::uint32_t>(std::ceil(order));
        tComplex expected{1, 0};
        for (std::uint32_t pair = 0; pair < poles / 2; ++pair) {
            const auto linear = pairDamping(pair, order) * s;
            expected *= (1.0 - linear + s * s) / (1.0 + linear + s * s);
        }
        if (poles != 2 * (poles / 2))
            expected *= (s - 1.0) / (s + 1.0);
        const auto band = makeBand(eBandShape::ALL_PASS, LOW_CENTRE_HZ, slopeDb);
        EXPECT_NEAR(std::abs(response(band, LOW_CENTRE_HZ * TEST_RATIO) - expected), 0, TOLERANCE);
    }
}

// NOLINTNEXTLINE(readability-function-cognitive-complexity) - Assert macros add hidden branches.
TEST(EqSlope, GainShapesAreContinuousAroundZeroGainAndWholeSlopes) {
    constexpr double SMALL_GAIN_DB = 0.00001, SLOPE_STEP_DB = 0.001, GAIN_DB = 6;
    constexpr double MAX_STEP = 0.002;
    for (const auto shape : {eBandShape::BELL, eBandShape::LOW_SHELF, eBandShape::HIGH_SHELF,
                             eBandShape::TILT_SHELF}) {
        for (const auto slopeDb : {12.0, 24.0, 48.0}) {
            SCOPED_TRACE(testing::Message()
                         << "shape=" << static_cast<int>(shape) << " slope=" << slopeDb);
            for (const auto gainDb : {-SMALL_GAIN_DB, 0.0, SMALL_GAIN_DB})
                EXPECT_NEAR(std::abs(response(makeBand(shape, 1000, slopeDb, gainDb), 800) - 1.0),
                            0, MAX_STEP);
            const auto whole = response(makeBand(shape, 1000, slopeDb, GAIN_DB), 800);
            const auto above =
                response(makeBand(shape, 1000, slopeDb + SLOPE_STEP_DB, GAIN_DB), 800);
            EXPECT_NEAR(std::abs(above - whole), 0, MAX_STEP);
        }
    }
}

TEST(EqSlope, SteepTiltKeepsItsTransitionNearNyquist) {
    // Checked against measured gains of a 24 dB/octave tilt.
    struct sPoint {
        double mFrequencyHz;
        double mGainDb;
    };
    constexpr std::array POINTS{sPoint{6000, -5.419}, sPoint{8000, -2.411}, sPoint{10000, 1.823},
                                sPoint{12000, 4.266}, sPoint{14000, 5.24}};
    constexpr double CENTRE_HZ = 9000, SLOPE_DB = 24, GAIN_DB = 6, TOLERANCE_DB = 0.15;
    const auto band = makeBand(eBandShape::TILT_SHELF, CENTRE_HZ, SLOPE_DB, GAIN_DB);
    NDspAtoms::sEqLimits<double> limits;
    limits.mTiltShelfFit = NDspAtoms::eShelfFit::TRANSITION;
    tAtom atom(1, limits);
    atom.setBand(0, band);
    for (const auto& [frequencyHz, gainDb] : POINTS)
        EXPECT_NEAR(toDb(atom.getMagnitude(frequencyHz)), gainDb, TOLERANCE_DB) << frequencyHz;
}

// NOLINTNEXTLINE(readability-function-cognitive-complexity) - Assert macros add hidden branches.
TEST(EqSlope, BrickwallKeepsAFlatPassbandAndADeepStopband) {
    constexpr double PASSBAND_RIPPLE_DB = 0.026, STOPBAND_DB = -89.9;
    for (const auto centreHz : {100.0, 1000.0, 9000.0}) {
        const auto high = makeBand(eBandShape::HIGH_CUT, centreHz, NDspAtoms::BRICKWALL_SLOPE_DB);
        const auto low = makeBand(eBandShape::LOW_CUT, centreHz, NDspAtoms::BRICKWALL_SLOPE_DB);
        for (const auto ratio : {0.1, 0.5, 0.8, 0.95, 0.99}) {
            EXPECT_NEAR(responseDb(high, centreHz * ratio), 0, PASSBAND_RIPPLE_DB) << centreHz;
            EXPECT_NEAR(responseDb(low, centreHz / ratio), 0, PASSBAND_RIPPLE_DB) << centreHz;
        }
        for (const auto ratio : {1.15, 1.3, 2.0}) {
            EXPECT_LT(responseDb(high, centreHz * ratio), STOPBAND_DB) << centreHz;
            EXPECT_LT(responseDb(low, centreHz / ratio), STOPBAND_DB) << centreHz;
        }
    }
}

// NOLINTNEXTLINE(readability-function-cognitive-complexity) - Assert macros add hidden branches.
TEST(EqSlope, OnlyCutsHaveABrickwall) {
    constexpr double PROBE_HZ = 1300, CENTRE_HZ = 1000, GAIN_DB = 6;
    for (const auto shape : {eBandShape::BELL, eBandShape::LOW_SHELF, eBandShape::NOTCH}) {
        EXPECT_FALSE(NDspAtoms::isBrickwall(shape, NDspAtoms::BRICKWALL_SLOPE_DB));
        EXPECT_DOUBLE_EQ(
            responseDb(makeBand(shape, CENTRE_HZ, NDspAtoms::BRICKWALL_SLOPE_DB, GAIN_DB),
                       PROBE_HZ),
            responseDb(makeBand(shape, CENTRE_HZ, NDspAtoms::MAX_SLOPE_DB, GAIN_DB), PROBE_HZ));
    }
}

double largestExcessDb(tAtom& atom, const tBand& band, double sampleRateHz) {
    constexpr std::uint32_t POINT_COUNT = 24;
    constexpr double FIRST_HZ = 10;
    atom.setBand(0, band);
    const auto step = std::pow(sampleRateHz / 2 / FIRST_HZ, 1.0 / POINT_COUNT);
    auto frequencyHz = FIRST_HZ;
    auto largest = -std::numeric_limits<double>::infinity();
    for (std::uint32_t point = 0; point < POINT_COUNT; ++point) {
        const auto magnitude = atom.getMagnitude(frequencyHz);
        if (!std::isfinite(magnitude))
            return std::numeric_limits<double>::infinity();
        largest = std::max(largest, toDb(magnitude) - std::abs(band.mGainDb));
        frequencyHz *= step;
    }
    return largest;
}

// NOLINTNEXTLINE(readability-function-cognitive-complexity) - Assert macros add hidden branches.
TEST(EqSlope, ExtremeSettingsStayFiniteAndNearTheRequestedGain) {
    constexpr std::array SHAPES{
        eBandShape::BELL,    eBandShape::LOW_SHELF, eBandShape::HIGH_SHELF, eBandShape::TILT_SHELF,
        eBandShape::LOW_CUT, eBandShape::HIGH_CUT,  eBandShape::BAND_PASS,  eBandShape::ALL_PASS};
    constexpr double GAIN_DB = 30;
    constexpr double RESONANCE_DB = 36; // Room for a Q of 20 and shelf overshoot.
    for (const auto sampleRateHz : {44100.0, 192000.0}) {
        tAtom atom(1);
        atom.prepare(sampleRateHz);
        for (const auto shape : SHAPES)
            for (const auto frequencyHz : {10.0, 700.0, 12000.0, 21000.0})
                for (const auto slopeDb : {0.5, 6.0, 9.0, 12.0, 25.0, 96.0})
                    for (const auto quality : {0.1, 1.0, 20.0})
                        for (const auto gainDb : {-GAIN_DB, 0.5, GAIN_DB})
                            EXPECT_LT(largestExcessDb(
                                          atom,
                                          makeBand(shape, frequencyHz, slopeDb, gainDb, quality),
                                          sampleRateHz),
                                      RESONANCE_DB)
                                << "shape=" << static_cast<int>(shape) << " Hz=" << frequencyHz
                                << " slope=" << slopeDb << " Q=" << quality << " gain=" << gainDb
                                << " rate=" << sampleRateHz;
    }
}
} // namespace
