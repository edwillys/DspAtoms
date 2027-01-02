#include "DspAtoms/AtomJfet.h"

#include "ReferenceFile.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <gtest/gtest.h>
#include <numbers>
#include <span>
#include <string>
#include <vector>

namespace {
// The values of scripts/circuits/jfet.cir.
template <typename Scalar>
constexpr NDspAtoms::sJfetModel<Scalar> MODEL{
    .mTransconductanceAPerV2 = static_cast<Scalar>(1e-3),
    .mThresholdVolt = Scalar{-2},
    .mChannelModulationPerVolt = static_cast<Scalar>(0.01),
    .mGateSaturationCurrentA = static_cast<Scalar>(1e-14)};
template <typename Scalar>
constexpr NDspAtoms::sJfetCircuit<Scalar> CIRCUIT{.mSupplyVolt = Scalar{9},
                                                  .mInputResistanceOhm = Scalar{1000},
                                                  .mInputCapacitanceF = static_cast<Scalar>(22e-9),
                                                  .mGateResistanceOhm = Scalar{500000},
                                                  .mSourceResistanceOhm = Scalar{1000},
                                                  .mBypassCapacitanceF = Scalar{0},
                                                  .mDrainResistanceOhm = Scalar{3300},
                                                  .mOutputCapacitanceF = static_cast<Scalar>(1e-6),
                                                  .mLoadResistanceOhm = Scalar{100000}};
constexpr double BYPASS_F = 1e-6;
constexpr double FREQUENCY_HZ = 1000.0;
constexpr double SAMPLE_RATE_HZ = 48e3;
constexpr double DEFAULT_AMPLITUDE_VOLT = 0.1;

template <typename Scalar> NDspAtoms::sJfetCircuit<Scalar> bypassedCircuit() {
    auto circuit = CIRCUIT<Scalar>;
    circuit.mBypassCapacitanceF = static_cast<Scalar>(BYPASS_F);
    return circuit;
}

template <typename Scalar> class AtomJfet : public testing::Test {
  protected:
    using tJfet = NDspAtoms::CAtomJfet<Scalar>;

    static void process(tJfet& jfet, std::span<Scalar> samples) {
        const std::array channels{samples.data()};
        jfet.process(channels, static_cast<std::uint32_t>(samples.size()));
    }

    static std::vector<Scalar> sine(double amplitude, double sampleRateHz, std::size_t count) {
        std::vector<Scalar> samples;
        samples.reserve(count);
        for (std::size_t sample = 0; sample < count; ++sample)
            samples.push_back(static_cast<Scalar>(
                amplitude * std::sin(2.0 * std::numbers::pi * FREQUENCY_HZ *
                                     static_cast<double>(sample) / sampleRateHz)));
        return samples;
    }
};
using tScalars = testing::Types<float, double>;
TYPED_TEST_SUITE(AtomJfet, tScalars);
} // namespace

TYPED_TEST(AtomJfet, FollowsTheCircuit) {
    constexpr double REFERENCE_RATE_HZ = 400e3;
    constexpr std::size_t REFERENCE_STEP = 4; // One value every 10 us.
    constexpr double TOLERANCE_VOLT = 1e-3;
    auto signals = readReferenceFile("Jfet.csv");
    const auto count = signals.extract("time").mapped().size();
    ASSERT_EQ(signals.size(), 5U);
    for (const auto& [name, expected] : signals) {
        ASSERT_EQ(expected.size(), count);
        const auto bypassed = name == "bypassed";
        const auto amplitude = bypassed ? DEFAULT_AMPLITUDE_VOLT : std::stod(name);
        NDspAtoms::CAtomJfet<TypeParam> jfet(
            MODEL<TypeParam>, bypassed ? bypassedCircuit<TypeParam>() : CIRCUIT<TypeParam>, 1);
        jfet.prepare(static_cast<TypeParam>(REFERENCE_RATE_HZ));
        auto samples = this->sine(amplitude, REFERENCE_RATE_HZ, REFERENCE_STEP * count);
        this->process(jfet, samples);
        double largest = 0.0;
        for (std::size_t index = 0; index < count; ++index)
            largest =
                std::max(largest, std::abs(samples[REFERENCE_STEP * index] - expected[index]));
        EXPECT_LT(largest, TOLERANCE_VOLT) << name;
        this->RecordProperty(name, std::to_string(largest));
    }
}

TYPED_TEST(AtomJfet, RestsAtTheOperatingPoint) {
    constexpr double TOLERANCE_A = 1e-8;
    constexpr auto STARVED_DRAIN_OHM = TypeParam{100000};
    const auto& model = MODEL<TypeParam>;
    auto circuit = CIRCUIT<TypeParam>;
    const NDspAtoms::CAtomJfet<TypeParam> jfet(model, circuit, 1);
    const auto& point = jfet.operatingPoint();
    EXPECT_TRUE(point.mSaturated);
    // The current through both resistors is that of the saturation equation.
    const auto current = point.mSourceVolt / circuit.mSourceResistanceOhm;
    EXPECT_NEAR(point.mDrainCurrentA, current, TOLERANCE_A);
    EXPECT_NEAR((circuit.mSupplyVolt - point.mDrainVolt) / circuit.mDrainResistanceOhm, current,
                TOLERANCE_A);
    const auto overdrive = point.mGateVolt - point.mSourceVolt - model.mThresholdVolt;
    const auto modulation =
        TypeParam{1} + model.mChannelModulationPerVolt * (point.mDrainVolt - point.mSourceVolt);
    EXPECT_NEAR(model.mTransconductanceAPerV2 * overdrive * overdrive * modulation, current,
                TOLERANCE_A);

    circuit.mDrainResistanceOhm = STARVED_DRAIN_OHM;
    const NDspAtoms::CAtomJfet<TypeParam> starved(model, circuit, 1);
    EXPECT_FALSE(starved.operatingPoint().mSaturated);
}

TYPED_TEST(AtomJfet, QuietSignalsGetTheSmallSignalGain) {
    constexpr double AMPLITUDE_VOLT = 0.01, TOLERANCE = 0.02;
    constexpr std::size_t PERIOD_SAMPLES = 48;
    // So large that they have no influence at this frequency.
    constexpr auto LARGE_F = static_cast<TypeParam>(1e-3);
    for (auto circuit : {CIRCUIT<TypeParam>, bypassedCircuit<TypeParam>()}) {
        circuit.mInputCapacitanceF = circuit.mOutputCapacitanceF = LARGE_F;
        if (circuit.mBypassCapacitanceF > TypeParam{0})
            circuit.mBypassCapacitanceF = LARGE_F;
        NDspAtoms::CAtomJfet<TypeParam> jfet(MODEL<TypeParam>, circuit, 1);
        auto samples = this->sine(AMPLITUDE_VOLT, SAMPLE_RATE_HZ, PERIOD_SAMPLES);
        this->process(jfet, samples);
        const auto [lowest, highest] = std::ranges::minmax(samples);
        EXPECT_NEAR(-(highest - lowest) / (2.0 * AMPLITUDE_VOLT), jfet.smallSignalGain(),
                    TOLERANCE);
    }
}

TYPED_TEST(AtomJfet, GlidesToANewSourceResistorWithoutAThump) {
    constexpr auto LOW_OHM = TypeParam{470}, HIGH_OHM = TypeParam{3300};
    constexpr double QUIET_VOLT = 0.01, TOLERANCE = 0.03, LARGEST_THUMP_VOLT = 1.5e-3;
    constexpr std::size_t GLIDE_SAMPLES = 2400, PERIOD_SAMPLES = 48;
    for (auto circuit : {CIRCUIT<TypeParam>, bypassedCircuit<TypeParam>()}) {
        circuit.mSourceResistanceOhm = HIGH_OHM;
        NDspAtoms::CAtomJfet<TypeParam> jfet(MODEL<TypeParam>, circuit, 1);
        const auto highGain = jfet.smallSignalGain();
        jfet.setSourceResistance(LOW_OHM); // Moves the drain by volts.
        std::vector<TypeParam> silence(GLIDE_SAMPLES);
        this->process(jfet, silence);
        const auto [lowest, highest] = std::ranges::minmax(silence);
        EXPECT_LT(std::max(-lowest, highest), LARGEST_THUMP_VOLT);

        // Now it is the same as one that was built with this resistor.
        circuit.mSourceResistanceOhm = LOW_OHM;
        NDspAtoms::CAtomJfet<TypeParam> expected(MODEL<TypeParam>, circuit, 1);
        EXPECT_GT(std::abs(jfet.smallSignalGain()), std::abs(highGain));
        EXPECT_NEAR(jfet.smallSignalGain(), expected.smallSignalGain(), TOLERANCE);
        EXPECT_NEAR(jfet.operatingPoint().mDrainVolt, expected.operatingPoint().mDrainVolt, 1e-5);
        auto samples = this->sine(QUIET_VOLT, SAMPLE_RATE_HZ, PERIOD_SAMPLES);
        auto reference = samples;
        jfet.reset();
        this->process(jfet, samples);
        this->process(expected, reference);
        for (std::size_t sample = 0; sample < PERIOD_SAMPLES; ++sample)
            ASSERT_NEAR(samples[sample], reference[sample], 1e-5);
    }
}

TYPED_TEST(AtomJfet, SilenceStaysSilent) {
    constexpr std::size_t SECOND = 48000;
    constexpr double TOLERANCE_VOLT = 1e-4;
    NDspAtoms::CAtomJfet<TypeParam> jfet(MODEL<TypeParam>, bypassedCircuit<TypeParam>(), 1);
    std::vector<TypeParam> samples(SECOND);
    this->process(jfet, samples);
    for (const auto sample : samples)
        ASSERT_NEAR(sample, 0.0, TOLERANCE_VOLT);
}

TYPED_TEST(AtomJfet, RecoversFromExtremeInputs) {
    constexpr std::size_t BURST_SAMPLES = 100, RECOVERY_SAMPLES = 240000;
    constexpr double TOLERANCE_VOLT = 1e-3;
    // The charged capacitors can add a little to the limit.
    constexpr auto MAX_OUTPUT_VOLT = 1.1 * NDspAtoms::CAtomJfet<TypeParam>::MAX_INPUT_VOLT;
    NDspAtoms::CAtomJfet<TypeParam> jfet(MODEL<TypeParam>, bypassedCircuit<TypeParam>(), 1);
    for (const auto input : {1e-3, -1e-3, 1.0, -1.0, 30.0, -30.0, 1e12, -1e12, 1e30, -1e30}) {
        std::vector<TypeParam> samples(BURST_SAMPLES, static_cast<TypeParam>(input));
        this->process(jfet, samples);
        for (const auto sample : samples)
            ASSERT_LT(std::abs(sample), MAX_OUTPUT_VOLT) << input;
    }
    std::vector<TypeParam> silence(RECOVERY_SAMPLES);
    this->process(jfet, silence);
    EXPECT_NEAR(silence.back(), 0.0, TOLERANCE_VOLT);
}

TYPED_TEST(AtomJfet, BlockLengthAndChannelsDoNotChangeTheSound) {
    constexpr std::size_t SAMPLE_COUNT = 3000, SHORT_BLOCK = 37;
    constexpr double LOUD_VOLT = 3.0, QUIET_VOLT = 0.5;
    constexpr auto OHM = TypeParam{3300};
    auto expected = this->sine(LOUD_VOLT, SAMPLE_RATE_HZ, SAMPLE_COUNT);
    std::array split{expected, this->sine(QUIET_VOLT, SAMPLE_RATE_HZ, SAMPLE_COUNT)};
    NDspAtoms::CAtomJfet<TypeParam> whole(MODEL<TypeParam>, bypassedCircuit<TypeParam>(), 1);
    whole.setSourceResistance(OHM); // The glide takes part.
    this->process(whole, expected);
    NDspAtoms::CAtomJfet<TypeParam> jfet(MODEL<TypeParam>, bypassedCircuit<TypeParam>(),
                                         split.size());
    jfet.setSourceResistance(OHM);
    for (std::size_t start = 0; start < SAMPLE_COUNT; start += SHORT_BLOCK) {
        const std::array channels{split[0].data() + start, split[1].data() + start};
        jfet.process(channels,
                     static_cast<std::uint32_t>(std::min(SHORT_BLOCK, SAMPLE_COUNT - start)));
    }
    EXPECT_EQ(split[0], expected);
    EXPECT_NE(split[1], expected);
}

TYPED_TEST(AtomJfet, StartsTheSameHoweverOftenItIsPrepared) {
    constexpr std::size_t SAMPLE_COUNT = 500;
    NDspAtoms::CAtomJfet<TypeParam> once(MODEL<TypeParam>, CIRCUIT<TypeParam>, 1);
    auto again = once;
    const auto expected = [&] {
        auto samples = this->sine(DEFAULT_AMPLITUDE_VOLT, SAMPLE_RATE_HZ, SAMPLE_COUNT);
        once.prepare(static_cast<TypeParam>(SAMPLE_RATE_HZ));
        this->process(once, samples);
        return samples;
    }();
    for (const double otherRateHz : {SAMPLE_RATE_HZ, 2.0 * SAMPLE_RATE_HZ}) {
        again.prepare(static_cast<TypeParam>(otherRateHz));
        again.prepare(static_cast<TypeParam>(SAMPLE_RATE_HZ));
        auto samples = this->sine(DEFAULT_AMPLITUDE_VOLT, SAMPLE_RATE_HZ, SAMPLE_COUNT);
        this->process(again, samples);
        EXPECT_EQ(samples, expected) << otherRateHz;
    }
}
