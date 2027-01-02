#include "DspAtoms/AtomOpAmpStage.h"

#include "ReferenceFile.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <gtest/gtest.h>
#include <numbers>
#include <optional>
#include <span>
#include <string>
#include <vector>

namespace {
// The values of scripts/circuits/opamp.cir.
template <typename Scalar>
constexpr NDspAtoms::sOpAmpLeg<Scalar> LEG{.mResistanceOhm = Scalar{4700},
                                           .mCapacitanceF = static_cast<Scalar>(47e-9)};
constexpr NDspAtoms::sDiodeModel DIODES{.mSaturationCurrentA = 4.352e-9,
                                        .mEmissionCoefficient = 1.906};
constexpr double LINEAR_FEEDBACK_OHM = 47e3;
constexpr double AMPLITUDE_VOLT = 0.3;

template <typename Scalar> class AtomOpAmpStage : public testing::Test {
  protected:
    using tStage = NDspAtoms::CAtomOpAmpStage<Scalar>;

    static void process(tStage& stage, std::span<Scalar> samples) {
        const std::array channels{samples.data()};
        stage.process(channels, static_cast<std::uint32_t>(samples.size()));
    }

    static std::vector<Scalar> sine(double sampleRateHz, std::size_t count, double shift = 0.0) {
        constexpr double FREQUENCY_HZ = 1000.0;
        std::vector<Scalar> samples;
        samples.reserve(count);
        for (std::size_t sample = 0; sample < count; ++sample)
            samples.push_back(static_cast<Scalar>(
                AMPLITUDE_VOLT * std::sin(2.0 * std::numbers::pi * FREQUENCY_HZ *
                                          (static_cast<double>(sample) + shift) / sampleRateHz)));
        return samples;
    }
};
using tScalars = testing::Types<float, double>;
TYPED_TEST_SUITE(AtomOpAmpStage, tScalars);
} // namespace

TYPED_TEST(AtomOpAmpStage, FollowsTheCircuit) {
    // So high that the anti-aliasing has little to average, even in the steepest parts.
    constexpr double RATE_HZ = 3.2e6;
    constexpr std::size_t REFERENCE_STEP = 32; // One value every 10 us.
    constexpr double TOLERANCE_VOLT = 1e-3;
    auto signals = readReferenceFile("OpAmpStage.csv");
    const auto count = signals.extract("time").mapped().size();
    ASSERT_EQ(signals.size(), 4U);
    for (const auto& [name, expected] : signals) {
        ASSERT_EQ(expected.size(), count);
        const auto linear = name == "linear";
        NDspAtoms::CAtomOpAmpStage<TypeParam> stage(
            LEG<TypeParam>, linear ? std::nullopt : std::optional{DIODES}, 1);
        stage.prepare(static_cast<TypeParam>(RATE_HZ));
        stage.setFeedbackResistance(
            static_cast<TypeParam>(linear ? LINEAR_FEEDBACK_OHM : std::stod(name)));
        stage.reset();
        // Early by the delay of the diodes.
        auto samples = this->sine(RATE_HZ, REFERENCE_STEP * count, linear ? 0.0 : 0.5);
        this->process(stage, samples);
        double largest = 0.0;
        // The shifted sine does not start at zero as the circuit does.
        for (std::size_t index = 1; index < count; ++index)
            largest =
                std::max(largest, std::abs(samples[REFERENCE_STEP * index] - expected[index]));
        EXPECT_LT(largest, TOLERANCE_VOLT) << name;
        this->RecordProperty(name.substr(0, name.find(' ')), std::to_string(largest));
    }
}

TYPED_TEST(AtomOpAmpStage, GlidesToANewResistance) {
    constexpr double RATE_HZ = 192e3;
    constexpr std::size_t SAMPLE_COUNT = 9600;
    constexpr double LARGEST_STEP_RATIO = 1.5;
    constexpr auto LOW_OHM = TypeParam{1000}, HIGH_OHM = TypeParam{500000};
    for (const auto& diodes : {std::optional<NDspAtoms::sDiodeModel>{}, std::optional{DIODES}}) {
        NDspAtoms::CAtomOpAmpStage<TypeParam> stage(LEG<TypeParam>, diodes, 1);
        stage.prepare(static_cast<TypeParam>(RATE_HZ));
        const auto largestStep = [&] {
            auto samples = this->sine(RATE_HZ, SAMPLE_COUNT);
            this->process(stage, samples);
            double largest = 0.0;
            // The start of the tone has a step of its own.
            for (std::size_t sample = 1; sample < SAMPLE_COUNT; ++sample)
                largest = std::max(
                    largest, std::abs(static_cast<double>(samples[sample] - samples[sample - 1])));
            return largest;
        };
        stage.setFeedbackResistance(LOW_OHM);
        stage.reset();
        largestStep();
        stage.setFeedbackResistance(HIGH_OHM);
        const auto gliding = largestStep();
        const auto steady = largestStep();
        EXPECT_LT(gliding, LARGEST_STEP_RATIO * steady);
    }
}

TYPED_TEST(AtomOpAmpStage, GlideIsNeverLouderThanItsEnds) {
    constexpr double RATE_HZ = 192e3;
    constexpr std::size_t GLIDE_SAMPLES = 3840;
    constexpr double LARGEST_RATIO = 1.01;
    constexpr auto LOW_OHM = TypeParam{14000}, HIGH_OHM = TypeParam{831000};
    NDspAtoms::CAtomOpAmpStage<TypeParam> stage(LEG<TypeParam>, DIODES, 1);
    stage.prepare(static_cast<TypeParam>(RATE_HZ));
    const auto peak = [&] {
        auto samples = this->sine(RATE_HZ, GLIDE_SAMPLES);
        this->process(stage, samples);
        const auto [lowest, highest] = std::ranges::minmax(samples);
        return static_cast<double>(std::max(-lowest, highest));
    };
    stage.setFeedbackResistance(LOW_OHM);
    stage.reset();
    peak();
    stage.setFeedbackResistance(HIGH_OHM);
    const auto gliding = peak();
    EXPECT_LT(gliding, LARGEST_RATIO * peak());
}

TYPED_TEST(AtomOpAmpStage, OnlyDiodesLimitTheResistance) {
    constexpr double RATE_HZ = 192e3;
    constexpr std::size_t SAMPLE_COUNT = 384;
    constexpr auto LIMIT_OHM = NDspAtoms::CAtomDiode<TypeParam>::MAX_RESISTANCE_OHM;
    for (const auto& diodes : {std::optional<NDspAtoms::sDiodeModel>{}, std::optional{DIODES}}) {
        const auto processAt = [&](TypeParam ohm) {
            NDspAtoms::CAtomOpAmpStage<TypeParam> stage(LEG<TypeParam>, diodes, 1);
            stage.prepare(static_cast<TypeParam>(RATE_HZ));
            stage.setFeedbackResistance(ohm);
            stage.reset();
            auto samples = this->sine(RATE_HZ, SAMPLE_COUNT);
            this->process(stage, samples);
            return samples;
        };
        const auto isLimited = processAt(TypeParam{2} * LIMIT_OHM) == processAt(LIMIT_OHM);
        EXPECT_EQ(isLimited, diodes.has_value());
    }
}

TYPED_TEST(AtomOpAmpStage, BlockLengthAndChannelsDoNotChangeTheSound) {
    constexpr double RATE_HZ = 96e3;
    constexpr std::size_t SAMPLE_COUNT = 5000, SHORT_BLOCK = 37;
    constexpr auto OHM = TypeParam{100000};
    auto expected = this->sine(RATE_HZ, SAMPLE_COUNT);
    std::array split{std::vector<TypeParam>(SAMPLE_COUNT), expected};
    NDspAtoms::CAtomOpAmpStage<TypeParam> whole(LEG<TypeParam>, DIODES, 1);
    whole.setFeedbackResistance(OHM); // The glide takes part.
    this->process(whole, expected);
    NDspAtoms::CAtomOpAmpStage<TypeParam> stage(LEG<TypeParam>, DIODES, split.size());
    stage.setFeedbackResistance(OHM);
    for (std::size_t start = 0; start < SAMPLE_COUNT; start += SHORT_BLOCK) {
        const std::array channels{split[0].data() + start, split[1].data() + start};
        stage.process(channels,
                      static_cast<std::uint32_t>(std::min(SHORT_BLOCK, SAMPLE_COUNT - start)));
    }
    for (std::size_t sample = 0; sample < SAMPLE_COUNT; ++sample) {
        ASSERT_NEAR(split[0][sample], 0.0, 1e-6);
        ASSERT_NEAR(split[1][sample], expected[sample], 1e-6);
    }
}
