#include "DspAtoms/AtomDiode.h"

#include "ReferenceFile.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <gtest/gtest.h>
#include <limits>
#include <span>
#include <string>
#include <vector>

namespace {
constexpr double THERMAL_VOLTAGE = 1.380649e-23 * 293.15 / 1.602176634e-19;

template <typename Scalar> class AtomDiode : public testing::Test {
  protected:
    using tDiode = NDspAtoms::CAtomDiode<Scalar>;

    static tDiode makeDiode(const NDspAtoms::sDiodeSettings<Scalar>& settings) {
        constexpr auto SAMPLE_RATE = Scalar{48000};
        tDiode diode;
        diode.setSettings(settings);
        diode.prepare(SAMPLE_RATE); // Ends the ramp.
        return diode;
    }

    static void process(tDiode& diode, std::span<Scalar> samples) {
        const std::array channels{samples.data()};
        diode.process(channels, static_cast<std::uint32_t>(samples.size()));
    }

    static Scalar clip(tDiode& diode, Scalar input) {
        std::array samples{input};
        process(diode, samples);
        return samples[0];
    }
};
using tScalars = testing::Types<float, double>;
TYPED_TEST_SUITE(AtomDiode, tScalars);

/** The input that gives this output, from the circuit: resistor plus diode. */
double inputFor(double output, double resistanceOhm) {
    constexpr auto MODEL = NDspAtoms::DIODE_1N4148;
    const auto current = MODEL.mSaturationCurrentA *
                         std::expm1(output / (MODEL.mEmissionCoefficient * THERMAL_VOLTAGE));
    return output + (resistanceOhm + MODEL.mSeriesResistanceOhm) * current;
}
} // namespace

// NOLINTNEXTLINE(readability-function-cognitive-complexity) - Assert macros add hidden branches.
TYPED_TEST(AtomDiode, SolvesTheCircuit) {
    const auto tolerance = 40.0 * std::numeric_limits<TypeParam>::epsilon();
    for (const auto resistance : {0.0, 1.0, 1e3, 1e5, 1e7}) {
        auto diode = this->makeDiode({static_cast<TypeParam>(resistance), false});
        for (const auto expected : {1e-6, 0.01, 0.2, 0.5, 0.8, 1.2}) {
            const auto input = static_cast<TypeParam>(inputFor(expected, resistance));
            EXPECT_NEAR(this->clip(diode, input), expected, tolerance) << resistance;
            EXPECT_NEAR(this->clip(diode, -input), -expected, tolerance) << resistance;
        }
    }
}

// NOLINTNEXTLINE(readability-function-cognitive-complexity) - Assert macros add hidden branches.
TYPED_TEST(AtomDiode, StaysNearTheCircuitWithBothDiodes) {
    constexpr auto MODEL = NDspAtoms::DIODE_1N4148;
    constexpr double TOLERANCE = 5e-6; // The accuracy of the simulation.
    auto signals = readReferenceFile("Diode.csv");
    const auto inputs = signals.extract("input").mapped();
    ASSERT_FALSE(signals.empty());
    for (const auto& [label, expected] : signals) {
        const auto resistance = std::stod(label); // Ignores the unit.
        // The atom leaves out the current of the other diode, which is at most this one.
        const auto leakageVolt =
            MODEL.mSaturationCurrentA * (resistance + MODEL.mSeriesResistanceOhm);
        auto diode = this->makeDiode({static_cast<TypeParam>(resistance), false});
        ASSERT_EQ(expected.size(), inputs.size());
        for (std::size_t sample = 0; sample < inputs.size(); ++sample) {
            const auto output = this->clip(diode, static_cast<TypeParam>(inputs[sample]));
            const auto excess = output - expected[sample];
            EXPECT_GE(excess, -TOLERANCE) << label << ", " << inputs[sample] << " V";
            EXPECT_LE(excess, leakageVolt + TOLERANCE) << label << ", " << inputs[sample] << " V";
        }
    }
}

// NOLINTNEXTLINE(readability-function-cognitive-complexity) - Assert macros add hidden branches.
TYPED_TEST(AtomDiode, StaysFiniteAndOrderedAtEveryLevel) {
    for (const auto resistance : {0.0, 1e7}) {
        auto diode = this->makeDiode({static_cast<TypeParam>(resistance), false});
        EXPECT_NEAR(this->clip(diode, TypeParam{0}), 0.0,
                    std::numeric_limits<TypeParam>::epsilon());
        auto previous = TypeParam{0};
        for (const auto input : {1e-3, 1.0, 1e3, 1e6, 1e12, 1e20, 1e30}) {
            const auto output = this->clip(diode, static_cast<TypeParam>(input));
            EXPECT_TRUE(std::isfinite(output)) << input;
            EXPECT_GT(output, previous) << input;
            previous = output;
        }
    }
}

TYPED_TEST(AtomDiode, NormalizationKeepsFullScale) {
    for (const auto resistance : {0.0, 1e4, 1e7}) {
        auto diode = this->makeDiode({static_cast<TypeParam>(resistance), true});
        EXPECT_NEAR(this->clip(diode, TypeParam{1}), 1.0,
                    2.0 * std::numeric_limits<TypeParam>::epsilon());
    }
}

// NOLINTNEXTLINE(readability-function-cognitive-complexity) - Assert macros add hidden branches.
TYPED_TEST(AtomDiode, RampLastsAsLongAsSetAndEndsExactly) {
    constexpr std::size_t RAMP_SAMPLES = 960; // 10 ms at 96 kHz.
    constexpr auto INPUT = TypeParam{0.5}, SAMPLE_RATE = TypeParam{96000};
    constexpr auto RAMP_SECONDS = TypeParam{0.01};
    const NDspAtoms::sDiodeSettings<TypeParam> settings{TypeParam{1e6}, true};
    auto finished = this->makeDiode(settings);
    const auto target = this->clip(finished, INPUT);

    NDspAtoms::CAtomDiode<TypeParam> diode;
    diode.prepare(SAMPLE_RATE);
    diode.setRampSeconds(RAMP_SECONDS);
    const auto start = this->clip(diode, INPUT);
    diode.setSettings(settings);
    std::vector<TypeParam> samples(2 * RAMP_SAMPLES, INPUT);
    this->process(diode, samples);

    constexpr double MAXIMUM_STEP = 0.005;
    auto previous = start;
    for (const auto sample : samples) {
        EXPECT_LT(std::abs(sample - previous), MAXIMUM_STEP);
        previous = sample;
    }
    const auto ramp = std::span{samples}.first(RAMP_SAMPLES - 1);
    const auto rest = std::span{samples}.subspan(RAMP_SAMPLES - 1);
    EXPECT_GT(std::abs(ramp.back() - target), 1e-5);
    for (const auto sample : rest)
        EXPECT_EQ(sample, target);
}

TYPED_TEST(AtomDiode, SilenceStaysSilentDuringARamp) {
    constexpr auto HIGHEST_RESISTANCE = TypeParam{1e7};
    constexpr std::size_t SAMPLE_COUNT = 2000;
    auto diode = this->makeDiode({TypeParam{0}, false});
    diode.setSettings({HIGHEST_RESISTANCE, true});
    std::vector<TypeParam> samples(SAMPLE_COUNT);
    this->process(diode, samples);
    for (const auto sample : samples)
        ASSERT_NEAR(sample, 0.0, std::numeric_limits<TypeParam>::epsilon());
}

TYPED_TEST(AtomDiode, BlockLengthAndChannelsDoNotChangeTheSound) {
    constexpr std::size_t SAMPLE_COUNT = 3000, CHANNEL_COUNT = 3, SHORT_BLOCK = 37;
    constexpr double RADIANS_PER_SAMPLE = 0.01;
    constexpr auto RESISTANCE = TypeParam{1e5};
    std::array<std::vector<TypeParam>, CHANNEL_COUNT> whole;
    for (std::size_t channel = 0; channel < CHANNEL_COUNT; ++channel)
        for (std::size_t sample = 0; sample < SAMPLE_COUNT; ++sample)
            whole[channel].push_back(static_cast<TypeParam>(
                std::sin(RADIANS_PER_SAMPLE * static_cast<double>((channel + 1) * sample))));
    auto split = whole;
    const auto render = [](auto& audio, std::size_t blockSize) {
        NDspAtoms::CAtomDiode<TypeParam> diode;
        diode.setSettings({RESISTANCE, true});
        for (std::size_t start = 0; start < SAMPLE_COUNT; start += blockSize) {
            std::array<TypeParam*, CHANNEL_COUNT> channels{};
            std::ranges::transform(audio, channels.begin(),
                                   [start](auto& samples) { return samples.data() + start; });
            diode.process(channels,
                          static_cast<std::uint32_t>(std::min(blockSize, SAMPLE_COUNT - start)));
        }
    };
    render(whole, SAMPLE_COUNT);
    render(split, SHORT_BLOCK);
    EXPECT_EQ(whole, split);
}
