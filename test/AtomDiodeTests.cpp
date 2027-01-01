#include "DspAtoms/AtomDiode.h"

#include "ReferenceFile.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstddef>
#include <cstdint>
#include <gtest/gtest.h>
#include <limits>
#include <numbers>
#include <span>
#include <string>
#include <vector>

namespace {
constexpr double THERMAL_VOLTAGE = 1.380649e-23 * 293.15 / 1.602176634e-19;
/**
    How much two results may differ that should be the same. The compiler may round differently in
    code for several samples at once than in code for one.
*/
template <typename Scalar>
constexpr auto ROUNDING = Scalar{4} * std::numeric_limits<Scalar>::epsilon();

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

/** The input that gives this output, from the circuit: a resistor and both diodes. */
double inputFor(double output, double resistanceOhm) {
    constexpr auto MODEL = NDspAtoms::DIODE_1N4148;
    const auto current = MODEL.mSaturationCurrentA * 2.0 *
                         std::sinh(output / (MODEL.mEmissionCoefficient * THERMAL_VOLTAGE));
    return output + (resistanceOhm + MODEL.mSeriesResistanceOhm) * current;
}
} // namespace

TYPED_TEST(AtomDiode, SolvesTheCircuit) {
    // The formula has a small error where both diodes matter and the signal is not quiet.
    constexpr double TOLERANCE = 1e-5;
    for (const auto resistance : {0.0, 1.0, 1e3, 1e5, 1e6}) {
        auto diode = this->makeDiode({static_cast<TypeParam>(resistance), false});
        for (const auto expected : {1e-6, 0.01, 0.2, 0.5, 0.8, 1.2}) {
            const auto input = static_cast<TypeParam>(inputFor(expected, resistance));
            EXPECT_NEAR(this->clip(diode, input), expected, TOLERANCE) << resistance;
            EXPECT_NEAR(this->clip(diode, -input), -expected, TOLERANCE) << resistance;
        }
    }
}

TYPED_TEST(AtomDiode, FollowsTheCircuit) {
    constexpr double TOLERANCE_VOLT = 4e-4; // Reached at 10 megaohm. The others are far below.
    auto signals = readReferenceFile("Diode.csv");
    const auto inputs = signals.extract("input").mapped();
    ASSERT_FALSE(signals.empty());
    for (const auto& [label, expected] : signals) {
        const auto resistance = std::stod(label); // Ignores the unit.
        auto diode = this->makeDiode({static_cast<TypeParam>(resistance), false});
        ASSERT_EQ(expected.size(), inputs.size());
        for (std::size_t sample = 0; sample < inputs.size(); ++sample)
            EXPECT_NEAR(this->clip(diode, static_cast<TypeParam>(inputs[sample])), expected[sample],
                        TOLERANCE_VOLT)
                << label << ", " << inputs[sample] << " V";
    }
}

TYPED_TEST(AtomDiode, AntiAliasingAveragesTheCurveBetweenTwoSamples) {
    constexpr auto RESISTANCE = TypeParam{1000};
    constexpr double TOLERANCE_VOLT = 1e-5;
    constexpr int STEP_COUNT = 20000;
    NDspAtoms::CAtomDiode<TypeParam> averaging(NDspAtoms::DIODE_1N4148, 1);
    averaging.setSettings({RESISTANCE, false});
    averaging.reset();
    auto plain = this->makeDiode({RESISTANCE, false});
    auto previous = 0.0;
    // Small and large steps, across zero and on one side.
    for (const auto input : {0.001, 0.0011, 0.5, -0.7, -0.701, -30.0, 100.0, 99.9, 0.0}) {
        double sum = 0.0;
        for (int step = 0; step < STEP_COUNT; ++step)
            sum += static_cast<double>(this->clip(
                plain,
                static_cast<TypeParam>(previous + (input - previous) * (step + 0.5) / STEP_COUNT)));
        EXPECT_NEAR(this->clip(averaging, static_cast<TypeParam>(input)), sum / STEP_COUNT,
                    TOLERANCE_VOLT)
            << input;
        previous = input;
    }
}

TYPED_TEST(AtomDiode, AntiAliasingFollowsARampOfTheResistance) {
    constexpr double RATE_HZ = 48000.0, TONE_HZ = 220.0, DRIVEN_VOLT = 20.0;
    constexpr double TOLERANCE_VOLT = 1e-3;
    constexpr std::size_t FINE_STEPS = 64;
    constexpr auto LOW_OHM = TypeParam{14000}, HIGH_OHM = TypeParam{831000};
    const auto sampleCount = static_cast<std::size_t>(
        RATE_HZ * static_cast<double>(NDspAtoms::CAtomDiode<TypeParam>::DEFAULT_RAMP_SECONDS));
    // Without anti-aliasing at a much higher rate, the mean of the steps is the same average.
    const auto rampedTone = [&](std::size_t channelCount, std::size_t steps, double shift) {
        const auto rateHz = RATE_HZ * static_cast<double>(steps);
        NDspAtoms::CAtomDiode<TypeParam> diode(NDspAtoms::DIODE_1N4148, channelCount);
        diode.setSettings({LOW_OHM, false});
        diode.prepare(static_cast<TypeParam>(rateHz));
        diode.setSettings({HIGH_OHM, false});
        std::vector<TypeParam> samples(sampleCount * steps);
        for (std::size_t sample = 0; sample < samples.size(); ++sample)
            samples[sample] = static_cast<TypeParam>(
                DRIVEN_VOLT * std::sin(2.0 * std::numbers::pi * TONE_HZ *
                                       (static_cast<double>(sample) + shift) / rateHz));
        this->process(diode, samples);
        return samples;
    };
    const auto averaged = rampedTone(1, 1, 1.0); // The end of each step.
    const auto fine = rampedTone(0, FINE_STEPS, 0.5);
    for (std::size_t sample = 0; sample < sampleCount; ++sample) {
        double sum = 0.0;
        for (const auto value : std::span{fine}.subspan(sample * FINE_STEPS, FINE_STEPS))
            sum += static_cast<double>(value);
        ASSERT_NEAR(averaged[sample], sum / FINE_STEPS, TOLERANCE_VOLT) << sample;
    }
}

TYPED_TEST(AtomDiode, AntiAliasingTakesASuddenResistance) {
    constexpr auto PREVIOUS_VOLT = TypeParam{10}, NEXT_VOLT = static_cast<TypeParam>(10.2);
    constexpr auto HIGH_OHM = TypeParam{831000};
    NDspAtoms::CAtomDiode<TypeParam> diode(NDspAtoms::DIODE_1N4148, 1);
    diode.setRampSeconds(TypeParam{0});
    this->clip(diode, PREVIOUS_VOLT);
    diode.setSettings({HIGH_OHM, false});
    auto plain = this->makeDiode({HIGH_OHM, false});
    const auto lowest = this->clip(plain, PREVIOUS_VOLT);
    const auto highest = this->clip(plain, NEXT_VOLT);
    EXPECT_NEAR(this->clip(diode, NEXT_VOLT), (lowest + highest) / TypeParam{2}, 1e-4);
}

TYPED_TEST(AtomDiode, AntiAliasingKeepsQuietSignalsCleanWithLeakyDiodes) {
    // The saturation current gives volts across this resistance, far more than the signal.
    constexpr NDspAtoms::sDiodeModel LEAKY{.mSaturationCurrentA = 1e-6,
                                           .mEmissionCoefficient = 1.5};
    constexpr double RESISTANCE_OHM = 6.9e6, QUIET_VOLT = 0.03, TOLERANCE_VOLT = 1e-6;
    constexpr double PERIOD_SAMPLES = 192.0;
    NDspAtoms::CAtomDiode<TypeParam> diode(LEAKY, 1);
    diode.setSettings({static_cast<TypeParam>(RESISTANCE_OHM), false});
    diode.reset();
    // Both diodes together are a resistor for so quiet a signal.
    const auto gain = 1.0 / (1.0 + 2.0 * LEAKY.mSaturationCurrentA * RESISTANCE_OHM /
                                       (LEAKY.mEmissionCoefficient * THERMAL_VOLTAGE));
    auto previous = 0.0;
    for (int sample = 1; sample <= static_cast<int>(PERIOD_SAMPLES); ++sample) {
        const auto input = QUIET_VOLT * std::sin(2.0 * std::numbers::pi * sample / PERIOD_SAMPLES);
        ASSERT_NEAR(this->clip(diode, static_cast<TypeParam>(input)),
                    gain * (input + previous) / 2.0, TOLERANCE_VOLT)
            << sample;
        previous = input;
    }
}

TYPED_TEST(AtomDiode, AntiAliasingLowersWhatIsNoHarmonic) {
    // One second holds whole periods, so each bin is exact. The rate is that of 4x oversampling.
    constexpr double RATE_HZ = 192000.0, TONE_HZ = 4990.0, DRIVEN_VOLT = 1000.0;
    constexpr double ALIAS_HZ = 2.0 * RATE_HZ - 75.0 * TONE_HZ; // Of the 75th harmonic.
    constexpr double LEAST_GAIN = 10.0;                         // 20 dB.
    const auto levelWith = [&](std::size_t channelCount) {
        NDspAtoms::CAtomDiode<TypeParam> diode(NDspAtoms::DIODE_1N4148, channelCount);
        std::vector<TypeParam> samples(static_cast<std::size_t>(RATE_HZ));
        const auto phase = [&](double frequencyHz, std::size_t sample) {
            return 2.0 * std::numbers::pi * frequencyHz * static_cast<double>(sample) / RATE_HZ;
        };
        for (std::size_t sample = 0; sample < samples.size(); ++sample)
            samples[sample] =
                static_cast<TypeParam>(DRIVEN_VOLT * std::sin(phase(TONE_HZ, sample)));
        this->process(diode, samples);
        std::complex<double> sum;
        for (std::size_t sample = 0; sample < samples.size(); ++sample)
            sum += static_cast<double>(samples[sample]) * std::polar(1.0, phase(ALIAS_HZ, sample));
        return std::abs(sum);
    };
    EXPECT_GT(levelWith(0), LEAST_GAIN * levelWith(1));
}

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
        EXPECT_NEAR(sample, target, ROUNDING<TypeParam>);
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
    for (std::size_t channel = 0; channel < CHANNEL_COUNT; ++channel)
        for (std::size_t sample = 0; sample < SAMPLE_COUNT; ++sample)
            ASSERT_NEAR(whole[channel][sample], split[channel][sample], ROUNDING<TypeParam>)
                << sample;
}
