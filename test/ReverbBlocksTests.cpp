/** The blocks of reverbs: delay with taps, allpass, damping filter, and modulators. */

#include "DspAtoms/DampingFilter.h"
#include "DspAtoms/DelayAllpass.h"
#include "DspAtoms/MultiTapDelay.h"
#include "DspAtoms/SlowModulator.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <gtest/gtest.h>
#include <limits>
#include <numbers>
#include <span>
#include <vector>

namespace {
constexpr std::size_t BLOCK = 16;
constexpr double TURN = 2.0 * std::numbers::pi;

template <typename Scalar> class ReverbBlocks : public testing::Test {
  protected:
    static constexpr double TOLERANCE = 20.0 * std::numeric_limits<Scalar>::epsilon();

    /** Calls the function with each block of a signal. */
    template <typename Function>
    static void inBlocks(std::vector<Scalar>& signal, std::size_t length, Function&& function) {
        for (std::size_t start = 0; start < signal.size(); start += length)
            function(std::span{signal}.subspan(start, std::min(length, signal.size() - start)));
    }

    static double energy(std::span<const Scalar> signal) {
        double sum = 0.0;
        for (const auto sample : signal)
            sum += static_cast<double>(sample) * static_cast<double>(sample);
        return sum;
    }
};
using tScalars = testing::Types<float, double>;
TYPED_TEST_SUITE(ReverbBlocks, tScalars);
} // namespace

TYPED_TEST(ReverbBlocks, DelayReadsManyPlacesBeforeItIsWritten) {
    constexpr std::uint32_t LONGEST = 100;
    NDspAtoms::CMultiTapDelay<TypeParam> line;
    line.prepare(LONGEST);
    std::vector<TypeParam> input(1000);
    for (std::size_t sample = 0; sample < input.size(); ++sample)
        input[sample] = static_cast<TypeParam>(sample + 1);
    for (std::size_t start = 0; start + BLOCK <= input.size(); start += BLOCK) {
        for (const auto delay : {std::uint32_t{BLOCK}, std::uint32_t{37}, LONGEST}) {
            std::vector<TypeParam> output(BLOCK);
            line.read(delay, output);
            for (std::size_t sample = 0; sample < BLOCK; ++sample)
                ASSERT_EQ(output[sample],
                          start + sample < delay ? TypeParam{0} : input[start + sample - delay]);
            constexpr auto GAIN = TypeParam{-2};
            auto sum = output;
            line.readAdding(delay, GAIN, sum);
            for (std::size_t sample = 0; sample < BLOCK; ++sample)
                ASSERT_EQ(sum[sample], output[sample] + GAIN * output[sample]);
        }
        line.write(std::span<const TypeParam>{input}.subspan(start, BLOCK));
    }
}

TYPED_TEST(ReverbBlocks, MovingDelayReadsBetweenTheSamples) {
    constexpr double CYCLES = 0.02, TOLERANCE = 2e-5;
    constexpr std::uint32_t LONGEST = 40;
    NDspAtoms::CMultiTapDelay<TypeParam> line;
    line.prepare(LONGEST);
    const auto wave = [](double time) { return std::sin(TURN * CYCLES * time); };
    for (std::size_t start = 0; start < 50 * BLOCK; start += BLOCK) {
        std::vector<TypeParam> delays(BLOCK), output(BLOCK), input(BLOCK);
        for (std::size_t sample = 0; sample < BLOCK; ++sample) {
            // Reaches both limits.
            delays[sample] =
                static_cast<TypeParam>(BLOCK + 1 +
                                       (LONGEST - BLOCK - 1) * static_cast<double>(sample) /
                                           static_cast<double>(BLOCK - 1));
            input[sample] = static_cast<TypeParam>(wave(static_cast<double>(start + sample)));
        }
        line.readMoving(delays, output);
        for (std::size_t sample = 0; start > LONGEST + BLOCK && sample < BLOCK; ++sample)
            ASSERT_NEAR(output[sample], wave(static_cast<double>(start + sample) - delays[sample]),
                        TOLERANCE);
        line.write(input);
    }
}

TYPED_TEST(ReverbBlocks, AllpassKeepsTheEnergyOfAnImpulseForEveryBlockLength) {
    constexpr std::uint32_t DELAY = 31, INNER_DELAY = 20;
    constexpr auto GAIN = static_cast<TypeParam>(0.6);
    // The rounding errors of a long answer add up.
    constexpr double ENERGY_TOLERANCE = 1000.0 * std::numeric_limits<TypeParam>::epsilon();
    std::vector<std::vector<TypeParam>> outputs;
    for (const std::size_t length : {std::size_t{1}, std::size_t{7}, std::size_t{INNER_DELAY}}) {
        NDspAtoms::CDelayAllpass<TypeParam> plain, outer, inner;
        plain.prepare(DELAY);
        outer.prepare(DELAY);
        inner.prepare(INNER_DELAY);
        plain.setGain(GAIN);
        outer.setGain(GAIN);
        inner.setGain(-GAIN);
        std::vector<TypeParam> single(3000), nested(3000);
        single[0] = nested[0] = TypeParam{1};
        this->inBlocks(single, length, [&](auto block) { plain.process(block); });
        this->inBlocks(nested, length, [&](auto block) {
            outer.process(block, [&](auto delayed) { inner.process(delayed); });
        });
        EXPECT_EQ(single[0], GAIN);
        EXPECT_NEAR(single[DELAY], 1.0 - GAIN * GAIN, this->TOLERANCE);
        EXPECT_NEAR(this->energy(single), 1.0, ENERGY_TOLERANCE);
        EXPECT_NEAR(this->energy(nested), 1.0, ENERGY_TOLERANCE);
        EXPECT_NE(single, nested);
        outputs.push_back(nested);
    }
    EXPECT_EQ(outputs[0], outputs[1]);
    EXPECT_EQ(outputs[0], outputs[2]);
}

TYPED_TEST(ReverbBlocks, MovingAllpassAtRestEqualsThePlainOne) {
    constexpr std::uint32_t DELAY = 40, OFFSET = 5;
    NDspAtoms::CDelayAllpass<TypeParam> plain, longer, moving;
    for (auto* allpass : {&plain, &longer, &moving})
        allpass->setGain(static_cast<TypeParam>(-0.7));
    plain.prepare(DELAY);
    longer.prepare(DELAY + OFFSET);
    moving.prepare(DELAY, OFFSET);
    for (const auto offset : {std::uint32_t{0}, OFFSET}) {
        auto& expected = offset == 0 ? plain : longer;
        moving.reset();
        std::vector<TypeParam> first(500), second(500);
        first[0] = second[0] = TypeParam{1};
        const std::vector<TypeParam> offsets(BLOCK, static_cast<TypeParam>(offset));
        this->inBlocks(first, BLOCK, [&](auto block) { expected.process(block); });
        this->inBlocks(second, BLOCK, [&](auto block) {
            moving.processMoving(block, std::span{offsets}.first(block.size()));
        });
        for (std::size_t sample = 0; sample < first.size(); ++sample)
            ASSERT_NEAR(first[sample], second[sample], this->TOLERANCE);
    }
}

TYPED_TEST(ReverbBlocks, DampingHasTheGainsItIsDesignedFor) {
    constexpr double HIGH_GAIN = 0.3;
    for (const bool high : {false, true}) {
        NDspAtoms::CDampingFilter<TypeParam> filter;
        filter.setPole(NDspAtoms::dampingPole(static_cast<TypeParam>(HIGH_GAIN)));
        std::vector<TypeParam> signal(200, TypeParam{1});
        for (std::size_t sample = 1; high && sample < signal.size(); sample += 2)
            signal[sample] = TypeParam{-1};
        filter.process(signal);
        EXPECT_NEAR(std::fabs(signal.back()), high ? HIGH_GAIN : 1.0, this->TOLERANCE);
    }
}

TYPED_TEST(ReverbBlocks, SineModulatorKeepsItsFrequencyAndSize) {
    constexpr double RATE_HZ = 8000.0, FREQUENCY_HZ = 0.8, PHASE = 0.25, SECONDS = 60.0;
    // The step is stored in the format of the samples, so the phase drifts a little.
    constexpr double DRIFT = 400000.0 * std::numeric_limits<TypeParam>::epsilon();
    NDspAtoms::CSineModulator<TypeParam> modulator;
    modulator.prepare(static_cast<TypeParam>(RATE_HZ), static_cast<TypeParam>(FREQUENCY_HZ),
                      static_cast<TypeParam>(PHASE));
    std::vector<TypeParam> values(static_cast<std::size_t>(RATE_HZ * SECONDS));
    this->inBlocks(values, BLOCK, [&](auto block) { modulator.process(block); });
    for (std::size_t sample = 0; sample < values.size(); ++sample) {
        const auto time = static_cast<double>(sample) / RATE_HZ;
        ASSERT_NEAR(values[sample], std::sin(TURN * (FREQUENCY_HZ * time + PHASE)), DRIFT + 1e-9);
    }
}

TYPED_TEST(ReverbBlocks, SineModulatorAlsoGivesTheSineAQuarterAhead) {
    constexpr double RATE_HZ = 8000.0, FREQUENCY_HZ = 0.8, PHASE = 0.1;
    constexpr double DRIFT = 5000.0 * std::numeric_limits<TypeParam>::epsilon();
    std::array<NDspAtoms::CSineModulator<TypeParam>, 2> modulators;
    for (auto& modulator : modulators)
        modulator.prepare(static_cast<TypeParam>(RATE_HZ), static_cast<TypeParam>(FREQUENCY_HZ),
                          static_cast<TypeParam>(PHASE));
    std::vector<TypeParam> values(4000), both(4000), ahead(BLOCK);
    this->inBlocks(values, BLOCK, [&](auto block) { modulators[0].process(block); });
    std::size_t start = 0;
    this->inBlocks(both, BLOCK, [&](auto block) {
        modulators[1].process(block, std::span{ahead}.first(block.size()));
        for (std::size_t sample = 0; sample < block.size(); ++sample) {
            const auto time = static_cast<double>(start + sample) / RATE_HZ;
            ASSERT_NEAR(ahead[sample], std::cos(TURN * (FREQUENCY_HZ * time + PHASE)), DRIFT);
        }
        start += block.size();
    });
    EXPECT_EQ(values, both);
}

TYPED_TEST(ReverbBlocks, RandomModulatorIsSmoothAndRepeatable) {
    constexpr std::size_t GLIDE = 100, COUNT = 20000;
    NDspAtoms::CRandomModulator<TypeParam> whole, split, other;
    whole.prepare(TypeParam{GLIDE}, TypeParam{1}, 1);
    split.prepare(TypeParam{GLIDE}, TypeParam{1}, 1);
    other.prepare(TypeParam{GLIDE}, TypeParam{1}, 2);
    std::vector<TypeParam> values(COUNT), inBlocks(COUNT), others(COUNT);
    whole.process(values);
    other.process(others);
    this->inBlocks(inBlocks, 7, [&](auto block) { split.process(block); });
    EXPECT_EQ(values, inBlocks);
    EXPECT_NE(values, others);
    EXPECT_EQ(values[0], TypeParam{0});
    const auto [lowest, highest] = std::ranges::minmax(values);
    EXPECT_GE(lowest, TypeParam{-1});
    EXPECT_LE(highest, TypeParam{1});
    EXPECT_GT(highest - lowest, 1.5);
    // The steepest part of the longest glide.
    constexpr double STEEPEST = 2.0 * 1.5 / GLIDE;
    for (std::size_t sample = 1; sample < COUNT; ++sample)
        ASSERT_LE(std::fabs(values[sample] - values[sample - 1]), STEEPEST);
}
