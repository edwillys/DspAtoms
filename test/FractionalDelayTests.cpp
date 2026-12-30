#include "DspAtoms/FractionalDelay.h"

#include <cmath>
#include <cstddef>
#include <gtest/gtest.h>
#include <numbers>
#include <span>
#include <vector>

namespace {
constexpr double CYCLES_PER_SAMPLE = 0.1; // 20 kHz at 200 kHz.
constexpr std::size_t SETTLED = 200, SAMPLE_COUNT = 400;

std::vector<double> makeTone(double delaySamples) {
    std::vector<double> tone(SAMPLE_COUNT);
    for (std::size_t sample = 0; sample < tone.size(); ++sample)
        tone[sample] = std::sin(2 * std::numbers::pi * CYCLES_PER_SAMPLE *
                                (static_cast<double>(sample) - delaySamples));
    return tone;
}
} // namespace

// NOLINTNEXTLINE(readability-function-cognitive-complexity) - Assert macros add hidden branches.
TEST(FractionalDelay, DelaysATonePreciselyByWholeAndFractionalSamples) {
    constexpr double TOLERANCE = 0.0015;
    for (const auto delaySamples : {2.0, 4.25, 5.5, 60.9}) {
        NDspAtoms::CFractionalDelay<double> delay;
        auto samples = makeTone(0);
        const auto expected = makeTone(delaySamples);
        delay.process(samples, delaySamples);
        for (std::size_t sample = SETTLED; sample < samples.size(); ++sample)
            EXPECT_NEAR(samples[sample], expected[sample], TOLERANCE) << delaySamples;
    }
}

// NOLINTNEXTLINE(readability-function-cognitive-complexity) - Assert macros add hidden branches.
TEST(FractionalDelay, MovesToANewDelayWithoutAStep) {
    constexpr double FIRST_DELAY = 4, SECOND_DELAY = 5, MAXIMUM_STEP = 0.65, TOLERANCE = 0.0015;
    NDspAtoms::CFractionalDelay<double> delay;
    auto samples = makeTone(0);
    const std::span<double> all(samples);
    delay.process(all.first(SETTLED), FIRST_DELAY);
    delay.process(all.subspan(SETTLED, SETTLED / 2), SECOND_DELAY);
    delay.process(all.last(SETTLED / 2), SECOND_DELAY);
    for (std::size_t sample = SETTLED / 2; sample < samples.size(); ++sample)
        EXPECT_LT(std::abs(samples[sample] - samples[sample - 1]), MAXIMUM_STEP);
    EXPECT_NEAR(samples.back(), makeTone(SECOND_DELAY).back(), TOLERANCE);
}
