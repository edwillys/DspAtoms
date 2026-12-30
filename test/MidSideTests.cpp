#include "DspAtoms/MidSide.h"

#include <array>
#include <gtest/gtest.h>
#include <span>

TEST(MidSide, BlockRoundTripPreservesStereoChannels) {
    constexpr double HALF_AMPLITUDE = 0.5;
    std::array left{1.0, -HALF_AMPLITUDE, 0.0};
    std::array right{0.0, HALF_AMPLITUDE, -1.0};
    const auto originalLeft = left;
    const auto originalRight = right;
    NDspAtoms::encodeMidSide(std::span<double>{left}, std::span<double>{right});
    EXPECT_EQ(left, (std::array{HALF_AMPLITUDE, 0.0, -HALF_AMPLITUDE}));
    EXPECT_EQ(right, (std::array{HALF_AMPLITUDE, -HALF_AMPLITUDE, HALF_AMPLITUDE}));
    NDspAtoms::decodeMidSide(std::span<double>{left}, std::span<double>{right});
    EXPECT_EQ(left, originalLeft);
    EXPECT_EQ(right, originalRight);
}
