#include "DspAtoms/RingBuffer.h"

#include <array>
#include <cstddef>
#include <gtest/gtest.h>
#include <numeric>
#include <span>

TEST(RingBuffer, ReturnsDelayedBlocksAcrossTheWrap) {
    constexpr std::size_t CAPACITY = 7, BLOCK = 3, DELAY = 4, SAMPLES = 27;
    std::array<float, SAMPLES> input{};
    std::iota(input.begin(), input.end(), 1.0f);
    std::array<double, SAMPLES> expected{};
    std::iota(expected.begin() + DELAY, expected.end(), 1.0);

    std::array<double, CAPACITY> ring{};
    std::array<double, SAMPLES> delayed{};
    std::size_t write = 0;
    auto read = CAPACITY - DELAY;
    for (std::size_t start = 0; start < SAMPLES; start += BLOCK) {
        write = NDspAtoms::writeRing(std::span<double>{ring}, write,
                                     std::span<const float>{input}.subspan(start, BLOCK));
        NDspAtoms::readRing(std::span<const double>{ring}, read,
                            std::span<double>{delayed}.subspan(start, BLOCK));
        read = write >= DELAY ? write - DELAY : write + CAPACITY - DELAY;
    }
    EXPECT_EQ(delayed, expected);
}
