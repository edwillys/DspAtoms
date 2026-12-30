#include "DspAtoms/PartitionedConvolver.h"

#include <algorithm>
#include <array>
#include <complex>
#include <cstddef>
#include <gtest/gtest.h>
#include <span>
#include <vector>

namespace {
constexpr std::size_t BLOCK_SIZE = 64;
constexpr std::size_t PARTITION_COUNT = 5;
constexpr std::size_t BLOCK_COUNT = 12;
constexpr std::size_t SAMPLE_COUNT = BLOCK_COUNT * BLOCK_SIZE;
constexpr double MAXIMUM_ERROR = 1.0e-12;
constexpr double DECAY = 0.97;

std::vector<double> makeSignal(std::size_t length, double step) {
    // A cheap, repeatable signal without any symmetry.
    std::vector<double> signal(length);
    auto phase = 0.0;
    for (auto& sample : signal) {
        phase += step;
        phase -= phase > 1.0 ? 2.0 : 0.0;
        sample = phase;
    }
    return signal;
}

std::vector<double> convolve(const std::vector<double>& input, const std::vector<double>& taps) {
    std::vector<double> output(input.size());
    for (std::size_t sample = 0; sample < input.size(); ++sample)
        for (std::size_t tap = 0; tap <= std::min(sample, taps.size() - 1); ++tap)
            output[sample] += taps[tap] * input[sample - tap];
    return output;
}
} // namespace

TEST(PartitionedConvolver, MatchesDirectConvolutionAfterAReset) {
    constexpr std::size_t HISTORY_PARTITIONS = PARTITION_COUNT + 2;
    constexpr double INPUT_STEP = 0.37;
    constexpr double TAP_STEP = 0.61;
    auto taps = makeSignal(PARTITION_COUNT * BLOCK_SIZE, TAP_STEP);
    auto level = 1.0;
    for (auto& tap : taps)
        tap *= level *= DECAY;
    const auto input = makeSignal(SAMPLE_COUNT, INPUT_STEP);
    const auto expected = convolve(input, taps);

    std::vector<std::complex<double>> kernel(PARTITION_COUNT * (BLOCK_SIZE + 1));
    NDspAtoms::CKernelPartitioner<double>(BLOCK_SIZE).transform(taps, kernel);
    NDspAtoms::CPartitionedConvolver<double> convolver(BLOCK_SIZE, HISTORY_PARTITIONS, 2);
    for (std::size_t pass = 0; pass < 2; ++pass) {
        SCOPED_TRACE(pass);
        convolver.reset();
        std::array<double, BLOCK_SIZE> output{};
        for (std::size_t block = 0; block < BLOCK_COUNT; ++block) {
            const auto start = block * BLOCK_SIZE;
            convolver.beginBlock();
            convolver.push(1, std::span{input}.subspan(start, BLOCK_SIZE));
            convolver.clearSum();
            convolver.add(1, kernel);
            convolver.writeSum(output);
            for (std::size_t sample = 0; sample < BLOCK_SIZE; ++sample)
                ASSERT_NEAR(output[sample], expected[start + sample], MAXIMUM_ERROR)
                    << start + sample;
        }
    }
}
