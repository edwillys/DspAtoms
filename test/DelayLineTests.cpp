#include "DspAtoms/DelayLine.h"

#include <algorithm>
#include <cstddef>
#include <gtest/gtest.h>
#include <numeric>
#include <span>
#include <vector>

namespace {
constexpr std::size_t MAXIMUM_DELAY = 10, MAXIMUM_BLOCK = 16, SAMPLE_COUNT = 100;

template <typename Scalar> class DelayLine : public testing::Test {};
using tScalars = testing::Types<float, double>;
TYPED_TEST_SUITE(DelayLine, tScalars);
} // namespace

TYPED_TEST(DelayLine, DelaysInPlaceForEveryBlockLength) {
    std::vector<TypeParam> input(SAMPLE_COUNT);
    std::iota(input.begin(), input.end(), TypeParam{1});
    for (const std::size_t delay : {std::size_t{0}, std::size_t{1}, MAXIMUM_DELAY})
        for (std::size_t length = 1; length <= MAXIMUM_BLOCK; ++length) {
            NDspAtoms::CDelayLine<TypeParam, MAXIMUM_DELAY, MAXIMUM_BLOCK> line;
            auto output = input;
            for (std::size_t start = 0; start < SAMPLE_COUNT; start += length) {
                const auto block =
                    std::span{output}.subspan(start, std::min(length, SAMPLE_COUNT - start));
                line.process(block, block, delay);
            }
            for (std::size_t sample = 0; sample < SAMPLE_COUNT; ++sample)
                ASSERT_EQ(output[sample], sample < delay ? TypeParam{0} : input[sample - delay]);
        }
}

TYPED_TEST(DelayLine, ResetForgetsTheSignal) {
    NDspAtoms::CDelayLine<TypeParam, MAXIMUM_DELAY, MAXIMUM_BLOCK> line;
    std::vector<TypeParam> block(MAXIMUM_BLOCK, TypeParam{1});
    line.process(block, block, MAXIMUM_DELAY);
    line.reset();
    block.assign(MAXIMUM_DELAY, TypeParam{1});
    line.process(block, block, MAXIMUM_DELAY);
    EXPECT_EQ(block, std::vector<TypeParam>(MAXIMUM_DELAY));
}
