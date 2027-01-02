#include "FastMath.h"
#include "WrightOmega.h"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <span>
#include <vector>

#include <gtest/gtest.h>

namespace NDspAtoms {
namespace {
constexpr int STEP_COUNT = 20000;

template <typename Scalar> class FastMath : public testing::Test {
  protected:
    static constexpr auto ROUNDING = std::numeric_limits<Scalar>::epsilon();
    // Just inside the range of normal numbers. The highest power of two alone would be infinite.
    static constexpr auto MARGIN = static_cast<Scalar>(0.01);
    static inline const auto LOWEST_LOG = std::log(std::numeric_limits<Scalar>::min()) + MARGIN;
    static inline const auto HIGHEST_LOG = std::log(std::numeric_limits<Scalar>::max()) - MARGIN;

    /** Evenly spaced values. */
    static std::vector<Scalar> sweep(Scalar from, Scalar to) {
        std::vector<Scalar> values;
        for (int step = 0; step <= STEP_COUNT; ++step)
            values.push_back(from + (to - from) * static_cast<Scalar>(step) / Scalar{STEP_COUNT});
        return values;
    }
};

using tScalars = testing::Types<float, double>;
TYPED_TEST_SUITE(FastMath, tScalars);

TYPED_TEST(FastMath, ExponentialIsAsExactAsTheScalar) {
    constexpr auto ERROR_LIMIT = TypeParam{4} * TestFixture::ROUNDING;
    const auto values = this->sweep(this->LOWEST_LOG, this->HIGHEST_LOG);
    auto results = values;
    fastExp(std::span{results});
    for (std::size_t index = 0; index < values.size(); ++index)
        ASSERT_NEAR(results[index] / std::exp(values[index]), TypeParam{1}, ERROR_LIMIT)
            << values[index];
}

TYPED_TEST(FastMath, LogarithmIsAsExactAsTheScalar) {
    constexpr auto ERROR_LIMIT = TypeParam{4} * TestFixture::ROUNDING;
    auto values = this->sweep(this->LOWEST_LOG, this->HIGHEST_LOG);
    std::ranges::transform(values, values.begin(), [](auto value) { return std::exp(value); });
    auto results = values;
    fastLog(std::span{results});
    for (std::size_t index = 0; index < values.size(); ++index) {
        const auto expected = std::log(values[index]);
        ASSERT_NEAR(results[index], expected,
                    ERROR_LIMIT * std::max(std::abs(expected), TypeParam{1}))
            << values[index];
    }
}

TYPED_TEST(FastMath, WrightOmegaSolvesItsEquation) {
    constexpr auto LOWEST = TypeParam{-60}, HIGHEST = TypeParam{200};
    // The one step leaves the most where the first guess is the least exact.
    constexpr auto ERROR_LIMIT =
        std::max(TypeParam{16} * TestFixture::ROUNDING, static_cast<TypeParam>(1e-12));
    auto values = this->sweep(LOWEST, HIGHEST);
    values.push_back(std::numeric_limits<TypeParam>::max());
    auto omegas = values;
    std::vector<TypeParam> logarithms(values.size());
    wrightOmega(std::span{omegas}, std::span{logarithms});
    for (std::size_t index = 0; index < values.size(); ++index) {
        const auto value = values[index];
        const auto expected = std::log(omegas[index]);
        const auto scale = std::max(std::abs(value), TypeParam{1});
        ASSERT_NEAR((omegas[index] + expected - value) / scale, TypeParam{0}, ERROR_LIMIT) << value;
        ASSERT_NEAR((logarithms[index] - expected) / scale, TypeParam{0}, ERROR_LIMIT) << value;
    }
}
} // namespace
} // namespace NDspAtoms
