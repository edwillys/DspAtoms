#include "FastMath.h"

#include "Polynomial.h"

#include <array>
#include <bit>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <span>
#include <type_traits>

namespace NDspAtoms {
namespace {
/** The bits of a number: sign, exponent, mantissa. */
template <typename Scalar> struct sFloatFormat {
    static_assert(std::numeric_limits<Scalar>::is_iec559);
    using tBits =
        std::conditional_t<sizeof(Scalar) == sizeof(std::uint32_t), std::uint32_t, std::uint64_t>;
    static constexpr int MANTISSA_BITS = std::numeric_limits<Scalar>::digits - 1;
    static constexpr tBits EXPONENT_BIAS = std::numeric_limits<Scalar>::max_exponent - 1;
    static constexpr auto ONE = std::bit_cast<tBits>(Scalar{1});
    // From here on, numbers are whole, so the lowest bits of the mantissa count them.
    static constexpr auto WHOLE = static_cast<Scalar>(tBits{1} << MANTISSA_BITS);
};

/** The logarithm of 2 in two parts. Products of the first one with an exponent are exact. */
template <typename Scalar> struct sLogOfTwo;
template <> struct sLogOfTwo<float> {
    static constexpr float HIGH = 0x1.62e400p-1F;
    static constexpr float LOW = 0x1.7f7d1cp-20F;
};
template <> struct sLogOfTwo<double> {
    static constexpr double HIGH = 0x1.62e42fee00000p-1;
    static constexpr double LOW = 0x1.a39ef35793c76p-33;
};

/** 1 / n! for the Taylor series of the exponential function. */
template <typename Scalar> constexpr auto exponentialTerms() noexcept {
    constexpr std::size_t SIZE = std::is_same_v<Scalar, float> ? 8 : 13;
    std::array<Scalar, SIZE> terms{};
    auto term = 1.0;
    for (std::size_t power = 0; power < SIZE; ++power) {
        terms[SIZE - 1 - power] = static_cast<Scalar>(term);
        term /= static_cast<double>(power + 1);
    }
    return terms;
}

/** 2 / (2n + 3) for the series log((1 + s) / (1 - s)) = 2s + s^3 (2/3 + 2/5 s^2 + ...). */
template <typename Scalar> constexpr auto logarithmTerms() noexcept {
    constexpr std::size_t SIZE = std::is_same_v<Scalar, float> ? 4 : 8;
    constexpr std::size_t FIRST_DIVISOR = 3;
    std::array<Scalar, SIZE> terms{};
    for (std::size_t power = 0; power < SIZE; ++power)
        terms[SIZE - 1 - power] = Scalar{2} / static_cast<Scalar>(2 * power + FIRST_DIVISOR);
    return terms;
}

template <typename Scalar> Scalar exponential(Scalar value) noexcept {
    using tFormat = sFloatFormat<Scalar>;
    using tLogOfTwo = sLogOfTwo<Scalar>;
    constexpr auto PER_LOG_OF_TWO = Scalar{1} / (tLogOfTwo::HIGH + tLogOfTwo::LOW);
    // Adding this rounds to whole numbers, also below zero. The compiler must not cancel it against
    // the subtraction below, so CMakeLists.txt has an option for this file in case of -ffast-math.
    constexpr auto ROUNDING = static_cast<Scalar>(1.5) * tFormat::WHOLE;
    constexpr auto TERMS = exponentialTerms<Scalar>();
    const auto rounded = value * PER_LOG_OF_TWO + ROUNDING;
    const auto exponent = rounded - ROUNDING;
    const auto rest = (value - exponent * tLogOfTwo::HIGH) - exponent * tLogOfTwo::LOW;
    // Adds to the exponent of the polynomial. The power of two alone can be too large for a number.
    const auto power = std::bit_cast<typename tFormat::tBits>(rounded) << tFormat::MANTISSA_BITS;
    return std::bit_cast<Scalar>(std::bit_cast<typename tFormat::tBits>(polynomial(rest, TERMS)) +
                                 power);
}

template <typename Scalar> Scalar logarithm(Scalar value) noexcept {
    using tFormat = sFloatFormat<Scalar>;
    using tLogOfTwo = sLogOfTwo<Scalar>;
    // The mantissa is between this and twice as much.
    constexpr auto SQRT_HALF =
        std::bit_cast<typename tFormat::tBits>(static_cast<Scalar>(0.70710678118654752));
    constexpr auto WHOLE_BITS = std::bit_cast<typename tFormat::tBits>(tFormat::WHOLE);
    constexpr auto WHOLE_BIAS = tFormat::WHOLE + static_cast<Scalar>(tFormat::EXPONENT_BIAS);
    constexpr auto TERMS = logarithmTerms<Scalar>();
    const auto bits = std::bit_cast<typename tFormat::tBits>(value);
    const auto biased = (bits - SQRT_HALF + tFormat::ONE) >> tFormat::MANTISSA_BITS;
    // A conversion that every processor can do for several numbers at once.
    const auto exponent = std::bit_cast<Scalar>(biased | WHOLE_BITS) - WHOLE_BIAS;
    const auto mantissa =
        std::bit_cast<Scalar>(bits - ((biased - tFormat::EXPONENT_BIAS) << tFormat::MANTISSA_BITS));
    const auto ratio = (mantissa - Scalar{1}) / (mantissa + Scalar{1});
    const auto square = ratio * ratio;
    const auto tail = ratio * square * polynomial(square, TERMS) + exponent * tLogOfTwo::LOW;
    return exponent * tLogOfTwo::HIGH + (Scalar{2} * ratio + tail);
}
} // namespace

template <typename Scalar> void fastExp(std::span<Scalar> values) noexcept {
    for (auto& value : values)
        value = exponential(value);
}

template <typename Scalar> void fastLog(std::span<Scalar> values) noexcept {
    for (auto& value : values)
        value = logarithm(value);
}

template void fastExp<float>(std::span<float>) noexcept;
template void fastExp<double>(std::span<double>) noexcept;
template void fastLog<float>(std::span<float>) noexcept;
template void fastLog<double>(std::span<double>) noexcept;
} // namespace NDspAtoms
