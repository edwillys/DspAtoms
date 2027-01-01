/*
 * The iteration is based on the real Wright omega function in SciPy (scipy/special/wright.cc), also
 * published as ACM TOMS algorithm 917 and relicensed as BSD by its author:
 *
 * Copyright (C) Piers Lawrence.
 * All rights reserved.
 *
 * Redistribution and use in source and binary forms, with or without modification, are permitted
 * provided that the following conditions are met:
 *
 * 1. Redistributions of source code must retain the above copyright notice, this list of
 * conditions and the following disclaimer.
 *
 * 2. Redistributions in binary form must reproduce the above copyright notice, this list of
 * conditions and the following disclaimer in the documentation and/or other materials provided
 * with the distribution.
 *
 * 3. Neither the name of the copyright holder nor the names of its contributors may be used to
 * endorse or promote products derived from this software without specific prior written permission.
 *
 * THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS" AND ANY EXPRESS OR
 * IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND
 * FITNESS FOR A PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDER OR
 * CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR
 * CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR
 * SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND ON ANY
 * THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR
 * OTHERWISE) ARISING IN ANY WAY OUT OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE
 * POSSIBILITY OF SUCH DAMAGE.
 */
#include "WrightOmega.h"

#include "FastMath.h"
#include "Polynomial.h"

#include <algorithm>
#include <array>
#include <cassert>
#include <cstddef>
#include <span>

namespace NDspAtoms {
namespace {
constexpr std::size_t CHUNK_SIZE = 64;
template <typename Scalar> using tChunk = std::array<Scalar, CHUNK_SIZE>;

/** Within 0.3% of the Wright omega function. */
template <typename Scalar>
void guessWrightOmega(std::span<const Scalar> values, tChunk<Scalar>& guesses) noexcept {
    constexpr auto MIDDLE_START = Scalar{-2};
    constexpr auto MIDDLE_CENTER = Scalar{1};
    constexpr auto MIDDLE_END = Scalar{4};
    // A least-squares fit of the relative error around the center, which is below 0.006%.
    constexpr std::array MIDDLE{
        static_cast<Scalar>(-6.275215e-6),    static_cast<Scalar>(-8.249934e-6),
        static_cast<Scalar>(2.50136609e-4),   static_cast<Scalar>(-4.26767545e-4),
        static_cast<Scalar>(-5.349498606e-3), static_cast<Scalar>(6.262902996e-2),
        static_cast<Scalar>(0.5001391947),    static_cast<Scalar>(0.9999828368)};
    // The start of the series in the exponential of the value.
    constexpr std::array LOW{static_cast<Scalar>(125.0 / 24.0), static_cast<Scalar>(-8.0 / 3.0),
                             static_cast<Scalar>(1.5), Scalar{-1}, Scalar{1}};
    tChunk<Scalar> exponentials;
    tChunk<Scalar> logarithms;
    for (std::size_t index = 0; index < values.size(); ++index) {
        exponentials[index] = std::min(values[index], MIDDLE_START);
        logarithms[index] = std::max(values[index], MIDDLE_END);
    }
    fastExp(std::span{exponentials}.first(values.size()));
    fastLog(std::span{logarithms}.first(values.size()));
    for (std::size_t index = 0; index < values.size(); ++index) {
        const auto value = values[index];
        const auto low = exponentials[index] * polynomial(exponentials[index], LOW);
        const auto middle =
            polynomial(std::clamp(value, MIDDLE_START, MIDDLE_END) - MIDDLE_CENTER, MIDDLE);
        // The start of the series for large values.
        const auto large = std::max(value, MIDDLE_END);
        const auto logarithm = logarithms[index];
        const auto high =
            large - logarithm +
            logarithm / large * (Scalar{1} + (logarithm - Scalar{2}) / (Scalar{2} * large));
        const auto upper = value > MIDDLE_END ? high : middle;
        guesses[index] = value < MIDDLE_START ? low : upper;
    }
}

/** One step of the Fritsch, Shafer, and Crowley iteration. It raises the error to the fourth power.
 */
template <typename Scalar>
void solveChunk(std::span<Scalar> values, std::span<Scalar> logarithms) noexcept {
    constexpr auto TWO_THIRDS = Scalar{2} / Scalar{3};
    // The start of the series of log(1 + error), divided by the error.
    constexpr std::array CHANGE{static_cast<Scalar>(-0.25), static_cast<Scalar>(1.0 / 3.0),
                                static_cast<Scalar>(-0.5), Scalar{1}};
    tChunk<Scalar> guesses;
    guessWrightOmega<Scalar>(values, guesses);
    std::copy_n(guesses.begin(), values.size(), logarithms.begin());
    fastLog(logarithms);
    for (std::size_t index = 0; index < values.size(); ++index) {
        const auto guess = guesses[index];
        const auto next = guess + Scalar{1};
        const auto residual = values[index] - guess - logarithms[index];
        // Divided by the usual denominators, so that nothing overflows.
        const auto share = residual / next;
        const auto scale = Scalar{2} * (next + TWO_THIRDS * residual);
        const auto error = share * (scale - share) / (scale - Scalar{2} * share);
        values[index] = guess * (Scalar{1} + error);
        logarithms[index] += error * polynomial(error, CHANGE);
    }
}
} // namespace

template <typename Scalar>
void wrightOmega(std::span<Scalar> values, std::span<Scalar> logarithms) noexcept {
    assert(values.size() == logarithms.size());
    for (std::size_t start = 0; start < values.size(); start += CHUNK_SIZE) {
        const auto count = std::min(CHUNK_SIZE, values.size() - start);
        solveChunk(values.subspan(start, count), logarithms.subspan(start, count));
    }
}

template void wrightOmega<float>(std::span<float>, std::span<float>) noexcept;
template void wrightOmega<double>(std::span<double>, std::span<double>) noexcept;
} // namespace NDspAtoms
