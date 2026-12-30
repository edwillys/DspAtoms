/*
 * Based on the real Wright omega function in SciPy (scipy/special/wright.cc), which is also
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

#include <cmath>
#include <limits>

namespace NDspAtoms {
namespace {
constexpr int REFINEMENT_COUNT = 2;

/** One step of the Fritsch, Shafer, and Crowley iteration. */
template <typename Scalar> Scalar refine(Scalar omega, Scalar value) noexcept {
    constexpr auto TWO_THIRDS = Scalar{2} / Scalar{3};
    const auto residual = value - omega - std::log(omega);
    const auto next = omega + Scalar{1};
    const auto scale = Scalar{2} * next * (next + TWO_THIRDS * residual);
    const auto error = residual / next * (scale - residual) / (scale - Scalar{2} * residual);
    return omega * (Scalar{1} + error);
}

template <typename Scalar> Scalar firstGuess(Scalar value) noexcept {
    constexpr auto EXPONENTIAL_END = Scalar{-2};
    constexpr auto MIDDLE_END = Scalar{1};
    constexpr auto MIDDLE_SLOPE = Scalar{2} / Scalar{3};
    if (value < EXPONENTIAL_END)
        return std::exp(value);
    if (value < MIDDLE_END)
        return std::exp(MIDDLE_SLOPE * (value - Scalar{1}));
    const auto logarithm = std::log(value);
    return value - logarithm + logarithm / value;
}
} // namespace

template <typename Scalar> Scalar wrightOmega(Scalar value) noexcept {
    // Below, exp(value) is exact. Above, the logarithm is lost in the rounding of the value, and
    // the squares in the iteration could overflow.
    constexpr auto EXPONENTIAL_LIMIT = Scalar{-50};
    constexpr auto LINEAR_LIMIT = Scalar{64} / std::numeric_limits<Scalar>::epsilon();
    if (value < EXPONENTIAL_LIMIT)
        return std::exp(value);
    if (value > LINEAR_LIMIT)
        return value;
    auto omega = firstGuess(value);
    for (int step = 0; step < REFINEMENT_COUNT; ++step)
        omega = refine(omega, value);
    return omega;
}

template float wrightOmega<float>(float) noexcept;
template double wrightOmega<double>(double) noexcept;
} // namespace NDspAtoms
