#include "DspAtoms/SlowModulator.h"

#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <numbers>
#include <span>

namespace NDspAtoms {
template <typename Scalar>
// NOLINTNEXTLINE(bugprone-easily-swappable-parameters) - The unit is in each name.
void CSineModulator<Scalar>::prepare(Scalar sampleRateHz, Scalar frequencyHz,
                                     Scalar phase) noexcept {
    constexpr auto TURN = Scalar{2} * std::numbers::pi_v<Scalar>;
    mCosine = std::cos(TURN * phase);
    mSine = std::sin(TURN * phase);
    mStepCosine = std::cos(TURN * frequencyHz / sampleRateHz);
    mStepSine = std::sin(TURN * frequencyHz / sampleRateHz);
}

template <typename Scalar> void CSineModulator<Scalar>::turn() noexcept {
    const auto cosine = mCosine * mStepCosine - mSine * mStepSine;
    mSine = mSine * mStepCosine + mCosine * mStepSine;
    mCosine = cosine;
}

template <typename Scalar> void CSineModulator<Scalar>::correctSize() noexcept {
    // One step of Newton's method keeps the point on the circle in spite of rounding.
    const auto correction = (Scalar{3} - mCosine * mCosine - mSine * mSine) / Scalar{2};
    mCosine *= correction;
    mSine *= correction;
}

template <typename Scalar> void CSineModulator<Scalar>::process(std::span<Scalar> values) noexcept {
    for (auto& value : values) {
        value = mSine;
        turn();
    }
    correctSize();
}

template <typename Scalar>
void CSineModulator<Scalar>::process(std::span<Scalar> values,
                                     std::span<Scalar> valuesAhead) noexcept {
    assert(values.size() == valuesAhead.size());
    for (std::size_t sample = 0; sample < values.size(); ++sample) {
        values[sample] = mSine;
        valuesAhead[sample] = mCosine;
        turn();
    }
    correctSize();
}

template <typename Scalar>
// NOLINTNEXTLINE(bugprone-easily-swappable-parameters) - The unit is in each name.
void CRandomModulator<Scalar>::prepare(Scalar sampleRateHz, Scalar valuesPerSecond,
                                       std::uint32_t seed) noexcept {
    mRandom = seed;
    mGlideSamples = static_cast<std::uint32_t>(
        std::max(std::lround(sampleRateHz / valuesPerSecond), decltype(std::lround(Scalar{})){1}));
    mTo = Scalar{0};
    startGlide();
}

template <typename Scalar> void CRandomModulator<Scalar>::startGlide() noexcept {
    // The generator "ranqd1" from Press et al., Numerical Recipes in C, section 7.1.
    constexpr std::uint32_t FACTOR = 1664525, SUMMAND = 1013904223;
    constexpr auto HALF_RANGE = static_cast<Scalar>(0x80000000U);
    mRandom = mRandom * FACTOR + SUMMAND;
    mPosition = 0;
    mFrom = mTo;
    mTo = static_cast<Scalar>(mRandom) / HALF_RANGE - Scalar{1};
}

template <typename Scalar>
void CRandomModulator<Scalar>::process(std::span<Scalar> values) noexcept {
    while (!values.empty()) {
        const auto count = std::min(values.size(), std::size_t{mGlideSamples - mPosition});
        for (auto& value : values.first(count)) {
            const auto position =
                static_cast<Scalar>(mPosition++) / static_cast<Scalar>(mGlideSamples);
            // Level at both ends, so the glides join without a corner.
            value = mFrom + (mTo - mFrom) * position * position *
                                (Scalar{1} + Scalar{2} * (Scalar{1} - position));
        }
        if (mPosition == mGlideSamples)
            startGlide();
        values = values.subspan(count);
    }
}

template class CSineModulator<float>;
template class CSineModulator<double>;
template class CRandomModulator<float>;
template class CRandomModulator<double>;
} // namespace NDspAtoms
