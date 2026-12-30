#include "DspAtoms/FractionalDelay.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <iterator>
#include <span>

namespace NDspAtoms {
template <typename Scalar>
auto CFractionalDelay<Scalar>::makePosition(Scalar delaySamples) noexcept -> sPosition {
    // Reciprocal products of the distances between a tap and all others.
    constexpr std::array<Scalar, TAP_COUNT> TAP_SCALES{
        Scalar{-1} / Scalar{120}, Scalar{1} / Scalar{24},  Scalar{-1} / Scalar{12},
        Scalar{1} / Scalar{12},   Scalar{-1} / Scalar{24}, Scalar{1} / Scalar{120}};
    const auto whole = std::floor(delaySamples);
    // Interpolate between the two centre taps.
    const auto position = delaySamples - whole + Scalar{MINIMUM_DELAY_SAMPLES};
    sPosition result{static_cast<std::size_t>(whole) - MINIMUM_DELAY_SAMPLES, {}};
    for (std::size_t tap = 0; tap < TAP_COUNT; ++tap) {
        auto weight = TAP_SCALES[tap];
        for (std::size_t other = 0; other < TAP_COUNT; ++other)
            if (other != tap)
                weight *= position - static_cast<Scalar>(other);
        result.mTaps[tap] = weight;
    }
    return result;
}

template <typename Scalar>
void CFractionalDelay<Scalar>::readSteady(std::span<Scalar> output) const noexcept {
    const auto* const block = mSamples.data() + HISTORY_SAMPLES;
    // Lagrange interpolation at a whole delay returns that sample.
    constexpr Scalar WHOLE_TOLERANCE = static_cast<Scalar>(1.0e-9);
    const auto whole = std::floor(mDelaySamples);
    if (mDelaySamples - whole <= WHOLE_TOLERANCE) {
        std::copy_n(block - static_cast<std::ptrdiff_t>(whole), output.size(), output.begin());
        return;
    }
    const auto position = makePosition(mDelaySamples);
    const auto* const newest = block - position.mFirstTap;
    const auto taps = position.mTaps;
    for (std::size_t sample = 0; sample < output.size(); ++sample) {
        const auto* history = newest + sample;
        auto sum = Scalar{0};
        for (const auto tap : taps)
            sum += tap * *history--;
        output[sample] = sum;
    }
}

template <typename Scalar>
void CFractionalDelay<Scalar>::readMoving(std::span<Scalar> output, Scalar step) noexcept {
    const auto* newest = mSamples.data() + HISTORY_SAMPLES;
    for (auto& sample : output) {
        mDelaySamples += step;
        const auto position = makePosition(mDelaySamples);
        const auto* history = newest - position.mFirstTap;
        sample = Scalar{0};
        for (const auto tap : position.mTaps)
            sample += tap * *history--;
        ++newest;
    }
}

template <typename Scalar>
void CFractionalDelay<Scalar>::process(std::span<Scalar> samples, Scalar delaySamples) noexcept {
    if (samples.empty())
        return;
    const auto target =
        std::clamp(delaySamples, Scalar{MINIMUM_DELAY_SAMPLES}, Scalar{MAXIMUM_DELAY_SAMPLES});
    if (!mStarted)
        mDelaySamples = target;
    mStarted = true;
    const auto steady = std::abs(target - mDelaySamples) <= STEADY_TOLERANCE;
    const auto step = (target - mDelaySamples) / static_cast<Scalar>(samples.size());
    for (std::size_t start = 0; start < samples.size(); start += BLOCK_SAMPLES) {
        const auto block = samples.subspan(start, std::min(BLOCK_SAMPLES, samples.size() - start));
        std::ranges::copy(block, mSamples.begin() + HISTORY_SAMPLES);
        if (steady)
            readSteady(block);
        else
            readMoving(block, step);
        std::copy_n(mSamples.data() + block.size(), HISTORY_SAMPLES, mSamples.data());
    }
    if (!steady)
        mDelaySamples = target;
}

template <typename Scalar> void CFractionalDelay<Scalar>::reset() noexcept {
    mSamples = {};
    mStarted = false;
}

template class CFractionalDelay<float>;
template class CFractionalDelay<double>;
} // namespace NDspAtoms
