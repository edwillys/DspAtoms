#include "DspAtoms/Resampler.h"

#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <numbers>
#include <numeric>
#include <span>

namespace NDspAtoms {
namespace {
// Band edges as fractions of the lower of the two sample rates.
constexpr double PASSBAND_EDGE = 0.4535, STOPBAND_EDGE = 0.5;
// A little more than the promised 100 dB.
constexpr double STOPBAND_DB = 104.0;
// Partial sums that the compiler can compute at once.
constexpr std::uint32_t LANE_COUNT = 8;

// Kaiser's formulas for the shape and the length of the window (Oppenheim and Schafer,
// Discrete-Time Signal Processing, section 7.6).
constexpr double KAISER_BETA = 0.1102 * (STOPBAND_DB - 8.7);
constexpr double KAISER_TAPS_TIMES_WIDTH = (STOPBAND_DB - 8.0) / (2.285 * 2.0 * std::numbers::pi);

/** The modified Bessel function of the first kind and order zero, as its power series. */
template <typename Scalar> Scalar besselI0(Scalar value) noexcept {
    constexpr int TERM_COUNT = 40;
    const auto quarterSquare = value * value / Scalar{4};
    auto term = Scalar{1};
    auto sum = Scalar{1};
    for (int index = 1; index <= TERM_COUNT; ++index) {
        term *= quarterSquare / static_cast<Scalar>(index * index);
        sum += term;
    }
    return sum;
}

template <typename Scalar> Scalar kaiserWindow(Scalar position) noexcept {
    constexpr auto BETA = static_cast<Scalar>(KAISER_BETA);
    return besselI0(BETA * std::sqrt(std::max(Scalar{1} - position * position, Scalar{0})));
}

/** Half length that reaches the band edges, and is a whole number of samples at both rates. */
std::uint32_t filterHalfLength(std::uint32_t up, std::uint32_t down) noexcept {
    const auto factor = std::max(up, down);
    if (factor == 1)
        return 0;
    const auto width = (STOPBAND_EDGE - PASSBAND_EDGE) / factor;
    const auto needed = KAISER_TAPS_TIMES_WIDTH / width / 2.0;
    const auto unit = up * down;
    return unit * static_cast<std::uint32_t>(std::ceil(needed / unit));
}
} // namespace

template <typename Scalar>
CResampler<Scalar>::CResampler(sResamplingRatio ratio, std::uint32_t channelCount)
    : mUp(ratio.mUp / std::gcd(ratio.mUp, ratio.mDown)),
      mDown(ratio.mDown / std::gcd(ratio.mUp, ratio.mDown)),
      mStep{mDown / mUp, mDown - mDown / mUp * mUp} {
    assert(ratio.mUp >= 1 && ratio.mUp <= MAX_FACTOR && ratio.mDown >= 1 &&
           ratio.mDown <= MAX_FACTOR);
    designFilter(filterHalfLength(mUp, mDown));
    mHistoryStride = std::size_t{mTapsPerPhase} - 1 + MAX_CHUNK_SAMPLES;
    mHistory.resize(mHistoryStride * channelCount);
}

template <typename Scalar> void CResampler<Scalar>::designFilter(std::uint32_t halfLength) {
    mHalfLength = halfLength;
    const auto length = 2 * halfLength + 1;
    const auto needed = (length + mUp - 1) / mUp;
    mTapsPerPhase = (needed + LANE_COUNT - 1) / LANE_COUNT * LANE_COUNT;
    mTaps.assign(std::size_t{mTapsPerPhase} * mUp, Scalar{0});

    // Both edges are the same distance from the cutoff, here in cycles per filter sample.
    const auto cutoff = static_cast<Scalar>((PASSBAND_EDGE + STOPBAND_EDGE) / 2.0) /
                        static_cast<Scalar>(std::max(mUp, mDown));
    const auto centre = static_cast<Scalar>(halfLength);
    for (std::uint32_t phase = 0; phase < mUp; ++phase) {
        // The newest input sample comes last.
        auto* const newest = mTaps.data() + std::size_t{mTapsPerPhase} * (phase + 1) - 1;
        for (std::uint32_t tap = 0; phase + tap * mUp < length; ++tap) {
            const auto distance = static_cast<Scalar>(phase + tap * mUp) - centre;
            const auto angle = Scalar{2} * std::numbers::pi_v<Scalar> * cutoff * distance;
            const auto isCentre = phase + tap * mUp == halfLength;
            const auto sinc = isCentre ? Scalar{1} : std::sin(angle) / angle;
            const auto window =
                isCentre ? kaiserWindow(Scalar{0}) : kaiserWindow(distance / centre);
            *(newest - tap) = sinc * window;
        }
    }
    // Each input sample reaches the output through every phase once.
    const auto gain =
        static_cast<Scalar>(mUp) / std::accumulate(mTaps.begin(), mTaps.end(), Scalar{0});
    for (auto& tap : mTaps)
        tap *= gain;
}

template <typename Scalar>
std::uint32_t CResampler<Scalar>::outputCount(std::uint32_t inputCount) const noexcept {
    // Counted in samples of the common multiple of both rates.
    const auto end = std::uint64_t{inputCount} * mUp;
    const auto next = std::uint64_t{mNext.mInput} * mUp + mNext.mPhase;
    return next >= end ? 0 : static_cast<std::uint32_t>((end - next - 1) / mDown + 1);
}

template <typename Scalar>
std::uint32_t CResampler<Scalar>::maximumOutputCount(std::uint32_t inputCount) const noexcept {
    return static_cast<std::uint32_t>((std::uint64_t{inputCount} * mUp + mDown - 1) / mDown);
}

template <typename Scalar>
Scalar CResampler<Scalar>::filterSample(const Scalar* oldest, std::uint32_t phase) const noexcept {
    const auto* const taps = mTaps.data() + std::size_t{phase} * mTapsPerPhase;
    std::array<Scalar, LANE_COUNT> sums{};
    for (std::uint32_t tap = 0; tap < mTapsPerPhase; tap += LANE_COUNT)
        for (std::uint32_t lane = 0; lane < LANE_COUNT; ++lane)
            sums[lane] += taps[tap + lane] * oldest[tap + lane];
    return std::accumulate(sums.begin(), sums.end(), Scalar{0});
}

template <typename Scalar>
auto CResampler<Scalar>::filterChannel(const Scalar* history,
                                       std::span<Scalar> output) const noexcept -> sPosition {
    auto next = mNext;
    for (auto& sample : output) {
        sample = filterSample(history + next.mInput, next.mPhase);
        next.mInput += mStep.mInput;
        next.mPhase += mStep.mPhase;
        if (next.mPhase >= mUp) {
            next.mPhase -= mUp;
            ++next.mInput;
        }
    }
    return next;
}

template <typename Scalar>
std::uint32_t CResampler<Scalar>::processChunk(std::span<const Scalar* const> input,
                                               std::uint32_t start, std::uint32_t inputCount,
                                               std::span<Scalar* const> output,
                                               std::uint32_t written) noexcept {
    const auto count = outputCount(inputCount);
    const auto kept = std::size_t{mTapsPerPhase} - 1;
    auto next = mNext;
    for (std::size_t channel = 0; channel < input.size(); ++channel) {
        auto* const history = mHistory.data() + channel * mHistoryStride;
        std::copy_n(input[channel] + start, inputCount, history + kept);
        next = filterChannel(history, {output[channel] + written, count});
        std::copy_n(history + inputCount, kept, history);
    }
    next.mInput -= inputCount;
    mNext = next;
    return count;
}

template <typename Scalar>
std::uint32_t CResampler<Scalar>::process(std::span<const Scalar* const> input,
                                          std::uint32_t inputCount,
                                          std::span<Scalar* const> output) noexcept {
    assert(input.size() == output.size() && input.size() * mHistoryStride == mHistory.size());
    std::uint32_t written = 0;
    for (std::uint32_t start = 0; start < inputCount; start += MAX_CHUNK_SAMPLES)
        written += processChunk(input, start, std::min(inputCount - start, MAX_CHUNK_SAMPLES),
                                output, written);
    return written;
}

template <typename Scalar> void CResampler<Scalar>::reset() noexcept {
    std::ranges::fill(mHistory, Scalar{0});
    mNext = {};
}

template <typename Scalar> std::uint32_t CResampler<Scalar>::latencyInputSamples() const noexcept {
    return mHalfLength / mUp;
}

template <typename Scalar> std::uint32_t CResampler<Scalar>::latencyOutputSamples() const noexcept {
    return mHalfLength / mDown;
}

template class CResampler<float>;
template class CResampler<double>;
} // namespace NDspAtoms
