#include "DspAtoms/OversamplingCascade.h"

#include <algorithm>
#include <bit>
#include <cassert>
#include <cstddef>
#include <cstdint>
#include <span>

namespace NDspAtoms {
namespace {
/** Calls the function for each part of a block that is too long for one stage. */
template <std::size_t MaxLowSamples, typename Function>
void forEachPart(std::size_t lowSamples, Function&& function) noexcept {
    for (std::size_t start = 0; start < lowSamples; start += MaxLowSamples)
        function(start, std::min(MaxLowSamples, lowSamples - start));
}
} // namespace

template <typename Scalar>
void COversamplingCascade<Scalar>::setFactor(std::uint32_t factor) noexcept {
    assert(std::has_single_bit(factor) && factor <= MAX_FACTOR);
    mStages = static_cast<std::uint32_t>(std::countr_zero(factor));
    reset();
}

template <typename Scalar> void COversamplingCascade<Scalar>::reset() noexcept {
    mFirst.reset();
    for (auto& stage : mNext)
        stage.reset();
}

template <typename Scalar> std::uint32_t COversamplingCascade<Scalar>::factor() const noexcept {
    return 1U << mStages;
}

template <typename Scalar>
std::uint32_t COversamplingCascade<Scalar>::latencySamples() const noexcept {
    std::size_t latency = mStages > 0 ? tFirstStage::LATENCY_2X_SAMPLES : 0;
    for (std::uint32_t stage = 1; stage < mStages; ++stage)
        latency += tNextStage::LATENCY_2X_SAMPLES >> stage;
    return static_cast<std::uint32_t>(latency);
}

template <typename Scalar>
std::span<Scalar> COversamplingCascade<Scalar>::blockAt(std::uint32_t stage,
                                                        std::size_t lowSamples) noexcept {
    // The blocks of all lower rates together are one low block shorter than this one.
    const auto length = lowSamples << stage;
    return {mSamples.data() + length - lowSamples, length};
}

template <typename Scalar>
std::span<Scalar> COversamplingCascade<Scalar>::upsample(std::span<const Scalar> low) noexcept {
    assert(low.size() <= MAX_BLOCK_SAMPLES);
    std::ranges::copy(low, blockAt(0, low.size()).begin());
    if (mStages > 0)
        mFirst.upsample2x(low, blockAt(1, low.size()));
    for (std::uint32_t stage = 1; stage < mStages; ++stage) {
        const auto from = blockAt(stage, low.size());
        const auto to = blockAt(stage + 1, low.size());
        forEachPart<MAX_BLOCK_SAMPLES>(from.size(), [&](std::size_t start, std::size_t count) {
            mNext[stage - 1].upsample2x(from.subspan(start, count),
                                        to.subspan(2 * start, 2 * count));
        });
    }
    return blockAt(mStages, low.size());
}

template <typename Scalar>
void COversamplingCascade<Scalar>::downsample(std::span<Scalar> low) noexcept {
    for (auto stage = mStages; stage > 1; --stage) {
        const auto from = blockAt(stage, low.size());
        const auto to = blockAt(stage - 1, low.size());
        forEachPart<MAX_BLOCK_SAMPLES>(to.size(), [&](std::size_t start, std::size_t count) {
            mNext[stage - 2].downsample2x(from.subspan(2 * start, 2 * count),
                                          to.subspan(start, count));
        });
    }
    if (mStages > 0)
        mFirst.downsample2x(blockAt(1, low.size()), low);
    else
        std::ranges::copy(blockAt(0, low.size()), low.begin());
}

template class COversamplingCascade<float>;
template class COversamplingCascade<double>;
} // namespace NDspAtoms
