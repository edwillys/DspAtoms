#pragma once

#include "DspAtoms/RingBuffer.h"

#include <array>
#include <cassert>
#include <cstddef>
#include <span>

namespace NDspAtoms {
/** Delay by whole samples. The delay can change between two blocks, but then the signal jumps. */
template <typename Scalar, std::size_t MaximumDelay, std::size_t MaximumBlock>
class CDelayLine final {
  public:
    // Input and output can be the same block.
    void process(std::span<const Scalar> input, std::span<Scalar> output,
                 std::size_t delaySamples) noexcept {
        assert(delaySamples <= MaximumDelay && input.size() <= MaximumBlock);
        const auto start = mPosition;
        mPosition = writeRing(std::span<Scalar>{mRing}, start, input);
        readRing(std::span<const Scalar>{mRing},
                 start >= delaySamples ? start - delaySamples : start + mRing.size() - delaySamples,
                 output);
    }

    void reset() noexcept {
        mRing.fill(Scalar{0});
        mPosition = 0;
    }

  private:
    std::array<Scalar, MaximumDelay + MaximumBlock> mRing{};
    std::size_t mPosition{};
};
} // namespace NDspAtoms
