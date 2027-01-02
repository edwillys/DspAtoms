#pragma once

#include "DspAtoms/MultiTapDelay.h"

#include <array>
#include <cassert>
#include <cstddef>
#include <cstdint>
#include <span>

namespace NDspAtoms {
/**
 * An allpass around a long delay, which turns one echo into many. All frequencies keep their level.
 *
 * Blocks must not be longer than MAXIMUM_BLOCK or the delay.
 */
template <typename Scalar> class CDelayAllpass final {
  public:
    static constexpr std::size_t MAXIMUM_BLOCK = 64;

    // Allocates, unless it already had this length. The longest offset is for processMoving().
    void prepare(std::uint32_t delaySamples, std::uint32_t maximumOffsetSamples = 0);
    void reset() noexcept;
    // Between -1 and 1. The direct sound has this gain, and the first echo is always positive.
    void setGain(Scalar gain) noexcept;

    void process(std::span<Scalar> samples) noexcept;
    // Nested: the function changes the delayed samples in place. If it is an allpass too, the whole
    // stays one.
    template <typename Function>
    void process(std::span<Scalar> samples, Function&& inner) noexcept {
        assert(samples.size() <= MAXIMUM_BLOCK);
        std::array<Scalar, MAXIMUM_BLOCK> buffer;
        const auto delayed = std::span{buffer}.first(samples.size());
        mLine.read(mDelaySamples, delayed);
        inner(delayed);
        finish(samples, delayed);
    }
    // Modulated: each offset in samples is added to the delay.
    void processMoving(std::span<Scalar> samples, std::span<const Scalar> offsets) noexcept;
    // For taps. Read them before process().
    const CMultiTapDelay<Scalar>& line() const noexcept;

  private:
    void finish(std::span<Scalar> samples, std::span<const Scalar> delayed) noexcept;

    CMultiTapDelay<Scalar> mLine;
    std::uint32_t mDelaySamples{};
    Scalar mGain{};
};

extern template class CDelayAllpass<float>;
extern template class CDelayAllpass<double>;
} // namespace NDspAtoms
