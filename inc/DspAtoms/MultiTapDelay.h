#pragma once

#include <cstddef>
#include <cstdint>
#include <span>
#include <vector>

namespace NDspAtoms {
/**
 * A long delay line that can be read at many places.
 *
 * It is made for feedback, so each block is first read and then written. A delay therefore must not
 * be shorter than the block.
 */
template <typename Scalar> class CMultiTapDelay final {
  public:
    // Allocates, unless it already had this length. Forgets the signal.
    void prepare(std::uint32_t maximumDelaySamples);
    void reset() noexcept;

    // The delayed samples for the block that is written next.
    void read(std::uint32_t delaySamples, std::span<Scalar> output) const noexcept;
    // One delay for each sample, also between whole samples, with cubic interpolation. From one
    // sample more than the block to the maximum.
    void readMoving(std::span<const Scalar> delaysSamples, std::span<Scalar> output) const noexcept;
    void write(std::span<const Scalar> input) noexcept;

  private:
    // The length is a power of two, so that a mask wraps the positions.
    std::vector<Scalar> mRing{Scalar{0}};
    std::size_t mPosition{}; // Of the next sample that is written.
};

extern template class CMultiTapDelay<float>;
extern template class CMultiTapDelay<double>;
} // namespace NDspAtoms
