#pragma once

#include "DspAtoms/Fft.h"

#include <complex>
#include <cstddef>
#include <span>
#include <vector>

namespace NDspAtoms {
/** Splits an FIR kernel into blocks and transforms them for CPartitionedConvolver. */
template <typename Scalar> class CKernelPartitioner final {
  public:
    explicit CKernelPartitioner(std::size_t blockSize);
    // The tap count is a multiple of the block size; every block needs blockSize + 1 bins. Their
    // order suits CPartitionedConvolver only.
    void transform(std::span<const Scalar> taps, std::span<std::complex<Scalar>> kernel) noexcept;

  private:
    CFftPlan<Scalar> mPlan;
    tFftBuffer<Scalar> mWork;
    tFftBuffer<Scalar> mScratch;
    std::size_t mBlockSize;
};

/**
 * Uniformly partitioned overlap-save convolution. The work per block stays small for long kernels,
 * and every block can use another kernel.
 */
template <typename Scalar> class CPartitionedConvolver final {
  public:
    CPartitionedConvolver(std::size_t blockSize, std::size_t maxPartitions, std::size_t channels);

    void reset() noexcept;
    // Start a block, push one input block for each channel, then convolve.
    void beginBlock() noexcept;
    void push(std::size_t channel, std::span<const Scalar> input) noexcept;
    void clearSum() noexcept;
    void add(std::size_t channel, std::span<const std::complex<Scalar>> kernel) noexcept;
    void writeSum(std::span<Scalar> output) noexcept;

  private:
    std::span<std::complex<Scalar>> partition(std::size_t channel, std::size_t index) noexcept;
    template <std::size_t Count>
    void addPartitions(std::size_t channel, std::size_t first, const Scalar* kernel) noexcept;

    CFftPlan<Scalar> mPlan;
    tFftBuffer<Scalar> mWork;
    std::vector<Scalar> mSum;
    tFftBuffer<Scalar> mScratch;
    tFftBuffer<Scalar> mHistory;
    std::vector<Scalar> mPreviousInput;
    std::size_t mBlockSize;
    std::size_t mMaxPartitions;
    std::size_t mNewest{};
    std::size_t mFilledPartitions{};
};

extern template class CKernelPartitioner<float>;
extern template class CKernelPartitioner<double>;
extern template class CPartitionedConvolver<float>;
extern template class CPartitionedConvolver<double>;
} // namespace NDspAtoms
