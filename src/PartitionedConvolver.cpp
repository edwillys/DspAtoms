#include "DspAtoms/PartitionedConvolver.h"

#include <algorithm>
#include <array>
#include <cassert>
#include <complex>
#include <cstddef>
#include <span>

namespace NDspAtoms {
namespace {
template <typename Scalar> Scalar* samples(tFftBuffer<Scalar>& buffer) noexcept {
    return reinterpret_cast<Scalar*>(buffer.data());
}

template <typename Scalar> std::span<Scalar> scratchSamples(tFftBuffer<Scalar>& buffer) noexcept {
    return {samples(buffer), buffer.size() * 2};
}

// Partitions keep all real parts before all imaginary parts. That way the multiplications need no
// shuffling, and vector instructions can run at full width.
template <typename Scalar>
void splitBins(std::span<const std::complex<Scalar>> bins, Scalar* split) noexcept {
    for (std::size_t bin = 0; bin < bins.size(); ++bin) {
        split[bin] = bins[bin].real();
        split[bins.size() + bin] = bins[bin].imag();
    }
}

/** Adds the products of several partitions at once, so the sum is loaded and stored less often. */
template <std::size_t Count, typename Scalar>
// NOLINTNEXTLINE(bugprone-easily-swappable-parameters) - The order of the factors does not matter.
void addProducts(std::span<Scalar> sum, const std::array<const Scalar*, Count>& inputs,
                 const std::array<const Scalar*, Count>& responses) noexcept {
    const auto bins = sum.size() / 2;
    auto* const real = sum.data();
    auto* const imaginary = sum.data() + bins;
    for (std::size_t bin = 0; bin < bins; ++bin) {
        auto realSum = real[bin];
        auto imaginarySum = imaginary[bin];
        for (std::size_t index = 0; index < Count; ++index) {
            const auto inputReal = inputs[index][bin];
            const auto inputImaginary = inputs[index][bins + bin];
            const auto responseReal = responses[index][bin];
            const auto responseImaginary = responses[index][bins + bin];
            realSum += inputReal * responseReal - inputImaginary * responseImaginary;
            imaginarySum += inputReal * responseImaginary + inputImaginary * responseReal;
        }
        real[bin] = realSum;
        imaginary[bin] = imaginarySum;
    }
}
} // namespace

template <typename Scalar>
CKernelPartitioner<Scalar>::CKernelPartitioner(std::size_t blockSize)
    : mPlan(blockSize * 2, PFFFT_REAL), mWork(blockSize + 1), mScratch(blockSize),
      mBlockSize(blockSize) {}

template <typename Scalar>
void CKernelPartitioner<Scalar>::transform(std::span<const Scalar> taps,
                                           std::span<std::complex<Scalar>> kernel) noexcept {
    const auto bins = mBlockSize + 1;
    const auto partitions = taps.size() / mBlockSize;
    assert(kernel.size() >= partitions * bins);
    for (std::size_t index = 0; index < partitions; ++index) {
        auto* block = samples(mWork);
        std::copy_n(taps.subspan(index * mBlockSize).begin(), mBlockSize, block);
        std::fill_n(block + mBlockSize, mBlockSize, Scalar{0});
        mPlan.transformReal(mWork, false, scratchSamples(mScratch));
        splitBins(std::span<const std::complex<Scalar>>{mWork},
                  reinterpret_cast<Scalar*>(kernel.data() + index * bins));
    }
}

template <typename Scalar>
CPartitionedConvolver<Scalar>::CPartitionedConvolver(std::size_t blockSize,
                                                     std::size_t maxPartitions,
                                                     std::size_t channels)
    : mPlan(blockSize * 2, PFFFT_REAL), mWork(blockSize + 1), mSum(2 * (blockSize + 1)),
      mScratch(blockSize), mHistory((blockSize + 1) * maxPartitions * channels),
      mPreviousInput(blockSize * channels), mBlockSize(blockSize), mMaxPartitions(maxPartitions) {}

template <typename Scalar> void CPartitionedConvolver<Scalar>::reset() noexcept {
    // Old partitions stay in memory, but nothing reads them until new input replaces them.
    mFilledPartitions = 0;
    std::ranges::fill(mPreviousInput, Scalar{0});
}

template <typename Scalar>
std::span<std::complex<Scalar>>
CPartitionedConvolver<Scalar>::partition(std::size_t channel, std::size_t index) noexcept {
    const auto bins = mBlockSize + 1;
    return std::span{mHistory}.subspan((channel * mMaxPartitions + index) * bins, bins);
}

template <typename Scalar> void CPartitionedConvolver<Scalar>::beginBlock() noexcept {
    // Newer partitions have lower indices, so a kernel runs forward through the history.
    mNewest = mNewest == 0 ? mMaxPartitions - 1 : mNewest - 1;
    mFilledPartitions = std::min(mFilledPartitions + 1, mMaxPartitions);
}

template <typename Scalar>
void CPartitionedConvolver<Scalar>::push(std::size_t channel,
                                         std::span<const Scalar> input) noexcept {
    assert(input.size() == mBlockSize);
    const auto previous = std::span{mPreviousInput}.subspan(channel * mBlockSize, mBlockSize);
    auto* block = samples(mWork);
    std::ranges::copy(previous, block);
    std::ranges::copy(input, block + mBlockSize);
    std::ranges::copy(input, previous.begin());
    mPlan.transformReal(mWork, false, scratchSamples(mScratch));
    splitBins(std::span<const std::complex<Scalar>>{mWork},
              reinterpret_cast<Scalar*>(partition(channel, mNewest).data()));
}

template <typename Scalar> void CPartitionedConvolver<Scalar>::clearSum() noexcept {
    std::ranges::fill(mSum, Scalar{0});
}

template <typename Scalar>
template <std::size_t Count>
void CPartitionedConvolver<Scalar>::addPartitions(std::size_t channel, std::size_t first,
                                                  const Scalar* kernel) noexcept {
    std::array<const Scalar*, Count> inputs, responses;
    for (std::size_t offset = 0; offset < Count; ++offset) {
        auto index = mNewest + first + offset;
        if (index >= mMaxPartitions)
            index -= mMaxPartitions;
        inputs[offset] = reinterpret_cast<const Scalar*>(partition(channel, index).data());
        responses[offset] = kernel + (first + offset) * mSum.size();
    }
    addProducts<Count, Scalar>(mSum, inputs, responses);
}

template <typename Scalar>
void CPartitionedConvolver<Scalar>::add(std::size_t channel,
                                        std::span<const std::complex<Scalar>> kernel) noexcept {
    constexpr std::size_t PARTITIONS_PER_PASS = 4;
    const auto count = std::min(kernel.size() / (mBlockSize + 1), mFilledPartitions);
    const auto* taps = reinterpret_cast<const Scalar*>(kernel.data());
    std::size_t index = 0;
    for (; index + PARTITIONS_PER_PASS <= count; index += PARTITIONS_PER_PASS)
        addPartitions<PARTITIONS_PER_PASS>(channel, index, taps);
    for (; index < count; ++index)
        addPartitions<1>(channel, index, taps);
}

template <typename Scalar>
void CPartitionedConvolver<Scalar>::writeSum(std::span<Scalar> output) noexcept {
    for (std::size_t bin = 0; bin < mWork.size(); ++bin)
        mWork[bin] = {mSum[bin], mSum[mWork.size() + bin]};
    mPlan.transformReal(mWork, true, scratchSamples(mScratch));
    std::copy_n(samples(mWork) + mBlockSize, mBlockSize, output.begin());
}

template class CKernelPartitioner<float>;
template class CKernelPartitioner<double>;
template class CPartitionedConvolver<float>;
template class CPartitionedConvolver<double>;
} // namespace NDspAtoms
