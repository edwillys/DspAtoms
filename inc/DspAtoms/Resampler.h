#pragma once

#include <cstddef>
#include <cstdint>
#include <span>
#include <vector>

namespace NDspAtoms {
/** Output rate divided by input rate, from 1/4 to 4. */
struct sResamplingRatio {
    std::uint32_t mUp = 1;
    std::uint32_t mDown = 1;
};

/**
 * Changes the sample rate by a ratio of small whole numbers, with a linear-phase filter.
 *
 * Up to 0.4535 of the lower sample rate (20 kHz at 44.1 kHz) the response is flat. From half of the
 * lower rate on, images and aliases are at least 100 dB down.
 *
 * It is not an atom, because its output has another length than its input.
 */
template <typename Scalar> class CResampler final {
  public:
    static constexpr std::uint32_t MAX_FACTOR = 4;

    // Designs the filter and allocates, so call it outside the audio callback. Both factors are
    // from 1 to MAX_FACTOR.
    explicit CResampler(sResamplingRatio ratio, std::uint32_t channelCount = 1);

    // How many samples the next process() writes. Blocks of the same length can differ by one.
    std::uint32_t outputCount(std::uint32_t inputCount) const noexcept;
    // For allocating output buffers: the most that a block of this length can give.
    std::uint32_t maximumOutputCount(std::uint32_t inputCount) const noexcept;
    // Any block length. Returns the number of samples written to each output channel. The outputs
    // must not overlap the inputs.
    std::uint32_t process(std::span<const Scalar* const> input, std::uint32_t inputCount,
                          std::span<Scalar* const> output) noexcept;
    void reset() noexcept;

    // Always whole numbers. Both are the same time.
    std::uint32_t latencyInputSamples() const noexcept;
    std::uint32_t latencyOutputSamples() const noexcept;

  private:
    static constexpr std::uint32_t MAX_CHUNK_SAMPLES = 64;

    /** Where the next output sample is: after an input sample, and which part of the filter. */
    struct sPosition {
        std::uint32_t mInput{};
        std::uint32_t mPhase{};
    };

    void designFilter(std::uint32_t halfLength);
    std::uint32_t processChunk(std::span<const Scalar* const> input, std::uint32_t start,
                               std::uint32_t inputCount, std::span<Scalar* const> output,
                               std::uint32_t written) noexcept;
    sPosition filterChannel(const Scalar* history, std::span<Scalar> output) const noexcept;
    Scalar filterSample(const Scalar* oldest, std::uint32_t phase) const noexcept;

    std::uint32_t mUp;
    std::uint32_t mDown;
    // One step to the next output sample.
    sPosition mStep;
    std::uint32_t mHalfLength{};
    std::uint32_t mTapsPerPhase{};
    // For each phase, the taps from the oldest to the newest input sample.
    std::vector<Scalar> mTaps;
    // For each channel, the last samples before a chunk, then the chunk.
    std::size_t mHistoryStride{};
    std::vector<Scalar> mHistory;
    sPosition mNext;
};

extern template class CResampler<float>;
extern template class CResampler<double>;
} // namespace NDspAtoms
