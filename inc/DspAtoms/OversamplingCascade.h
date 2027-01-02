#pragma once

#include "DspAtoms/Oversampler.h"

#include <array>
#include <cstddef>
#include <cstdint>
#include <span>

namespace NDspAtoms {
/**
 * Raises the sample rate by 1, 2, 4, or 8, and lowers it again. The first doubling uses the steep
 * filter, which keeps everything up to 20 kHz. The others have room for the short one.
 */
template <typename Scalar> class COversamplingCascade final {
  public:
    static constexpr std::uint32_t STAGE_COUNT = 3;
    static constexpr std::uint32_t MAX_FACTOR = 1U << STAGE_COUNT;
    // Longest block at the lower rate.
    static constexpr std::size_t MAX_BLOCK_SAMPLES =
        CHalfBandOversampler<Scalar>::MAX_BLOCK_SAMPLES;

    // One of the factors above. Also clears the history.
    void setFactor(std::uint32_t factor) noexcept;
    void reset() noexcept;
    std::uint32_t factor() const noexcept;
    // Of a round trip, at the lower rate.
    std::uint32_t latencySamples() const noexcept;

    // The result can be changed in place. It is valid until the next call.
    std::span<Scalar> upsample(std::span<const Scalar> low) noexcept;
    // Lowers the rate of the block that upsample() returned.
    void downsample(std::span<Scalar> low) noexcept;

  private:
    using tFirstStage = CHalfBandOversampler<Scalar, STEEP_HALF_BAND_LENGTH>;
    using tNextStage = CHalfBandOversampler<Scalar, SHORT_HALF_BAND_LENGTH>;

    // Holds one block for each rate, one after the other. This is the block of a rate.
    std::span<Scalar> blockAt(std::uint32_t stage, std::size_t lowSamples) noexcept;

    std::uint32_t mStages{};
    tFirstStage mFirst;
    std::array<tNextStage, STAGE_COUNT - 1> mNext;
    std::array<Scalar, MAX_BLOCK_SAMPLES * (2 * MAX_FACTOR - 1)> mSamples{};
};

extern template class COversamplingCascade<float>;
extern template class COversamplingCascade<double>;
} // namespace NDspAtoms
