#pragma once

#include <array>
#include <cstddef>
#include <span>

namespace NDspAtoms {
// Half length of the general-purpose half-band filter, in samples at the doubled rate.
inline constexpr std::size_t STANDARD_HALF_BAND_LENGTH = 16;
// A steep half-band for transparent processing, and a short one for the stage above it.
inline constexpr std::size_t STEEP_HALF_BAND_LENGTH = 48;
inline constexpr std::size_t SHORT_HALF_BAND_LENGTH = 8;

// Doubles and halves the sample rate with a linear-phase half-band filter. One round
// trip delays the signal by HalfLength samples at the lower rate.
template <typename Scalar, std::size_t HalfLength = STANDARD_HALF_BAND_LENGTH>
class CHalfBandOversampler final {
  public:
    static constexpr std::size_t HALF_LENGTH = HalfLength;
    static constexpr std::size_t LATENCY_2X_SAMPLES = HALF_LENGTH;
    static constexpr std::size_t LATENCY_4X_SAMPLES = LATENCY_2X_SAMPLES * 3 / 2;

    // Longest block at the lower rate.
    static constexpr std::size_t MAX_BLOCK_SAMPLES = 64;

    // The high-rate block holds two samples for each low-rate one.
    void upsample2x(std::span<const Scalar> low, std::span<Scalar> high) noexcept;
    void downsample2x(std::span<const Scalar> high, std::span<Scalar> low) noexcept;
    void reset() noexcept;

  private:
    using tBlock = std::array<Scalar, MAX_BLOCK_SAMPLES>;

    // The last samples before a block, then the block itself, oldest first.
    template <std::size_t Size> struct sHistory {
        std::array<Scalar, Size + MAX_BLOCK_SAMPLES> mSamples{};
        Scalar* block() noexcept;
        void advance(std::size_t blockSize) noexcept;
    };

    // Sums the tap pairs around the centre for every sample of a block.
    static void filterOddTaps(const Scalar* newest, std::span<Scalar> output) noexcept;

    sHistory<HALF_LENGTH - 1> mUpHistory{};
    sHistory<HALF_LENGTH / 2> mEvenHistory{};
    sHistory<HALF_LENGTH> mOddHistory{};
};

extern template class CHalfBandOversampler<float>;
extern template class CHalfBandOversampler<double>;
extern template class CHalfBandOversampler<float, STEEP_HALF_BAND_LENGTH>;
extern template class CHalfBandOversampler<double, STEEP_HALF_BAND_LENGTH>;
extern template class CHalfBandOversampler<float, SHORT_HALF_BAND_LENGTH>;
extern template class CHalfBandOversampler<double, SHORT_HALF_BAND_LENGTH>;
} // namespace NDspAtoms
