#pragma once

#include "DspAtoms/Resampler.h"

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <span>

namespace NDspAtoms {
/** The ratio that CResampler can do and that leads closest to the wanted rate. */
template <typename Scalar>
sResamplingRatio nearestRatio(Scalar sampleRateHz, Scalar wantedRateHz) noexcept;

/** Runs a stereo process at another sample rate. Each block has as many samples after it. */
template <typename Scalar> class CRateBridge final {
  public:
    static constexpr std::uint32_t CHANNELS = 2;

    // Allocates if the ratio is another than before. Forgets the signal.
    void prepare(sResamplingRatio ratio);
    void reset() noexcept;
    // Of both resamplers, at the outer rate. Equal rates have none.
    std::uint32_t latencySamples() const noexcept;
    // The same time at the inner rate.
    std::uint32_t innerLatencySamples() const noexcept;

    // Any block length. Calls inner(channels, sampleCount) one or more times at the other rate,
    // where it replaces the samples. At equal rates, these are the samples of the channels.
    template <typename Function>
    void process(std::span<Scalar* const> channels, std::uint32_t sampleCount,
                 Function&& inner) noexcept {
        if (mRatio.mUp == mRatio.mDown) {
            inner(channels, sampleCount);
            return;
        }
        const std::array innerChannels{mInner[0].data(), mInner[1].data()};
        for (std::uint32_t start = 0; start < sampleCount; start += MAX_CHUNK_SAMPLES) {
            const auto count = std::min(sampleCount - start, MAX_CHUNK_SAMPLES);
            const std::array chunk{channels[0] + start, channels[1] + start};
            const auto innerCount = enter(chunk, count);
            inner(std::span<Scalar* const>{innerChannels}, innerCount);
            leave(innerCount, chunk, count);
        }
    }

  private:
    static constexpr std::uint32_t MAX_CHUNK_SAMPLES = 64;
    static constexpr std::size_t INNER_SAMPLES =
        std::size_t{MAX_CHUNK_SAMPLES} * CResampler<Scalar>::MAX_FACTOR;
    // A block can come back a few samples longer. They wait for the next one.
    static constexpr std::size_t OUTER_SAMPLES =
        MAX_CHUNK_SAMPLES + std::size_t{3} * CResampler<Scalar>::MAX_FACTOR;
    using tChannels = std::array<Scalar*, CHANNELS>;

    std::uint32_t enter(const tChannels& input, std::uint32_t count) noexcept;
    void leave(std::uint32_t innerCount, const tChannels& output, std::uint32_t count) noexcept;

    sResamplingRatio mRatio;
    CResampler<Scalar> mEnter{sResamplingRatio{}, CHANNELS};
    CResampler<Scalar> mLeave{sResamplingRatio{}, CHANNELS};
    std::array<std::array<Scalar, INNER_SAMPLES>, CHANNELS> mInner{};
    std::array<std::array<Scalar, OUTER_SAMPLES>, CHANNELS> mOuter{};
    std::uint32_t mWaiting{}; // Samples at the start of mOuter.
};

extern template sResamplingRatio nearestRatio<float>(float, float) noexcept;
extern template sResamplingRatio nearestRatio<double>(double, double) noexcept;
extern template class CRateBridge<float>;
extern template class CRateBridge<double>;
} // namespace NDspAtoms
