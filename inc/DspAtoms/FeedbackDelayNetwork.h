#pragma once

#include "DspAtoms/DampingFilter.h"
#include "DspAtoms/MultiTapDelay.h"

#include <array>
#include <cstddef>
#include <cstdint>
#include <span>
#include <vector>

namespace NDspAtoms {
/** How long the sound takes to fall by 60 dB. */
template <typename Scalar> struct sDecayTimes {
    Scalar mLowSeconds;  // At 0 Hz.
    Scalar mHighSeconds; // At half the sample rate. Not longer than the other.
};

/** A stereo reverb from delay lines that all feed each other. */
template <typename Scalar> class CFeedbackDelayNetwork final {
  public:
    static constexpr std::size_t CHANNELS = 2;

    // Allocates, unless it already had these delays. Their number is a power of two, at least 2,
    // and they are best without common factors. Keeps the decay.
    void prepare(Scalar sampleRateHz, std::span<const std::uint32_t> delaysSamples);
    // Also before prepare(). Applies at once. It is audible as a click only if it is a
    // large step.
    void setDecay(sDecayTimes<Scalar> times) noexcept;
    // Replaces the samples with the reverb alone. Any block length.
    void process(std::span<Scalar* const> channels, std::uint32_t sampleCount) noexcept;
    void reset() noexcept;

  private:
    static constexpr std::size_t MAXIMUM_BLOCK = 64;
    using tBlock = std::array<Scalar, MAXIMUM_BLOCK>;

    struct sLine {
        CMultiTapDelay<Scalar> mDelay;
        CDampingFilter<Scalar> mDamping;
        std::uint32_t mDelaySamples{};
        Scalar mGain{};
        Scalar mOutputGain{};
        tBlock mSamples{};
    };

    void mixLines(std::size_t count) noexcept;
    void processBlock(const std::array<std::span<Scalar>, CHANNELS>& channels) noexcept;

    Scalar mSampleRateHz{};
    sDecayTimes<Scalar> mDecay{Scalar{1}, Scalar{1}};
    Scalar mMixGain{}; // So that mixLines() keeps the energy.
    std::vector<sLine> mLines;
    std::uint32_t mBlockSamples{}; // Not longer than the shortest delay.
};

extern template class CFeedbackDelayNetwork<float>;
extern template class CFeedbackDelayNetwork<double>;
} // namespace NDspAtoms
