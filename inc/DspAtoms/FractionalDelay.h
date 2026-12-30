#pragma once

#include <array>
#include <cstddef>
#include <cstdint>
#include <span>

namespace NDspAtoms {
// Delays a signal by a fraction of a sample with six-point Lagrange interpolation. It is
// transparent for content well below Nyquist, so run it on oversampled audio.
template <typename Scalar> class CFractionalDelay final {
  public:
    static constexpr std::uint32_t MINIMUM_DELAY_SAMPLES = 2;
    static constexpr std::uint32_t MAXIMUM_DELAY_SAMPLES = 120;

    // Moves linearly to the given delay during this call.
    void process(std::span<Scalar> samples, Scalar delaySamples) noexcept;
    // The next call starts at its own delay instead of moving there.
    void reset() noexcept;

  private:
    static constexpr std::size_t TAP_COUNT = 6;
    static constexpr std::size_t HISTORY_SAMPLES = 128, BLOCK_SAMPLES = 128;
    // Changes below this are inaudible and do not need a new interpolation per sample.
    static constexpr Scalar STEADY_TOLERANCE = static_cast<Scalar>(0.00001);
    using tTaps = std::array<Scalar, TAP_COUNT>;

    struct sPosition {
        std::size_t mFirstTap;
        tTaps mTaps;
    };

    static sPosition makePosition(Scalar delaySamples) noexcept;
    void readSteady(std::span<Scalar> output) const noexcept;
    void readMoving(std::span<Scalar> output, Scalar step) noexcept;

    // The last samples before a block, then the block itself, oldest first.
    std::array<Scalar, HISTORY_SAMPLES + BLOCK_SAMPLES> mSamples{};
    Scalar mDelaySamples{};
    bool mStarted{};
};

extern template class CFractionalDelay<float>;
extern template class CFractionalDelay<double>;
} // namespace NDspAtoms
