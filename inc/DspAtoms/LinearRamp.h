#pragma once

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <span>

namespace NDspAtoms {
/** Long enough to hide a change of a gain. */
template <typename Scalar> inline constexpr auto DEFAULT_RAMP_SECONDS = static_cast<Scalar>(0.02);

/** Moves a value to its target in equal steps, and ends exactly on it. */
template <typename Scalar> class CLinearRamp final {
  public:
    explicit CLinearRamp(Scalar value = Scalar{}) noexcept;
    // Starts from the current value. Without samples, the value changes at once.
    void setTarget(Scalar target, std::uint32_t sampleCount) noexcept;
    // The same, but the same target again changes nothing, also during the ramp.
    void glideTo(Scalar target, std::uint32_t sampleCount) noexcept;
    void finish() noexcept;
    // Writes the next values. After the target, they repeat it.
    void advance(std::span<Scalar> values) noexcept;
    // Advances by up to this many samples, but not past the target. Calls the function with the
    // start and the values of each part, and returns the samples so far. The others can use
    // value().
    template <typename Function>
    std::size_t advanceInParts(std::size_t sampleCount, Function&& function) noexcept {
        constexpr std::size_t PART_SAMPLES = 64;
        std::array<Scalar, PART_SAMPLES> buffer;
        const auto rampSamples = std::min<std::size_t>(sampleCount, mRemaining);
        for (std::size_t start = 0; start < rampSamples; start += PART_SAMPLES) {
            const auto values =
                std::span{buffer}.first(std::min(PART_SAMPLES, rampSamples - start));
            advance(values);
            function(start, std::span<const Scalar>{values});
        }
        return rampSamples;
    }
    Scalar value() const noexcept;
    Scalar target() const noexcept;
    std::uint32_t remainingSamples() const noexcept;

  private:
    Scalar mValue{};
    Scalar mTarget{};
    Scalar mStep{};
    std::uint32_t mRemaining{};
};

extern template class CLinearRamp<float>;
extern template class CLinearRamp<double>;
} // namespace NDspAtoms
