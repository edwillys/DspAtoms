#pragma once

#include <cstdint>
#include <span>

namespace NDspAtoms {
/** Moves a value to its target in equal steps, and ends exactly on it. */
template <typename Scalar> class CLinearRamp final {
  public:
    explicit CLinearRamp(Scalar value = Scalar{}) noexcept;
    // Starts from the current value. Without samples, the value changes at once.
    void setTarget(Scalar target, std::uint32_t sampleCount) noexcept;
    void finish() noexcept;
    // Writes the next values. After the target, they repeat it.
    void advance(std::span<Scalar> values) noexcept;
    Scalar value() const noexcept;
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
