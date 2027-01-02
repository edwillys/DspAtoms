#pragma once

#include <cstdint>
#include <span>

namespace NDspAtoms {
/** A slow sine from -1 to 1. */
template <typename Scalar> class CSineModulator final {
  public:
    // The phase is a share of the period, such as 0.25 for a cosine.
    void prepare(Scalar sampleRateHz, Scalar frequencyHz, Scalar phase) noexcept;
    void process(std::span<Scalar> values) noexcept;
    // Also the same sine a quarter of a period ahead, for little more than the cost of one.
    void process(std::span<Scalar> values, std::span<Scalar> valuesAhead) noexcept;

  private:
    void turn() noexcept;
    void correctSize() noexcept;

    // A point on the unit circle, and the turn for one sample.
    Scalar mCosine{1};
    Scalar mSine{};
    Scalar mStepCosine{1};
    Scalar mStepSine{};
};

/** Glides smoothly from one random value between -1 and 1 to the next. */
template <typename Scalar> class CRandomModulator final {
  public:
    // The same seed gives the same values. Starts from 0.
    void prepare(Scalar sampleRateHz, Scalar valuesPerSecond, std::uint32_t seed) noexcept;
    void process(std::span<Scalar> values) noexcept;

  private:
    void startGlide() noexcept;

    std::uint32_t mRandom{};
    std::uint32_t mGlideSamples{1};
    std::uint32_t mPosition{}; // In the glide.
    Scalar mFrom{};
    Scalar mTo{};
};

extern template class CSineModulator<float>;
extern template class CSineModulator<double>;
extern template class CRandomModulator<float>;
extern template class CRandomModulator<double>;
} // namespace NDspAtoms
