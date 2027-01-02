#include "DspAtoms/MultiTapDelay.h"

#include "DspAtoms/RingBuffer.h"

#include <algorithm>
#include <cassert>
#include <cstddef>
#include <cstdint>
#include <span>

namespace NDspAtoms {
namespace {
// The cubic interpolation reads up to two samples past the delay, and one before it.
constexpr std::size_t SAMPLES_PAST = 2, INTERPOLATION_SAMPLES = 3;

/** A cubic through four samples in equal steps. The position is from the second to the third. */
template <typename Scalar>
Scalar interpolate(Scalar first, Scalar second, Scalar third, Scalar fourth,
                   Scalar position) noexcept {
    constexpr auto HALF = Scalar{1} / Scalar{2};
    constexpr auto SIXTH = Scalar{1} / Scalar{6};
    const auto before = position + Scalar{1};
    const auto after = position - Scalar{1};
    const auto last = position - Scalar{2};
    return SIXTH * position * after * (before * fourth - last * first) +
           HALF * before * last * (after * second - position * third);
}
} // namespace

template <typename Scalar> void CMultiTapDelay<Scalar>::prepare(std::uint32_t maximumDelaySamples) {
    mLength = maximumDelaySamples + INTERPOLATION_SAMPLES;
    mSamples.resize(mLength + INTERPOLATION_SAMPLES);
    reset();
}

template <typename Scalar> void CMultiTapDelay<Scalar>::reset() noexcept {
    std::ranges::fill(mSamples, Scalar{0});
    mPosition = 0;
}

template <typename Scalar> std::span<const Scalar> CMultiTapDelay<Scalar>::ring() const noexcept {
    return std::span{mSamples}.first(mLength);
}

template <typename Scalar>
std::size_t CMultiTapDelay<Scalar>::positionOf(std::size_t delaySamples) const noexcept {
    return mPosition >= delaySamples ? mPosition - delaySamples
                                     : mPosition + mLength - delaySamples;
}

template <typename Scalar>
void CMultiTapDelay<Scalar>::read(std::uint32_t delaySamples,
                                  std::span<Scalar> output) const noexcept {
    assert(delaySamples >= output.size() && delaySamples <= mLength);
    readRing(ring(), positionOf(delaySamples), output);
}

template <typename Scalar>
void CMultiTapDelay<Scalar>::readAdding(std::uint32_t delaySamples, Scalar gain,
                                        std::span<Scalar> output) const noexcept {
    assert(delaySamples >= output.size() && delaySamples <= mLength);
    addRing(ring(), positionOf(delaySamples), gain, output);
}

template <typename Scalar>
void CMultiTapDelay<Scalar>::readMoving(std::span<const Scalar> delaysSamples,
                                        std::span<Scalar> output) const noexcept {
    assert(delaysSamples.size() == output.size());
    for (std::size_t sample = 0; sample < output.size(); ++sample) {
        const auto delay = delaysSamples[sample];
        const auto whole = static_cast<std::uint32_t>(delay);
        // From the oldest of the four samples on, they are next to each other.
        const auto oldest = std::span{mSamples}.subspan(positionOf(whole + SAMPLES_PAST - sample));
        output[sample] = interpolate(oldest[INTERPOLATION_SAMPLES], oldest[SAMPLES_PAST], oldest[1],
                                     oldest[0], delay - static_cast<Scalar>(whole));
    }
}

template <typename Scalar>
void CMultiTapDelay<Scalar>::write(std::span<const Scalar> input) noexcept {
    mPosition = writeRing(std::span{mSamples}.first(mLength), mPosition, input);
    std::copy_n(mSamples.begin(), INTERPOLATION_SAMPLES,
                mSamples.begin() + static_cast<std::ptrdiff_t>(mLength));
}

template class CMultiTapDelay<float>;
template class CMultiTapDelay<double>;
} // namespace NDspAtoms
