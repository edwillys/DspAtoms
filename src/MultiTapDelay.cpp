#include "DspAtoms/MultiTapDelay.h"

#include "DspAtoms/RingBuffer.h"

#include <algorithm>
#include <bit>
#include <cassert>
#include <cstddef>
#include <cstdint>
#include <span>

namespace NDspAtoms {
namespace {
// The cubic interpolation reads up to two samples past the delay.
constexpr std::size_t INTERPOLATION_SAMPLES = 3;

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
    mRing.resize(std::bit_ceil(maximumDelaySamples + INTERPOLATION_SAMPLES));
    reset();
}

template <typename Scalar> void CMultiTapDelay<Scalar>::reset() noexcept {
    std::ranges::fill(mRing, Scalar{0});
    mPosition = 0;
}

template <typename Scalar>
void CMultiTapDelay<Scalar>::read(std::uint32_t delaySamples,
                                  std::span<Scalar> output) const noexcept {
    assert(delaySamples >= output.size() && delaySamples <= mRing.size());
    readRing(std::span<const Scalar>{mRing}, (mPosition - delaySamples) & (mRing.size() - 1),
             output);
}

template <typename Scalar>
void CMultiTapDelay<Scalar>::readMoving(std::span<const Scalar> delaysSamples,
                                        std::span<Scalar> output) const noexcept {
    assert(delaysSamples.size() == output.size());
    const auto mask = mRing.size() - 1;
    for (std::size_t sample = 0; sample < output.size(); ++sample) {
        const auto delay = delaysSamples[sample];
        const auto whole = static_cast<std::uint32_t>(delay);
        const auto position = mPosition + sample - whole;
        output[sample] = interpolate(mRing[(position + 1) & mask], mRing[position & mask],
                                     mRing[(position - 1) & mask], mRing[(position - 2) & mask],
                                     delay - static_cast<Scalar>(whole));
    }
}

template <typename Scalar>
void CMultiTapDelay<Scalar>::write(std::span<const Scalar> input) noexcept {
    mPosition = writeRing(std::span<Scalar>{mRing}, mPosition, input);
}

template class CMultiTapDelay<float>;
template class CMultiTapDelay<double>;
} // namespace NDspAtoms
