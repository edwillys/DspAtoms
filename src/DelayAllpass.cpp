#include "DspAtoms/DelayAllpass.h"

#include <array>
#include <cassert>
#include <cstddef>
#include <cstdint>
#include <span>

namespace NDspAtoms {
template <typename Scalar>
// NOLINTNEXTLINE(bugprone-easily-swappable-parameters) - The offset has a default.
void CDelayAllpass<Scalar>::prepare(std::uint32_t delaySamples,
                                    std::uint32_t maximumOffsetSamples) {
    mDelaySamples = delaySamples;
    mLine.prepare(delaySamples + maximumOffsetSamples);
}

template <typename Scalar> void CDelayAllpass<Scalar>::reset() noexcept {
    mLine.reset();
}

template <typename Scalar> void CDelayAllpass<Scalar>::setGain(Scalar gain) noexcept {
    mGain = gain;
}

template <typename Scalar> void CDelayAllpass<Scalar>::process(std::span<Scalar> samples) noexcept {
    process(samples, [](std::span<Scalar>) {});
}

template <typename Scalar>
void CDelayAllpass<Scalar>::processMoving(std::span<Scalar> samples,
                                          std::span<const Scalar> offsets) noexcept {
    assert(samples.size() <= MAXIMUM_BLOCK && offsets.size() == samples.size());
    std::array<Scalar, MAXIMUM_BLOCK> delays;
    for (std::size_t sample = 0; sample < samples.size(); ++sample)
        delays[sample] = static_cast<Scalar>(mDelaySamples) + offsets[sample];
    std::array<Scalar, MAXIMUM_BLOCK> delayed;
    mLine.readMoving(std::span{delays}.first(samples.size()),
                     std::span{delayed}.first(samples.size()));
    finish(samples, std::span{delayed}.first(samples.size()));
}

template <typename Scalar>
const CMultiTapDelay<Scalar>& CDelayAllpass<Scalar>::line() const noexcept {
    return mLine;
}

template <typename Scalar>
void CDelayAllpass<Scalar>::finish(std::span<Scalar> samples,
                                   std::span<const Scalar> delayed) noexcept {
    std::array<Scalar, MAXIMUM_BLOCK> stored;
    for (std::size_t sample = 0; sample < samples.size(); ++sample) {
        stored[sample] = samples[sample] - mGain * delayed[sample];
        samples[sample] = delayed[sample] + mGain * stored[sample];
    }
    mLine.write(std::span<const Scalar>{stored}.first(samples.size()));
}

template class CDelayAllpass<float>;
template class CDelayAllpass<double>;
} // namespace NDspAtoms
