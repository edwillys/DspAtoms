#include "DspAtoms/Oversampler.h"

#include <algorithm>
#include <array>
#include <cassert>
#include <cstddef>
#include <span>

namespace NDspAtoms {
namespace {
// Equiripple half-band filters. Only one side's odd taps are stored; the centre tap is 0.5
// and the other even taps are zero. Band edges are fractions of the doubled rate.
template <std::size_t HalfLength> constexpr std::array<double, HalfLength / 2> ODD_TAPS{};

// Passband to 0.208 (20 kHz at 96 kHz).
template <>
constexpr std::array ODD_TAPS<STANDARD_HALF_BAND_LENGTH>{
    -0.0039329459975356897, 0.006581741195741949, -0.011851182230631486, 0.01989157825708705,
    -0.03240489648562507,   0.053730218764424756, -0.099890693326096999, 0.31619537180341473};

// Passband to 0.2268 (20 kHz at 88.2 kHz) with 0.0013 dB ripple.
template <>
constexpr std::array ODD_TAPS<STEEP_HALF_BAND_LENGTH>{
    -0.000142295752490448,  0.00018942676847236623, -0.0003107687812218381, 0.00047907056462972736,
    -0.0007052394248844506, 0.0010022263374220765,  -0.0013840148065469753, 0.001867071131663409,
    -0.0024696612450217197, 0.0032128855023986526,  -0.004121813331350685,  0.005226641748617894,
    -0.006565377136937289,  0.008187575681234922,   -0.010161120666296666,  0.01258381637088122,
    -0.015603958781124201,  0.0194606406744659,     -0.02456771248307134,   0.0317099032420534,
    -0.042575092985608465,  0.06156336075997798,    -0.10483244927022956,   0.31788431509609955};

// Passband to 0.125 with 0.0021 dB ripple.
template <>
constexpr std::array ODD_TAPS<SHORT_HALF_BAND_LENGTH>{-0.0037376557326080305, 0.020569894870083736,
                                                      -0.0723219047068636, 0.3053704736254278};
} // namespace

template <typename Scalar, std::size_t HalfLength>
template <std::size_t Size>
Scalar* CHalfBandOversampler<Scalar, HalfLength>::sHistory<Size>::block() noexcept {
    return mSamples.data() + Size;
}

template <typename Scalar, std::size_t HalfLength>
template <std::size_t Size>
void CHalfBandOversampler<Scalar, HalfLength>::sHistory<Size>::advance(
    std::size_t blockSize) noexcept {
    std::copy_n(mSamples.data() + blockSize, Size, mSamples.data());
}

template <typename Scalar, std::size_t HalfLength>
void CHalfBandOversampler<Scalar, HalfLength>::filterOddTaps(const Scalar* newest,
                                                             std::span<Scalar> output) noexcept {
    // Neighbouring samples need the same taps, so the compiler can compute several at once.
    // Four tap pairs per pass keep the running sum in a register.
    constexpr auto& TAPS = ODD_TAPS<HalfLength>;
    constexpr std::size_t PAIRS_PER_PASS = 4;
    static_assert(TAPS.size() % PAIRS_PER_PASS == 0);
    std::ranges::fill(output, Scalar{0});
    for (std::size_t tap = 0; tap < TAPS.size(); tap += PAIRS_PER_PASS) {
        const auto* recent = newest - tap;
        const auto* old = newest - (HALF_LENGTH - 1) + tap;
        std::array<Scalar, PAIRS_PER_PASS> gains;
        for (std::size_t pair = 0; pair < PAIRS_PER_PASS; ++pair)
            gains[pair] = static_cast<Scalar>(TAPS[tap + pair]);
        for (std::size_t sample = 0; sample < output.size(); ++sample, ++recent, ++old) {
            auto sum = output[sample];
            for (std::size_t pair = 0; pair < PAIRS_PER_PASS; ++pair)
                sum += gains[pair] * (*(recent - pair) + old[pair]);
            output[sample] = sum;
        }
    }
}

template <typename Scalar, std::size_t HalfLength>
void CHalfBandOversampler<Scalar, HalfLength>::upsample2x(std::span<const Scalar> low,
                                                          std::span<Scalar> high) noexcept {
    assert(low.size() <= MAX_BLOCK_SAMPLES && high.size() == 2 * low.size());
    auto* const block = mUpHistory.block();
    std::ranges::copy(low, block);
    tBlock odd;
    filterOddTaps(block, std::span<Scalar>{odd}.first(low.size()));
    const auto* const centre = block - HALF_LENGTH / 2;
    for (std::size_t sample = 0; sample < low.size(); ++sample) {
        high[2 * sample] = centre[sample];
        high[2 * sample + 1] = Scalar{2} * odd[sample];
    }
    mUpHistory.advance(low.size());
}

template <typename Scalar, std::size_t HalfLength>
void CHalfBandOversampler<Scalar, HalfLength>::downsample2x(std::span<const Scalar> high,
                                                            std::span<Scalar> low) noexcept {
    assert(low.size() <= MAX_BLOCK_SAMPLES && high.size() == 2 * low.size());
    constexpr auto CENTRE_TAP = Scalar{0.5};
    auto* const even = mEvenHistory.block();
    auto* const odd = mOddHistory.block();
    for (std::size_t sample = 0; sample < low.size(); ++sample) {
        even[sample] = high[2 * sample];
        odd[sample] = high[2 * sample + 1];
    }
    filterOddTaps(odd - 1, low);
    const auto* const centre = even - HALF_LENGTH / 2;
    for (std::size_t sample = 0; sample < low.size(); ++sample)
        low[sample] += CENTRE_TAP * centre[sample];
    mEvenHistory.advance(low.size());
    mOddHistory.advance(low.size());
}

template <typename Scalar, std::size_t HalfLength>
void CHalfBandOversampler<Scalar, HalfLength>::reset() noexcept {
    mUpHistory = {};
    mEvenHistory = {};
    mOddHistory = {};
}

template class CHalfBandOversampler<float>;
template class CHalfBandOversampler<double>;
template class CHalfBandOversampler<float, STEEP_HALF_BAND_LENGTH>;
template class CHalfBandOversampler<double, STEEP_HALF_BAND_LENGTH>;
template class CHalfBandOversampler<float, SHORT_HALF_BAND_LENGTH>;
template class CHalfBandOversampler<double, SHORT_HALF_BAND_LENGTH>;
} // namespace NDspAtoms
