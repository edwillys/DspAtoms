#include "DspAtoms/filter/LinearPhaseKernel.h"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace NDspAtoms {
namespace {
template <typename Scalar> bool usesBand(const sBandSettings<Scalar>& band) noexcept {
    return band.mUsed && !band.mBypassed;
}

bool isMidSide(eBandPlacement placement) noexcept {
    return placement == eBandPlacement::MID || placement == eBandPlacement::SIDE;
}

template <typename Scalar>
void applyRoutedGain(std::array<Scalar, PATH_COUNT>& gains, eBandPlacement placement,
                     Scalar gain) noexcept {
    auto& [ll, rr, lr, rl, mono] = gains;
    switch (placement) {
    case eBandPlacement::STEREO:
        for (auto& value : gains)
            value *= gain;
        break;
    case eBandPlacement::LEFT:
        ll *= gain;
        lr *= gain;
        mono *= gain;
        break;
    case eBandPlacement::RIGHT:
        rr *= gain;
        rl *= gain;
        break;
    case eBandPlacement::MID:
    case eBandPlacement::SIDE: {
        // Left-multiply by I + (gain - 1) times the Mid or Side projector.
        const auto sign = placement == eBandPlacement::MID ? Scalar{1} : Scalar{-1};
        const auto delta = (gain - Scalar{1}) * Scalar{0.5};
        const auto leftInput = delta * (ll + sign * rl);
        const auto rightInput = delta * (lr + sign * rr);
        ll += leftInput;
        rl += sign * leftInput;
        lr += rightInput;
        rr += sign * rightInput;
        if (placement == eBandPlacement::MID)
            mono *= gain;
        break;
    }
    }
}
} // namespace

std::uint32_t sLinearPhaseConfig::rateScale(double sampleRateHz) const noexcept {
    std::uint32_t scale = 1;
    while (scale < mMaximumRateScale && sampleRateHz > mMaximumUnscaledRateHz * scale)
        scale *= 2;
    return scale;
}

// NOLINTNEXTLINE(bugprone-easily-swappable-parameters) - Index, then factor.
std::size_t sLinearPhaseConfig::filterSize(std::uint32_t resolutionIndex,
                                           std::uint32_t scale) const noexcept {
    return std::size_t{mFilterSizes[resolutionIndex]} * scale;
}

// NOLINTNEXTLINE(bugprone-easily-swappable-parameters) - Index, then rate.
std::uint32_t sLinearPhaseConfig::latencySamples(std::uint32_t resolutionIndex,
                                                 double sampleRateHz) const noexcept {
    const auto scale = rateScale(sampleRateHz);
    return static_cast<std::uint32_t>(filterSize(resolutionIndex, scale) / 2) + mHopSamples * scale;
}

std::uint32_t sLinearPhaseConfig::maximumResolution() const noexcept {
    return static_cast<std::uint32_t>(mFilterSizes.size() - 1);
}

std::size_t kernelBins(std::size_t filterSamples, std::size_t hopSamples) noexcept {
    return filterSamples / hopSamples * (hopSamples + 1);
}

template <typename Scalar>
eKernelLayout kernelLayout(std::span<const sBandSettings<Scalar>> bands) noexcept {
    auto layout = eKernelLayout::SHARED;
    for (const auto& band : bands) {
        if (!usesBand(band) || band.mPlacement == eBandPlacement::STEREO)
            continue;
        if (isMidSide(band.mPlacement))
            return eKernelLayout::MATRIX;
        layout = eKernelLayout::DIAGONAL;
    }
    return layout;
}

std::size_t kernelPathCount(eKernelLayout layout) noexcept {
    switch (layout) {
    case eKernelLayout::SHARED:
        return RIGHT_RIGHT;
    case eKernelLayout::DIAGONAL:
        return LEFT_RIGHT;
    case eKernelLayout::MATRIX:
        return PATH_COUNT;
    }
    return PATH_COUNT;
}

eKernelPath directKernelPath(eKernelLayout layout, std::size_t channel, bool stereo) noexcept {
    if (!stereo && layout == eKernelLayout::MATRIX)
        return MONO;
    return channel == 0 || layout == eKernelLayout::SHARED ? LEFT_LEFT : RIGHT_RIGHT;
}

template <typename Scalar>
std::vector<std::uint32_t> activeBandSlots(std::span<const sBandSettings<Scalar>> bands) {
    std::vector<std::uint32_t> slots;
    for (const auto midSide : {false, true})
        for (std::uint32_t slot = 0; slot < bands.size(); ++slot)
            if (usesBand(bands[slot]) && isMidSide(bands[slot].mPlacement) == midSide)
                slots.push_back(slot);
    return slots;
}

template <typename Scalar>
void writeRoutedMagnitudes(tPathMagnitudes<Scalar>& destination, std::size_t bin,
                           const CAtomEq<Scalar>& response, sResponsePoint<Scalar> point,
                           std::span<const std::uint32_t> slots) noexcept {
    std::array<Scalar, PATH_COUNT> gains{Scalar{1}, Scalar{1}, Scalar{0}, Scalar{0}, Scalar{1}};
    for (const auto slot : slots)
        applyRoutedGain(gains, response.getBandSettings(slot).mPlacement,
                        response.getMagnitude(point, slot));
    for (std::size_t path = 0; path < PATH_COUNT; ++path)
        destination[path][bin] = gains[path];
}

template <typename Scalar>
void applyPlacedGains(tPathMagnitudes<Scalar>& magnitudes, eKernelLayout layout,
                      eBandPlacement placement, std::span<const Scalar> gains) noexcept {
    if (layout == eKernelLayout::SHARED) {
        for (std::size_t bin = 0; bin < gains.size(); ++bin)
            magnitudes[LEFT_LEFT][bin] *= gains[bin];
        return;
    }
    std::array<Scalar, PATH_COUNT> values{};
    for (std::size_t bin = 0; bin < gains.size(); ++bin) {
        for (std::size_t path = 0; path < PATH_COUNT; ++path)
            values[path] = magnitudes[path][bin];
        applyRoutedGain(values, placement, gains[bin]);
        for (std::size_t path = 0; path < PATH_COUNT; ++path)
            magnitudes[path][bin] = values[path];
    }
}

template <typename Scalar>
CLinearPhaseKernelDesigner<Scalar>::CLinearPhaseKernelDesigner(std::size_t filterSize,
                                                               std::size_t hopSize)
    : mPlan(filterSize, PFFFT_REAL), mPartitioner(hopSize), mWork(filterSize / 2 + 1),
      mScratch(filterSize / 2), mTaps(filterSize) {}

template <typename Scalar>
void CLinearPhaseKernelDesigner<Scalar>::design(std::span<const Scalar> magnitudes,
                                                std::span<const Scalar> halfWindow,
                                                std::span<std::complex<Scalar>> kernel) noexcept {
    std::ranges::copy(magnitudes, mWork.begin());
    mPlan.transformReal(mWork, true,
                        {reinterpret_cast<Scalar*>(mScratch.data()), mScratch.size() * 2});
    const auto* impulse = reinterpret_cast<const Scalar*>(mWork.data());
    const auto centre = halfWindow.size() - 1;
    std::ranges::fill(mTaps, Scalar{0});
    // The impulse is even, so one half gives both sides of the filter.
    for (std::size_t distance = 0; distance < centre; ++distance) {
        const auto tap = impulse[distance] * halfWindow[distance];
        mTaps[centre - distance] = tap;
        mTaps[centre + distance] = tap;
    }
    mPartitioner.transform(mTaps, kernel);
}

template <typename Scalar> std::vector<Scalar> makeHalfHannWindow(std::size_t length) {
    std::vector<Scalar> window(length + 1);
    const auto step = std::numbers::pi_v<Scalar> / static_cast<Scalar>(length);
    for (std::size_t distance = 0; distance <= length; ++distance)
        window[distance] = (Scalar{1} + std::cos(step * static_cast<Scalar>(distance))) / Scalar{2};
    return window;
}

template eKernelLayout kernelLayout(std::span<const sBandSettings<float>> bands) noexcept;
template eKernelLayout kernelLayout(std::span<const sBandSettings<double>> bands) noexcept;
template void writeRoutedMagnitudes(tPathMagnitudes<float>&, std::size_t, const CAtomEq<float>&,
                                    sResponsePoint<float>, std::span<const std::uint32_t>) noexcept;
template void writeRoutedMagnitudes(tPathMagnitudes<double>&, std::size_t, const CAtomEq<double>&,
                                    sResponsePoint<double>,
                                    std::span<const std::uint32_t>) noexcept;
template void applyPlacedGains(tPathMagnitudes<float>&, eKernelLayout, eBandPlacement,
                               std::span<const float>) noexcept;
template void applyPlacedGains(tPathMagnitudes<double>&, eKernelLayout, eBandPlacement,
                               std::span<const double>) noexcept;
template std::vector<float> makeHalfHannWindow(std::size_t length);
template std::vector<double> makeHalfHannWindow(std::size_t length);
template std::vector<std::uint32_t> activeBandSlots(std::span<const sBandSettings<float>>);
template std::vector<std::uint32_t> activeBandSlots(std::span<const sBandSettings<double>>);
template class CLinearPhaseKernelDesigner<float>;
template class CLinearPhaseKernelDesigner<double>;
} // namespace NDspAtoms
