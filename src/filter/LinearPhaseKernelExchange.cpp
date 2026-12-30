#include "DspAtoms/filter/LinearPhaseKernel.h"

#include <algorithm>
#include <stdexcept>
#include <utility>

namespace NDspAtoms {
namespace {
/** Keeps the curve of each band that can change its gain later. */
template <typename Scalar, typename PointAt>
void writeBandMagnitudes(sLinearPhaseKernel<Scalar>& kernel, const CAtomEq<Scalar>& response,
                         std::size_t bins, const PointAt& pointAt) {
    tBandMask shared = 0;
    for (const auto& filter : kernel.mFilters)
        if (filter.mLayout == eKernelLayout::SHARED)
            shared |= filter.mBands;
    for (const auto slot : activeBandSlots<Scalar>(kernel.mRequest.mBands)) {
        if ((shared & bandMaskBit(slot)) == 0 || !supportsGain(kernel.mRequest.mBands[slot].mShape))
            continue;
        auto& band = kernel.mBandMagnitudes[slot];
        band.resize(bins);
        for (std::size_t bin = 0; bin < bins; ++bin)
            band[bin] = response.getMagnitude(pointAt(bin), slot);
    }
}

/** The filter for some of the bands. The other ones count as unused. */
template <typename Scalar>
sGroupFilter<Scalar> makeFilter(std::vector<sBandSettings<Scalar>> bands, tBandMask mask) {
    sGroupFilter<Scalar> filter{.mBands = mask};
    for (std::uint32_t slot = 0; slot < bands.size(); ++slot)
        bands[slot].mUsed = (mask & bandMaskBit(slot)) != 0;
    const auto used = std::span<const sBandSettings<Scalar>>{bands};
    filter.mActiveSlots = activeBandSlots(used);
    filter.mLayout = kernelLayout(used);
    for (const auto slot : filter.mActiveSlots)
        filter.mPlacedSlots[static_cast<std::size_t>(bands[slot].mPlacement)].push_back(slot);
    return filter;
}
} // namespace

template <typename Scalar>
CLinearPhaseKernelExchange<Scalar>::CLinearPhaseKernelExchange(std::uint32_t bandCount,
                                                               std::size_t groupCount,
                                                               const sEqLimits<Scalar>& limits,
                                                               const sLinearPhaseConfig& config)
    : mLimits(limits), mConfig(config),
      // Every request gets its full size here, so that writing one does not allocate.
      mRequests(sKernelRequest<Scalar>{.mBands = std::vector<sBandSettings<Scalar>>(bandCount),
                                       .mGroupBands = std::vector<tBandMask>(groupCount)}) {
    if (bandCount > MAX_MASKED_BANDS)
        throw std::invalid_argument("Too many bands for a band mask");
}

template <typename Scalar>
void CLinearPhaseKernelExchange<Scalar>::prepare(Scalar sampleRateHz) noexcept {
    mSampleRateHz = sampleRateHz;
    mRequests.take();
    for (auto& buffer : mBuffers)
        buffer.mState.store(eState::FREE, std::memory_order_relaxed);
}

template <typename Scalar>
void CLinearPhaseKernelExchange<Scalar>::request(std::span<const sBandSettings<Scalar>> bands,
                                                 std::span<const tBandMask> groupBands,
                                                 std::uint32_t resolutionIndex,
                                                 std::uint32_t reservedLatencySamples) noexcept {
    ++mGeneration;
    if (resolutionIndex != mResolutionIndex || reservedLatencySamples != mReservedLatencySamples)
        mOldestUsableGeneration = mGeneration;
    mResolutionIndex = resolutionIndex;
    mReservedLatencySamples = reservedLatencySamples;
    auto& next = mRequests.writable();
    std::ranges::copy(bands, next.mBands.begin());
    std::ranges::copy(groupBands, next.mGroupBands.begin());
    next.mResolutionIndex = std::min(resolutionIndex, mConfig.maximumResolution());
    next.mReservedLatencySamples = reservedLatencySamples;
    next.mGeneration = mGeneration;
    mRequests.publish();
}

template <typename Scalar> void CLinearPhaseKernelExchange<Scalar>::invalidate() noexcept {
    mOldestUsableGeneration = mGeneration + 1;
}

template <typename Scalar>
bool CLinearPhaseKernelExchange<Scalar>::changeState(sBuffer& buffer, eState from,
                                                     eState to) noexcept {
    return buffer.mState.compare_exchange_strong(from, to, std::memory_order_acq_rel,
                                                 std::memory_order_relaxed);
}

template <typename Scalar>
std::optional<std::size_t> CLinearPhaseKernelExchange<Scalar>::takeNewest() noexcept {
    std::optional<std::size_t> newest;
    for (std::size_t index = 0; index < BUFFER_COUNT; ++index) {
        // The worker can take a finished filter back, so claim it before looking inside.
        if (!changeState(mBuffers[index], eState::READY, eState::IN_USE))
            continue;
        const auto generation = kernel(index).mRequest.mGeneration;
        const auto usable = generation >= mOldestUsableGeneration &&
                            (!newest || generation > kernel(*newest).mRequest.mGeneration);
        if (!usable) {
            release(index);
            continue;
        }
        if (newest)
            release(*newest);
        newest = index;
    }
    if (newest)
        mOldestUsableGeneration = kernel(*newest).mRequest.mGeneration;
    return newest;
}

template <typename Scalar>
void CLinearPhaseKernelExchange<Scalar>::release(std::size_t index) noexcept {
    mBuffers[index].mState.store(eState::FREE, std::memory_order_release);
}

template <typename Scalar>
const sLinearPhaseKernel<Scalar>&
CLinearPhaseKernelExchange<Scalar>::kernel(std::size_t index) const noexcept {
    return mBuffers[index].mKernel;
}

template <typename Scalar>
auto CLinearPhaseKernelExchange<Scalar>::claimBuffer() noexcept -> sBuffer& {
    // At most two filters stay in use, and this is the only builder. All three are taken only
    // while the audio thread compares finished ones, so the search ends within a few steps.
    for (;;)
        for (const auto state : {eState::FREE, eState::READY})
            for (auto& buffer : mBuffers)
                if (changeState(buffer, state, eState::BUILDING))
                    return buffer;
}

template <typename Scalar> bool CLinearPhaseKernelExchange<Scalar>::buildRequested() {
    const auto* request = mRequests.take();
    if (request == nullptr)
        return false;
    auto& buffer = claimBuffer();
    try {
        buffer.mKernel.mRequest = *request;
        build(buffer.mKernel);
    } catch (...) {
        buffer.mState.store(eState::FREE, std::memory_order_release);
        throw;
    }
    buffer.mState.store(eState::READY, std::memory_order_release);
    return true;
}

template <typename Scalar>
void CLinearPhaseKernelExchange<Scalar>::groupFilters(sLinearPhaseKernel<Scalar>& kernel) {
    const auto& bands = kernel.mRequest.mBands;
    tBandMask active = 0;
    for (const auto slot : activeBandSlots<Scalar>(bands))
        active |= bandMaskBit(slot);
    kernel.mFilters.clear();
    kernel.mGroupFilters.clear();
    for (const auto groupBands : kernel.mRequest.mGroupBands) {
        const auto mask = groupBands & active;
        const auto known = std::ranges::find(kernel.mFilters, mask, &sGroupFilter<Scalar>::mBands);
        kernel.mGroupFilters.push_back(static_cast<std::size_t>(known - kernel.mFilters.begin()));
        if (known == kernel.mFilters.end())
            kernel.mFilters.push_back(makeFilter<Scalar>(bands, mask));
    }
}

template <typename Scalar>
void CLinearPhaseKernelExchange<Scalar>::build(sLinearPhaseKernel<Scalar>& kernel) const {
    const auto& request = kernel.mRequest;
    const auto scale = mConfig.rateScale(static_cast<double>(mSampleRateHz));
    const auto hop = std::size_t{mConfig.mHopSamples} * scale;
    const auto size = mConfig.filterSize(request.mResolutionIndex, scale);
    const auto bins = size / 2 + 1;
    groupFilters(kernel);

    CAtomEq<Scalar> response(static_cast<std::uint32_t>(request.mBands.size()), mLimits);
    response.prepare(mSampleRateHz);
    for (std::uint32_t slot = 0; slot < request.mBands.size(); ++slot)
        response.setBand(slot, request.mBands[slot]);
    const auto pointAt = [&](std::size_t bin) {
        return response.makeResponsePoint(mSampleRateHz * static_cast<Scalar>(bin) /
                                          static_cast<Scalar>(size));
    };
    kernel.mHalfWindow = makeHalfHannWindow<Scalar>(size / 2 - request.mReservedLatencySamples);
    CLinearPhaseKernelDesigner<Scalar> designer(size, hop);
    const auto dynamic = request.mResolutionIndex < mConfig.mDynamicSizeCount;
    tPathMagnitudes<Scalar> magnitudes;
    for (auto& filter : kernel.mFilters) {
        for (auto& path : magnitudes)
            path.resize(bins);
        for (std::size_t bin = 0; bin < bins; ++bin)
            writeRoutedMagnitudes(magnitudes, bin, response, pointAt(bin), filter.mActiveSlots);
        for (std::size_t path = 0; path < kernelPathCount(filter.mLayout); ++path) {
            filter.mPaths[path].resize(kernelBins(size, hop));
            designer.design(magnitudes[path], kernel.mHalfWindow, filter.mPaths[path]);
        }
        if (dynamic)
            filter.mMagnitudes = std::exchange(magnitudes, {});
    }
    kernel.mBandMagnitudes.assign(request.mBands.size(), {});
    if (dynamic)
        writeBandMagnitudes(kernel, response, bins, pointAt);
}

template class CLinearPhaseKernelExchange<float>;
template class CLinearPhaseKernelExchange<double>;
} // namespace NDspAtoms
