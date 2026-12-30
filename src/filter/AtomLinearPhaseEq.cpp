#include "DspAtoms/filter/AtomLinearPhaseEq.h"

#include "DspAtoms/Crossfade.h"

#include <algorithm>
#include <cmath>
#include <numbers>
#include <optional>
#include <utility>

namespace NDspAtoms {
namespace {
constexpr double KERNEL_FADE_SECONDS = 0.015;
template <typename Buffers> void resizeAll(Buffers& buffers, std::size_t size) {
    for (auto& buffer : buffers)
        buffer.resize(size);
}

template <typename Value>
void allocateChannels(std::vector<std::vector<Value>>& buffers, std::size_t channelCount,
                      std::size_t size) {
    buffers.resize(channelCount);
    resizeAll(buffers, size);
}

template <typename Buffers> void clearAll(Buffers& buffers) noexcept {
    for (auto& buffer : buffers)
        std::ranges::fill(buffer, typename std::remove_reference_t<decltype(buffer)>::value_type{});
}
} // namespace

template <typename Scalar>
CAtomLinearPhaseEq<Scalar>::sStorage::sStorage(std::uint32_t bandCount,
                                               const sEqLimits<Scalar>& limits,
                                               const sLinearPhaseConfig& config,
                                               std::span<const sGroup> groups,
                                               std::uint32_t rateScale)
    : mConvolver(std::size_t{config.mHopSamples} * rateScale,
                 config.mFilterSizes.back() / config.mHopSamples,
                 groups.back().mFirst + groups.back().mCount),
      mDetectorPlan(std::size_t{config.mDetectorFftSize} * rateScale, PFFFT_REAL),
      mAdjustedResponse(bandCount, limits) {
    const auto hop = std::size_t{config.mHopSamples} * rateScale;
    const auto dynamicSize = config.filterSize(config.mDynamicSizeCount - 1, rateScale);
    mDesigners.reserve(config.mDynamicSizeCount);
    for (std::uint32_t index = 0; index < config.mDynamicSizeCount; ++index)
        mDesigners.emplace_back(config.filterSize(index, rateScale), hop);
    for (auto& kernel : mDynamicKernels) {
        kernel.resize(groups.size());
        for (auto& paths : kernel)
            resizeAll(paths, kernelBins(dynamicSize, hop));
    }
    resizeAll(mDynamicMagnitudes, dynamicSize / 2 + 1);
    mDynamicGains.resize(dynamicSize / 2 + 1);
    mResponsePoints.resize(dynamicSize / 2 + 1);

    const auto detectorSize = std::size_t{config.mDetectorFftSize} * rateScale;
    mDetectorWork.resize(detectorSize / 2 + 1);
    mDetectorScratch.resize(detectorSize / 2);
    mDetectorWindow.resize(std::size_t{config.mDetectorWindowSamples} * rateScale);
    mDetectorGains.resize(detectorSize / 2 + 1);
    // Enough input to centre the detector window on the block that leaves the longest filter.
    const auto historySize = (dynamicSize + hop + mDetectorWindow.size()) / 2;
    mDetectorHistoryEnd = historySize;
    const auto channelCount = groups.back().mFirst + groups.back().mCount;
    for (const auto source : {MAIN_INPUT, SIDE_CHAIN}) {
        // A single channel can still have a stereo side chain.
        const auto count = source == MAIN_INPUT
                               ? channelCount
                               : std::max<std::size_t>(channelCount, CHANNEL_COUNT);
        // Twice the length, so the history rarely has to move back to the start.
        allocateChannels(mDetectorHistory[source], count, 2 * historySize);
        allocateChannels(mDetectorSpectrum[source], count, mDetectorGains.size());
        allocateChannels(mInput[source], count, hop);
    }
    mBandInputs.resize(bandCount);
    mHeardSpectra.resize(bandCount);
    for (auto& heard : mHeardSpectra)
        heard.reserve(std::max<std::size_t>(channelCount, CHANNEL_COUNT));
    allocateChannels(mOutput, channelCount, hop);
    allocateChannels(mAlternateOutput, channelCount, hop);
    const auto step =
        Scalar{2} * std::numbers::pi_v<Scalar> / static_cast<Scalar>(mDetectorWindow.size());
    // A Hann window scaled to a mean of one keeps the level of a tone.
    for (std::size_t sample = 0; sample < mDetectorWindow.size(); ++sample)
        mDetectorWindow[sample] = Scalar{1} - std::cos(step * static_cast<Scalar>(sample));
}

template <typename Scalar>
CAtomLinearPhaseEq<Scalar>::CAtomLinearPhaseEq(std::uint32_t bandCount,
                                               const sEqLimits<Scalar>& limits,
                                               const sLinearPhaseConfig& config,
                                               std::span<const std::uint32_t> groupSizes)
    : mBandCount(bandCount), mLimits(limits), mConfig(config),
      mKernels(bandCount, groupSizes.size(), limits, config), mBandGainOffsetsDb(bandCount) {
    std::size_t first = 0;
    for (const auto size : groupSizes) {
        mGroups.push_back({first, size});
        first += size;
    }
    mStorage = std::make_unique<sStorage>(bandCount, limits, config, mGroups, mRateScale);
    setLatency(0, 0);
}

template <typename Scalar> void CAtomLinearPhaseEq<Scalar>::prepare(Scalar sampleRateHz) {
    mSampleRateHz = std::max(sampleRateHz, Scalar{1});
    const auto rateScale = mConfig.rateScale(static_cast<double>(mSampleRateHz));
    if (rateScale != mRateScale)
        mStorage = std::make_unique<sStorage>(mBandCount, mLimits, mConfig, mGroups, rateScale);
    mRateScale = rateScale;
    auto& storage = *mStorage;
    storage.mAdjustedResponse.prepare(mSampleRateHz);
    // Each dynamic resolution uses a subset of the same grid.
    const auto binHz =
        mSampleRateHz /
        static_cast<Scalar>(mConfig.filterSize(mConfig.mDynamicSizeCount - 1, rateScale));
    for (std::size_t bin = 0; bin < storage.mResponsePoints.size(); ++bin)
        storage.mResponsePoints[bin] =
            storage.mAdjustedResponse.makeResponsePoint(static_cast<Scalar>(bin) * binHz);
    // A fade starts with a block and has to finish inside it.
    mKernelFadeSamples = std::clamp(
        static_cast<std::uint32_t>(mSampleRateHz * static_cast<Scalar>(KERNEL_FADE_SECONDS)),
        std::uint32_t{1}, mConfig.mHopSamples * rateScale);
    std::ranges::fill(mBandGainOffsetsDb, Scalar{0});
    mActive.reset();
    mNext.reset();
    mKernels.prepare(mSampleRateHz);
    setLatency(mResolutionIndex, mReservedLatencySamples);
    if (mSpectralDynamics)
        prepareSpectralDynamics(*mSpectralDynamics);
}

template <typename Scalar>
void CAtomLinearPhaseEq<Scalar>::prepareSpectralDynamics(
    CSpectralDynamics<Scalar>& dynamics) const {
    dynamics.prepare(mSampleRateHz, mConfig.mDetectorFftSize * mRateScale,
                     mConfig.mHopSamples * mRateScale, mConfig.mDetectorWindowSamples * mRateScale);
}

template <typename Scalar>
void CAtomLinearPhaseEq<Scalar>::attachSpectralDynamics(
    CSpectralDynamics<Scalar>& dynamics) noexcept {
    mSpectralDynamics = &dynamics;
}

template <typename Scalar>
void CAtomLinearPhaseEq<Scalar>::setBandGainOffsets(std::span<const Scalar> offsetsDb) noexcept {
    std::ranges::copy(offsetsDb, mBandGainOffsetsDb.begin());
}

template <typename Scalar>
// NOLINTNEXTLINE(bugprone-easily-swappable-parameters) - Index, then samples.
void CAtomLinearPhaseEq<Scalar>::setLatency(std::uint32_t resolutionIndex,
                                            std::uint32_t reservedLatencySamples) noexcept {
    mResolutionIndex = resolutionIndex;
    mReservedLatencySamples = reservedLatencySamples;
    mFilterSamples = mConfig.filterSize(mResolutionIndex, mRateScale);
    mHopSamples = std::size_t{mConfig.mHopSamples} * mRateScale;
    reset();
}

template <typename Scalar>
void CAtomLinearPhaseEq<Scalar>::requestKernel(std::span<const sBandSettings<Scalar>> bands,
                                               std::span<const tBandMask> groupBands,
                                               std::uint32_t resolutionIndex,
                                               std::uint32_t reservedLatencySamples) noexcept {
    mKernels.request(bands, groupBands, resolutionIndex, reservedLatencySamples);
}

template <typename Scalar> bool CAtomLinearPhaseEq<Scalar>::buildRequestedKernel() {
    return mKernels.buildRequested();
}

template <typename Scalar> bool CAtomLinearPhaseEq<Scalar>::activateReadyKernel() noexcept {
    if (mNext)
        return true;
    const auto index = mKernels.takeNewest();
    if (!index)
        return mActive.has_value();
    const auto& request = mKernels.kernel(*index).mRequest;
    const auto latencyChanged = request.mResolutionIndex != mResolutionIndex ||
                                request.mReservedLatencySamples != mReservedLatencySamples;
    if (mActive && !latencyChanged) {
        mNext = sRunningKernel{*index, 1 - mActive->mDynamicPaths, 0};
        return true;
    }
    if (mActive)
        mKernels.release(mActive->mIndex);
    mActive = sRunningKernel{*index, 0, 0};
    if (latencyChanged)
        setLatency(request.mResolutionIndex, request.mReservedLatencySamples);
    return true;
}

template <typename Scalar> void CAtomLinearPhaseEq<Scalar>::invalidateKernel() noexcept {
    reset();
    mKernels.invalidate();
    if (mActive)
        mKernels.release(mActive->mIndex);
    mActive.reset();
}

template <typename Scalar>
void CAtomLinearPhaseEq<Scalar>::process(tChannels channels, std::uint32_t sampleCount) noexcept {
    process(sInputChannels{channels, {}}, sampleCount);
}

template <typename Scalar>
void CAtomLinearPhaseEq<Scalar>::process(sInputChannels channels,
                                         std::uint32_t sampleCount) noexcept {
    activateReadyKernel();
    channels.mMain =
        channels.mMain.first(std::min(channels.mMain.size(), mStorage->mOutput.size()));
    channels.mSidechain = channels.mSidechain.first(
        std::min(channels.mSidechain.size(), mStorage->mInput[SIDE_CHAIN].size()));
    for (std::uint32_t offset = 0; offset < sampleCount;) {
        auto length =
            std::min(sampleCount - offset, static_cast<std::uint32_t>(mHopSamples - mInputCount));
        if (mKernelFadeRemaining != 0)
            length = std::min(length, mKernelFadeRemaining);
        exchangeRun(channels, {offset, length});
        finishFadeRun(length);
        offset += length;
        mInputCount += length;
        if (mInputCount == mHopSamples) {
            processHop(channels.mMain.size(), channels.mSidechain.size());
            mInputCount = 0;
        }
    }
}

template <typename Scalar>
void CAtomLinearPhaseEq<Scalar>::writeOutputRun(std::span<Scalar> output,
                                                std::size_t channel) const noexcept {
    const auto primary = std::span{mStorage->mOutput[channel]}.subspan(mInputCount, output.size());
    const auto alternate =
        std::span{mStorage->mAlternateOutput[channel]}.subspan(mInputCount, output.size());
    if (mKernelFadeRemaining == 0) {
        std::ranges::copy(mUseAlternateOutput ? alternate : primary, output.begin());
        return;
    }
    const auto step = Scalar{1} / static_cast<Scalar>(mKernelFadeSamples);
    const auto start = mKernelFadeSamples - mKernelFadeRemaining;
    for (std::size_t sample = 0; sample < output.size(); ++sample)
        output[sample] = crossfadeSample(primary[sample], alternate[sample],
                                         static_cast<Scalar>(start + sample) * step);
}

template <typename Scalar>
void CAtomLinearPhaseEq<Scalar>::exchangeRun(const sInputChannels& channels, sRun run) noexcept {
    auto& storage = *mStorage;
    for (std::size_t channel = 0; channel < channels.mMain.size(); ++channel) {
        const auto samples = std::span{channels.mMain[channel] + run.mOffset, run.mLength};
        std::ranges::copy(samples, storage.mInput[MAIN_INPUT][channel].begin() +
                                       static_cast<std::ptrdiff_t>(mInputCount));
        writeOutputRun(samples, channel);
    }
    for (std::size_t channel = 0; channel < storage.mInput[SIDE_CHAIN].size(); ++channel) {
        const auto input =
            std::span{storage.mInput[SIDE_CHAIN][channel]}.subspan(mInputCount, run.mLength);
        if (channel < channels.mSidechain.size())
            std::copy_n(channels.mSidechain[channel] + run.mOffset, run.mLength, input.begin());
        else
            std::ranges::fill(input, Scalar{0});
    }
}

template <typename Scalar>
void CAtomLinearPhaseEq<Scalar>::finishFadeRun(std::uint32_t length) noexcept {
    if (mKernelFadeRemaining == 0)
        return;
    mKernelFadeRemaining -= length;
    if (mKernelFadeRemaining != 0)
        return;
    mKernels.release(mActive->mIndex);
    mActive = std::exchange(mNext, std::nullopt);
    mUseAlternateOutput = true;
}

template <typename Scalar> std::size_t CAtomLinearPhaseEq<Scalar>::centreSamples() const noexcept {
    return mFilterSamples / 2 - mReservedLatencySamples;
}

template <typename Scalar>
void CAtomLinearPhaseEq<Scalar>::prepareDetectorSpectrum(eDetectorSource source,
                                                         std::size_t channel) noexcept {
    auto& storage = *mStorage;
    const auto& window = storage.mDetectorWindow;
    const auto& history = storage.mDetectorHistory[source][channel];
    // Centre the window on the input of the block that is about to leave the filter.
    const auto length = centreSamples() + (mHopSamples + window.size()) / 2;
    const auto first = storage.mDetectorHistoryEnd - length;
    auto* samples = reinterpret_cast<Scalar*>(storage.mDetectorWork.data());
    for (std::size_t sample = 0; sample < window.size(); ++sample)
        samples[sample] = history[first + sample] * window[sample];
    const auto fftSize = std::size_t{mConfig.mDetectorFftSize} * mRateScale;
    std::fill(samples + window.size(), samples + fftSize, Scalar{0});
    storage.mDetectorPlan.transformReal(
        storage.mDetectorWork, false,
        {reinterpret_cast<Scalar*>(storage.mDetectorScratch.data()), fftSize});
    std::ranges::copy(storage.mDetectorWork, storage.mDetectorSpectrum[source][channel].begin());
}

template <typename Scalar>
void CAtomLinearPhaseEq<Scalar>::prepareDetectorSpectra(eDetectorSource source,
                                                        std::size_t channelCount) noexcept {
    for (std::size_t channel = 0; channel < channelCount; ++channel)
        prepareDetectorSpectrum(source, channel);
}

template <typename Scalar>
void CAtomLinearPhaseEq<Scalar>::hearGroup(
    eBandPlacement placement, eDetectorSource source, sGroup group,
    std::vector<sDetectorSpectrum<Scalar>>& heard) const noexcept {
    const auto& spectra = mStorage->mDetectorSpectrum[source];
    const auto& first = spectra[group.mFirst];
    if (group.mCount == 1) {
        heard.push_back({first, {}, {}});
        return;
    }
    const auto& second = spectra[group.mFirst + 1];
    if (placement == eBandPlacement::MID || placement == eBandPlacement::SIDE) {
        heard.push_back({first, second, placement == eBandPlacement::MID ? Scalar{1} : Scalar{-1}});
        return;
    }
    if (placement != eBandPlacement::RIGHT)
        heard.push_back({first, {}, {}});
    if (placement != eBandPlacement::LEFT)
        heard.push_back({second, {}, {}});
}

template <typename Scalar>
void CAtomLinearPhaseEq<Scalar>::hearSource(std::uint32_t slot, eDetectorSource source,
                                            std::size_t channelCount, bool sameChannels) noexcept {
    auto& heard = mStorage->mHeardSpectra[slot];
    heard.clear();
    if (!sameChannels) {
        for (std::size_t channel = 0; channel < channelCount; ++channel)
            hearGroup(eBandPlacement::STEREO, source, {channel, 1}, heard);
        return;
    }
    const auto& request = mKernels.kernel((mNext ? mNext : mActive)->mIndex).mRequest;
    for (std::size_t group = 0; group < mGroups.size(); ++group) {
        const auto [first, count] = mGroups[group];
        if ((request.mGroupBands[group] & bandMaskBit(slot)) != 0 && first < channelCount)
            hearGroup(request.mBands[slot].mPlacement, source,
                      {first, std::min(count, channelCount - first)}, heard);
    }
}

template <typename Scalar>
bool CAtomLinearPhaseEq<Scalar>::detectSpectralDynamics(
    // NOLINTNEXTLINE(bugprone-easily-swappable-parameters) - Main, then side-chain.
    std::size_t channelCount, std::size_t sidechainChannelCount) noexcept {
    if (!mSpectralDynamics || !mSpectralDynamics->isActive() ||
        mResolutionIndex >= mConfig.mDynamicSizeCount)
        return false;
    const auto sidechainChannels =
        mSpectralDynamics->requiresExternalSidechain() ? sidechainChannelCount : std::size_t{0};
    prepareDetectorSpectra(MAIN_INPUT, channelCount);
    prepareDetectorSpectra(SIDE_CHAIN, sidechainChannels);
    for (std::uint32_t slot = 0; slot < mBandCount; ++slot) {
        if (mSpectralDynamics->settings(slot).mExternalSidechain)
            hearSource(slot, SIDE_CHAIN, sidechainChannels, sidechainChannels == channelCount);
        else
            hearSource(slot, MAIN_INPUT, channelCount, true);
        mStorage->mBandInputs[slot] = mStorage->mHeardSpectra[slot];
    }
    mSpectralDynamics->process(mStorage->mBandInputs);
    return true;
}

template <typename Scalar>
void CAtomLinearPhaseEq<Scalar>::expandDetectorGains(std::size_t bins) noexcept {
    // The filter's grid is a whole multiple of the detector's grid.
    const auto& gains = mStorage->mDetectorGains;
    auto& expanded = mStorage->mDynamicGains;
    const auto ratio = (bins - 1) / (gains.size() - 1);
    for (std::size_t bin = 0; bin + 1 < gains.size(); ++bin) {
        const auto step = (gains[bin + 1] - gains[bin]) / static_cast<Scalar>(ratio);
        for (std::size_t part = 0; part < ratio; ++part)
            expanded[bin * ratio + part] = gains[bin] + step * static_cast<Scalar>(part);
    }
    expanded[bins - 1] = gains.back();
}

template <typename Scalar>
void CAtomLinearPhaseEq<Scalar>::processOutput(const sRunningKernel& running, tFilterMask filters,
                                               std::size_t channelCount,
                                               tChannelBuffers<Scalar>& output) noexcept {
    auto& convolver = mStorage->mConvolver;
    const auto& kernel = mKernels.kernel(running.mIndex);
    const auto bins = kernelBins(mFilterSamples, mHopSamples);
    for (std::size_t group = 0; group < mGroups.size(); ++group) {
        const auto index = kernel.mGroupFilters[group];
        if ((filters >> index & 1) == 0)
            continue;
        const auto& filter = kernel.mFilters[index];
        const auto& paths = (running.mDynamicFilters >> index & 1) != 0
                                ? mStorage->mDynamicKernels[running.mDynamicPaths][index]
                                : filter.mPaths;
        const auto response = [&paths, bins](eKernelPath path) {
            return std::span<const std::complex<Scalar>>{paths[path]}.first(bins);
        };
        const auto first = mGroups[group].mFirst;
        const auto count = std::min(mGroups[group].mCount, channelCount - first);
        const auto stereo = count == CHANNEL_COUNT;
        for (std::size_t side = 0; side < count; ++side) {
            convolver.clearSum();
            convolver.add(first + side, response(directKernelPath(filter.mLayout, side, stereo)));
            if (stereo && filter.mLayout == eKernelLayout::MATRIX)
                convolver.add(first + 1 - side, response(side == 0 ? LEFT_RIGHT : RIGHT_LEFT));
            convolver.writeSum(output[first + side]);
        }
    }
}

template <typename Scalar>
void CAtomLinearPhaseEq<Scalar>::updateDynamicKernel(sRunningKernel& running,
                                                     bool spectral) noexcept {
    const auto& kernel = mKernels.kernel(running.mIndex);
    running.mDynamicFilters = 0;
    for (std::size_t index = 0; index < kernel.mFilters.size(); ++index)
        if (updateDynamicFilter(kernel, kernel.mFilters[index],
                                mStorage->mDynamicKernels[running.mDynamicPaths][index], spectral))
            running.mDynamicFilters |= tFilterMask{1} << index;
}

template <typename Scalar>
bool CAtomLinearPhaseEq<Scalar>::updateDynamicFilter(const sLinearPhaseKernel<Scalar>& kernel,
                                                     const sGroupFilter<Scalar>& filter,
                                                     tKernelPaths<Scalar>& paths,
                                                     bool spectral) noexcept {
    const auto ordinary = hasOrdinaryGain(kernel, filter);
    if (!ordinary && !spectral)
        return false;
    auto& magnitudes = mStorage->mDynamicMagnitudes;
    const auto bins = mFilterSamples / 2 + 1;
    if (ordinary)
        writeOrdinaryMagnitudes(kernel, filter, bins);
    else
        for (std::size_t path = 0; path < PATH_COUNT; ++path)
            std::ranges::copy(filter.mMagnitudes[path], magnitudes[path].begin());
    const auto changed = spectral && applySpectralGains(filter, bins);
    if (!ordinary && !changed)
        return false;
    for (std::size_t path = 0; path < kernelPathCount(filter.mLayout); ++path)
        mStorage->mDesigners[mResolutionIndex].design(std::span{magnitudes[path]}.first(bins),
                                                      kernel.mHalfWindow, paths[path]);
    return true;
}

template <typename Scalar>
bool CAtomLinearPhaseEq<Scalar>::applySpectralGains(const sGroupFilter<Scalar>& filter,
                                                    std::size_t bins) noexcept {
    auto changed = false;
    for (std::size_t placement = 0; placement < PLACEMENT_COUNT; ++placement) {
        const auto& slots = filter.mPlacedSlots[placement];
        if (slots.empty() || !mSpectralDynamics->writeGains(slots, mStorage->mDetectorGains))
            continue;
        changed = true;
        expandDetectorGains(bins);
        applyPlacedGains<Scalar>(mStorage->mDynamicMagnitudes, filter.mLayout,
                                 static_cast<eBandPlacement>(placement),
                                 std::span{mStorage->mDynamicGains}.first(bins));
    }
    return changed;
}

template <typename Scalar>
bool CAtomLinearPhaseEq<Scalar>::hasOrdinaryGain(
    const sLinearPhaseKernel<Scalar>& kernel, const sGroupFilter<Scalar>& filter) const noexcept {
    if (filter.mMagnitudes[LEFT_LEFT].empty())
        return false;
    return std::ranges::any_of(filter.mActiveSlots, [this, &kernel](auto slot) {
        return mBandGainOffsetsDb[slot] != Scalar{0} &&
               supportsGain(kernel.mRequest.mBands[slot].mShape);
    });
}

template <typename Scalar>
void CAtomLinearPhaseEq<Scalar>::setAdjustedBand(const sLinearPhaseKernel<Scalar>& kernel,
                                                 std::uint32_t slot) noexcept {
    auto band = kernel.mRequest.mBands[slot];
    if (supportsGain(band.mShape))
        band.mGainDb += mBandGainOffsetsDb[slot];
    // Several filters can share the band.
    if (mStorage->mAdjustedResponse.getBandSettings(slot) != band)
        mStorage->mAdjustedResponse.setBand(slot, band);
}

template <typename Scalar>
void CAtomLinearPhaseEq<Scalar>::writeOrdinaryMagnitudes(const sLinearPhaseKernel<Scalar>& kernel,
                                                         const sGroupFilter<Scalar>& filter,
                                                         std::size_t bins) noexcept {
    auto& storage = *mStorage;
    if (filter.mLayout == eKernelLayout::SHARED) {
        writeSharedMagnitudes(kernel, filter,
                              std::span{storage.mDynamicMagnitudes[LEFT_LEFT]}.first(bins));
        return;
    }
    // Mixed placements do not commute, so repeat the ordered product.
    for (const auto slot : filter.mActiveSlots)
        setAdjustedBand(kernel, slot);
    const auto stride = (storage.mResponsePoints.size() - 1) / (bins - 1);
    for (std::size_t bin = 0; bin < bins; ++bin)
        writeRoutedMagnitudes(storage.mDynamicMagnitudes, bin, storage.mAdjustedResponse,
                              storage.mResponsePoints[bin * stride], filter.mActiveSlots);
}

template <typename Scalar>
void CAtomLinearPhaseEq<Scalar>::writeSharedMagnitudes(const sLinearPhaseKernel<Scalar>& kernel,
                                                       const sGroupFilter<Scalar>& filter,
                                                       std::span<Scalar> magnitudes) noexcept {
    auto& storage = *mStorage;
    const auto stride = (storage.mResponsePoints.size() - 1) / (magnitudes.size() - 1);
    std::ranges::copy(filter.mMagnitudes[LEFT_LEFT], magnitudes.begin());
    // Stereo bands commute, so each changed band only swaps its own share of the product.
    for (const auto slot : filter.mActiveSlots) {
        const auto& baseline = kernel.mBandMagnitudes[slot];
        if (mBandGainOffsetsDb[slot] == Scalar{0} || baseline.empty())
            continue;
        setAdjustedBand(kernel, slot);
        for (std::size_t bin = 0; bin < magnitudes.size(); ++bin)
            magnitudes[bin] *= storage.mAdjustedResponse.getMagnitude(
                                   storage.mResponsePoints[bin * stride], slot) /
                               baseline[bin];
    }
}

template <typename Scalar> void CAtomLinearPhaseEq<Scalar>::advanceDetectorHistory() noexcept {
    if (!mSpectralDynamics)
        return;
    auto& storage = *mStorage;
    const auto capacity = storage.mDetectorHistory[MAIN_INPUT][0].size();
    const auto end = storage.mDetectorHistoryEnd;
    const auto full = end + mHopSamples > capacity;
    const auto start = full ? capacity / 2 : end;
    for (std::size_t source = 0; source < DETECTOR_SOURCE_COUNT; ++source)
        for (std::size_t channel = 0; channel < storage.mInput[source].size(); ++channel) {
            auto* const history = storage.mDetectorHistory[source][channel].data();
            if (full)
                std::copy_n(history + end - capacity / 2, capacity / 2, history);
            std::ranges::copy(storage.mInput[source][channel], history + start);
        }
    storage.mDetectorHistoryEnd = start + mHopSamples;
}

template <typename Scalar>
void CAtomLinearPhaseEq<Scalar>::processHop(std::size_t channelCount,
                                            std::size_t sidechainChannelCount) noexcept {
    auto& storage = *mStorage;
    storage.mConvolver.beginBlock();
    for (std::size_t channel = 0; channel < channelCount; ++channel)
        storage.mConvolver.push(channel, storage.mInput[MAIN_INPUT][channel]);
    advanceDetectorHistory();
    mUseAlternateOutput = false;
    if (!mActive) {
        clearAll(storage.mOutput);
        return;
    }

    const auto spectral = detectSpectralDynamics(channelCount, sidechainChannelCount);
    if (mNext) {
        // The old filter goes on as the last block left it; only the new one has the new gains.
        processOutput(*mActive, ALL_FILTERS, channelCount, storage.mOutput);
        updateDynamicKernel(*mNext, spectral);
        processOutput(*mNext, ALL_FILTERS, channelCount, storage.mAlternateOutput);
        mKernelFadeRemaining = mKernelFadeSamples;
        return;
    }
    const auto previous = *mActive;
    processOutput(previous, previous.mDynamicFilters, channelCount, storage.mAlternateOutput);
    updateDynamicKernel(*mActive, spectral);
    processOutput(*mActive, ALL_FILTERS, channelCount, storage.mOutput);
    processOutput(previous, mActive->mDynamicFilters & ~previous.mDynamicFilters, channelCount,
                  storage.mAlternateOutput);
    blendDynamicOutput(previous.mDynamicFilters | mActive->mDynamicFilters, channelCount);
}

template <typename Scalar>
void CAtomLinearPhaseEq<Scalar>::blendDynamicOutput(tFilterMask filters,
                                                    std::size_t channelCount) noexcept {
    auto& storage = *mStorage;
    const auto& groupFilters = mKernels.kernel(mActive->mIndex).mGroupFilters;
    const auto step = Scalar{1} / static_cast<Scalar>(mHopSamples);
    for (std::size_t group = 0; group < mGroups.size(); ++group) {
        if ((filters >> groupFilters[group] & 1) == 0)
            continue;
        const auto [first, count] = mGroups[group];
        for (auto channel = first; channel < std::min(first + count, channelCount); ++channel)
            for (std::size_t sample = 0; sample < mHopSamples; ++sample)
                storage.mOutput[channel][sample] = crossfadeSample(
                    storage.mAlternateOutput[channel][sample], storage.mOutput[channel][sample],
                    static_cast<Scalar>(sample + 1) * step);
    }
}

template <typename Scalar> void CAtomLinearPhaseEq<Scalar>::reset() noexcept {
    // A silent atom needs no fade.
    if (mNext) {
        mKernels.release(mActive->mIndex);
        mActive = std::exchange(mNext, std::nullopt);
    }
    if (mActive)
        mActive->mDynamicFilters = 0;
    auto& storage = *mStorage;
    storage.mConvolver.reset();
    for (std::size_t source = 0; source < DETECTOR_SOURCE_COUNT; ++source) {
        clearAll(storage.mDetectorHistory[source]);
        clearAll(storage.mInput[source]);
    }
    clearAll(storage.mOutput);
    clearAll(storage.mAlternateOutput);
    if (mSpectralDynamics)
        mSpectralDynamics->clear();
    mUseAlternateOutput = false;
    mInputCount = 0;
    mKernelFadeRemaining = 0;
}

template <typename Scalar>
std::uint32_t CAtomLinearPhaseEq<Scalar>::latencySamples() const noexcept {
    return static_cast<std::uint32_t>(centreSamples() + mHopSamples);
}

template <typename Scalar>
std::uint32_t CAtomLinearPhaseEq<Scalar>::resolutionIndex() const noexcept {
    return mResolutionIndex;
}

template class CAtomLinearPhaseEq<float>;
template class CAtomLinearPhaseEq<double>;
} // namespace NDspAtoms
