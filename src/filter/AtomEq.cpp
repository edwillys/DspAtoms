#include "DspAtoms/filter/AtomEq.h"
#include "DspAtoms/MidSide.h"
#include "DspAtoms/Utils.h"
#include "DspAtoms/filter/EqLimits.h"
#include "EqFilterConstants.h"
#include "EqSlope.h"
#include "SectionRun.h"

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <complex>
#include <limits>
#include <numbers>
#include <stdexcept>

namespace NDspAtoms {
namespace {
constexpr std::size_t FADE_CHUNK_SAMPLES = 64;
constexpr std::uint32_t BITS_PER_WORD = std::numeric_limits<std::uint32_t>::digits;

constexpr std::uint32_t bandWord(std::uint32_t slot) noexcept {
    return slot / BITS_PER_WORD;
}

constexpr std::uint32_t bandBit(std::uint32_t slot) noexcept {
    return std::uint32_t{1} << (slot & (BITS_PER_WORD - 1));
}

bool isMidSide(eBandPlacement placement) noexcept {
    return placement == eBandPlacement::MID || placement == eBandPlacement::SIDE;
}

template <typename Scalar> bool validRange(Scalar minimum, Scalar maximum) noexcept {
    return std::isfinite(minimum) && std::isfinite(maximum) && minimum > 0 && maximum >= minimum;
}

template <typename Scalar>
bool validWideBandPass(const sWideBandPassDesign<Scalar>& design) noexcept {
    constexpr auto MIN_ANCHOR_FRACTION = Scalar{0.5};
    const auto curvatureAtAnchorLimit =
        design.mNumeratorCurvature + design.mNumeratorCurvatureRange;
    return design.mAnchorFraction >= Scalar{} && design.mAnchorFraction <= Scalar{1} &&
           (design.mAnchorFraction >= MIN_ANCHOR_FRACTION ||
            !(design.mAnchorFraction > Scalar{})) &&
           design.mNumeratorCurvature > Scalar{-1} && design.mNumeratorCurvature <= Scalar{} &&
           curvatureAtAnchorLimit > Scalar{-1} && curvatureAtAnchorLimit <= Scalar{};
}

template <typename Scalar> bool validWideTilt(const sWideTiltDesign<Scalar>& tilt) noexcept {
    if (tilt.mSectionPairs == 0 || tilt.mSectionPairs > MAX_BAND_SECTIONS)
        return false;
    const auto octaves = tilt.mSpacingOctaves * static_cast<Scalar>(2 * tilt.mSectionPairs - 1);
    const auto lastShelf = tilt.mFirstShelfHz * std::exp2(octaves);
    return validRange(tilt.mFirstShelfHz, lastShelf) &&
           validRange(tilt.mSpacingOctaves, tilt.mSpacingOctaves) &&
           validRange(tilt.mSlopePerGainDb, tilt.mSlopePerGainDb);
}

} // namespace

float minimumSlopeDb(eBandShape shape) noexcept {
    switch (shape) {
    case eBandShape::LOW_CUT:
    case eBandShape::HIGH_CUT:
    case eBandShape::BAND_PASS:
        return MINIMUM_CUT_SLOPE_DB;
    case eBandShape::BELL:
    case eBandShape::NOTCH:
        return SLOPE_DB_PER_BIQUAD;
    default:
        return MINIMUM_SHELF_SLOPE_DB;
    }
}

bool isBrickwall(eBandShape shape, float slopeDb) noexcept {
    return isCut(shape) && slopeDb > MAX_SLOPE_DB + SLOPE_LANDMARK_TOLERANCE_DB;
}

bool supportsQuality(eBandShape shape, float slopeDb) noexcept {
    const auto firstOrderShelf =
        isShelf(shape) && std::abs(slopeDb - MINIMUM_SHELF_SLOPE_DB) <= SLOPE_LANDMARK_TOLERANCE_DB;
    return !firstOrderShelf && !isBrickwall(shape, slopeDb);
}

std::uint8_t placementChannel(eBandPlacement placement) noexcept {
    return placement == eBandPlacement::RIGHT || placement == eBandPlacement::SIDE ? 1 : 0;
}

bool isCut(eBandShape shape) noexcept {
    return shape == eBandShape::LOW_CUT || shape == eBandShape::HIGH_CUT;
}

bool supportsGain(eBandShape shape) noexcept {
    return shape == eBandShape::BELL || shape == eBandShape::LOW_SHELF ||
           shape == eBandShape::HIGH_SHELF || shape == eBandShape::TILT_SHELF ||
           shape == eBandShape::FLAT_TILT;
}

template <typename Scalar>
bool sBandSettings<Scalar>::operator==(const sBandSettings& other) const noexcept {
    return isSameValue(mFrequencyHz, other.mFrequencyHz) && isSameValue(mGainDb, other.mGainDb) &&
           isSameValue(mQ, other.mQ) && mUsed == other.mUsed && mBypassed == other.mBypassed &&
           mShape == other.mShape && mPlacement == other.mPlacement &&
           isSameValue(mSlopeDb, other.mSlopeDb);
}

template <typename Scalar>
bool CAtomEq<Scalar>::sBandFilter::hasSameTopology(const sBandFilter& other) const noexcept {
    return mShape == other.mShape && mPlacement == other.mPlacement &&
           mCascade.mCount == other.mCascade.mCount;
}

template <typename Scalar>
CAtomEq<Scalar>::CAtomEq(std::uint32_t bandCount, sEqLimits<Scalar> limits)
    : mLimits(limits), mBands(bandCount) {
    if (bandCount == 0)
        throw std::invalid_argument("EQ atom requires at least one band");
    if (!validRange(limits.mMinimumFrequencyHz, limits.mMaximumFrequencyHz) ||
        !validRange(limits.mMinimumQ, limits.mMaximumQ))
        throw std::invalid_argument("Invalid EQ design limits");
    if (!std::isfinite(limits.mShelfQExponent) || limits.mShelfQExponent <= 0)
        throw std::invalid_argument("Invalid EQ slope design");
    if (!(limits.mSteepBandPassAnchorFraction > Scalar{} &&
          limits.mSteepBandPassAnchorFraction < Scalar{1}))
        throw std::invalid_argument("Invalid band-pass fit anchor");
    if (!validWideBandPass(limits.mWideBandPass))
        throw std::invalid_argument("Invalid wide band-pass design");
    if (!validWideTilt(limits.mWideTilt))
        throw std::invalid_argument("Invalid wide tilt design");
    const auto wordCount = bandWord(bandCount - 1) + 1;
    for (auto& channel : mChannels) {
        channel.mBands.resize(bandCount);
        channel.mActiveBands.resize(wordCount);
    }
    mLeftRightRunBands.resize(wordCount);
    mMidSideRunBands.resize(wordCount);
}

template <typename Scalar> void CAtomEq<Scalar>::prepare(Scalar sampleRateHz) noexcept {
    mSampleRateHz = sampleRateHz;
    mBandFadeSamples = std::max(1u, static_cast<std::uint32_t>(mSampleRateHz * BAND_FADE_SECONDS));
    mWetStep = Scalar{1} / static_cast<Scalar>(mBandFadeSamples);
    for (auto& channel : mChannels) {
        std::fill(channel.mBands.begin(), channel.mBands.end(), sChannelBand{});
        std::fill(channel.mActiveBands.begin(), channel.mActiveBands.end(), 0u);
    }
    for (std::uint32_t slot = 0; slot < mBands.size(); ++slot) {
        const auto settings = mBands[slot].mSettings;
        setBand(slot, settings);
    }
}

template <typename Scalar> void CAtomEq<Scalar>::reset() noexcept {
    for (auto& channel : mChannels)
        std::ranges::fill(channel.mBands, sChannelBand{});
    for (std::uint32_t slot = 0; slot < mBands.size(); ++slot) {
        mBands[slot].mFilter.mPlacementTransitionOut = false;
        updateBandChannels(slot, false);
    }
}

template <typename Scalar>
void CAtomEq<Scalar>::setBand(std::uint32_t slot, const sBandSettings<Scalar>& settings,
                              bool fade) noexcept {
    auto band = mBands[slot];
    updateBand(band, settings);
    replaceBand(slot, band, fade);
}

template <typename Scalar>
void CAtomEq<Scalar>::takeBand(std::uint32_t slot, const CAtomEq& source, bool fade) noexcept {
    auto band = source.mBands[slot];
    // The source has no filter for this band.
    if (!band.mTargetWet) {
        setBand(slot, band.mSettings, fade);
        return;
    }
    band.mFilter.mPlacementTransitionOut = false;
    replaceBand(slot, band, fade);
}

template <typename Scalar>
void CAtomEq<Scalar>::replaceBand(std::uint32_t slot, const sBand& next, bool fade) noexcept {
    auto& band = mBands[slot];
    const auto oldPlacement = band.mFilter.mPlacement;
    const auto wasTransitioning = band.mFilter.mPlacementTransitionOut;
    const auto transitionPlacement = band.mFilter.mOldPlacement;
    band = next;
    if (!fade) {
        band.mFilter.mPlacementTransitionOut = false;
        updateBandChannels(slot, false);
        return;
    }

    if (wasTransitioning) {
        band.mFilter.mPlacementTransitionOut = true;
        band.mFilter.mOldPlacement = transitionPlacement;
        return;
    }

    if (oldPlacement != band.mFilter.mPlacement) {
        beginPlacementChange(slot, oldPlacement);
        return;
    }

    updateBandChannels(slot, true);
}

template <typename Scalar>
void CAtomEq<Scalar>::updateBandChannels(std::uint32_t slot, bool fade) noexcept {
    const auto& band = mBands[slot];
    for (std::uint32_t channel = 0; channel < mChannels.size(); ++channel) {
        auto& channelState = mChannels[channel];
        auto& state = channelState.mBands[slot];
        const auto targetWet = band.mTargetWet && (channelsForPlacement(band.mFilter.mPlacement) &
                                                   bandBit(channel)) != 0;
        updateChannelBand(state, band, fade, targetWet);
        if (targetWet || state.mWetSamples != 0)
            channelState.mActiveBands[bandWord(slot)] |= bandBit(slot);
        else
            channelState.mActiveBands[bandWord(slot)] &= ~bandBit(slot);
    }
}

template <typename Scalar>
void CAtomEq<Scalar>::beginPlacementChange(std::uint32_t slot, eBandPlacement previous) noexcept {
    auto& band = mBands[slot];
    const auto oldChannels = channelsForPlacement(previous);
    auto hasOldState = false;
    for (std::uint32_t channel = 0; channel < mChannels.size(); ++channel) {
        auto& channelState = mChannels[channel];
        auto& state = channelState.mBands[slot];
        if ((oldChannels & bandBit(channel)) != 0 && state.mWetSamples != 0) {
            hasOldState = true;
            channelState.mActiveBands[bandWord(slot)] |= bandBit(slot);
        } else {
            state = {};
            state.mFilter = band.mFilter;
            channelState.mActiveBands[bandWord(slot)] &= ~bandBit(slot);
        }
    }
    if (hasOldState) {
        band.mFilter.mPlacementTransitionOut = true;
        band.mFilter.mOldPlacement = previous;
    } else {
        updateBandChannels(slot, false);
    }
}

template <typename Scalar>
void CAtomEq<Scalar>::updateChannelBand(sChannelBand& state, const sBand& band, bool fade,
                                        bool targetWet) const noexcept {
    const auto sameTopology = state.mFilter.hasSameTopology(band.mFilter);
    if (!fade) {
        if (!sameTopology || !targetWet)
            state = {};
        state.mWetSamples = targetWet ? mBandFadeSamples : 0;
        state.mFilter = band.mFilter;
    } else if (targetWet && (sameTopology || state.mWetSamples == 0)) {
        state.mFilter = band.mFilter;
    }
}

template <typename Scalar>
std::uint32_t CAtomEq<Scalar>::channelsForPlacement(eBandPlacement placement) noexcept {
    return placement == eBandPlacement::STEREO ? bandBit(0) | bandBit(1)
                                               : bandBit(placementChannel(placement));
}

template <typename Scalar>
eBandPlacement CAtomEq<Scalar>::activePlacement(std::uint32_t slot) const noexcept {
    const auto& filter = mBands[slot].mFilter;
    return filter.mPlacementTransitionOut ? filter.mOldPlacement : filter.mPlacement;
}

template <typename Scalar> bool CAtomEq<Scalar>::collectRunBands() noexcept {
    std::uint32_t midSideBands = 0;
    for (std::uint32_t word = 0; word < mMidSideRunBands.size(); ++word) {
        const auto active = mChannels[0].mActiveBands[word] | mChannels[1].mActiveBands[word];
        std::uint32_t midSide = 0;
        for (auto bands = active; bands != 0; bands &= bands - 1) {
            const auto bit = static_cast<std::uint32_t>(std::countr_zero(bands));
            if (isMidSide(activePlacement(word * BITS_PER_WORD + bit)))
                midSide |= bandBit(bit);
        }
        mLeftRightRunBands[word] = active & ~midSide;
        mMidSideRunBands[word] = midSide;
        midSideBands |= midSide;
    }
    return midSideBands != 0;
}

template <typename Scalar>
void CAtomEq<Scalar>::process(tChannels channels, std::uint32_t sampleCount) noexcept {
    if (sampleCount == 0)
        return;
    // Left and right filters do not commute with mid and side filters. Running each kind as one
    // group makes the response independent of the slot order.
    const auto hasMidSide = collectRunBands();
    processGroup(mLeftRightRunBands, channels, sampleCount);
    if (!hasMidSide)
        return;
    const auto stereo = channels.size() == CHANNEL_COUNT;
    if (stereo)
        NDspAtoms::encodeMidSide(std::span{channels[0], sampleCount},
                                 std::span{channels[1], sampleCount});
    processGroup(mMidSideRunBands, channels, sampleCount);
    if (stereo)
        NDspAtoms::decodeMidSide(std::span{channels[0], sampleCount},
                                 std::span{channels[1], sampleCount});
}

template <typename Scalar>
void CAtomEq<Scalar>::processGroup(std::span<const std::uint32_t> group, tChannels channels,
                                   std::uint32_t sampleCount) noexcept {
    const auto stereo = channels.size() == CHANNEL_COUNT;
    CSectionQueue<CHANNEL_COUNT, Scalar, tSection, sIntegrators> queue{
        {channels[0], stereo ? channels[1] : nullptr}, sampleCount};
    for (std::uint32_t word = 0; word < group.size(); ++word)
        for (auto bands = group[word]; bands != 0; bands &= bands - 1) {
            const auto slot =
                word * BITS_PER_WORD + static_cast<std::uint32_t>(std::countr_zero(bands));
            if (stereo && queueSteadyStereo(slot, queue))
                continue;
            // The other bands keep their place in the order, so nothing changes in mid-sound.
            queue.flush();
            processSlot(slot, channels, sampleCount);
        }
    queue.flush();
}

template <typename Scalar>
void CAtomEq<Scalar>::processSlot(std::uint32_t slot, tChannels channels,
                                  std::uint32_t sampleCount) noexcept {
    const auto transitionOut = mBands[slot].mFilter.mPlacementTransitionOut;
    const auto targetWet = !transitionOut && mBands[slot].mTargetWet;
    processPlacementSlot(slot, activePlacement(slot), targetWet, channels, sampleCount);
    if (transitionOut)
        finishPlacementTransition(slot);
}

template <typename Scalar>
template <typename Queue>
bool CAtomEq<Scalar>::queueSteadyStereo(std::uint32_t slot, Queue& queue) noexcept {
    const auto& band = mBands[slot];
    const auto& filter = band.mFilter;
    if (filter.mPlacementTransitionOut || !band.mTargetWet ||
        filter.mPlacement != eBandPlacement::STEREO)
        return false;
    std::array<sChannelBand*, CHANNEL_COUNT> states{&mChannels[0].mBands[slot],
                                                    &mChannels[1].mBands[slot]};
    if (std::ranges::any_of(states, [&](const auto* state) {
            return state->mWetSamples != mBandFadeSamples ||
                   !state->mFilter.hasSameTopology(filter);
        }))
        return false;
    queueSections(states, queue);
    return true;
}

template <typename Scalar>
template <std::size_t Lanes, typename Queue>
void CAtomEq<Scalar>::queueSections(const std::array<sChannelBand*, Lanes>& states,
                                    Queue& queue) noexcept {
    const auto& cascade = states[0]->mFilter.mCascade;
    for (std::uint32_t section = 0; section < cascade.mCount; ++section)
        queue.add(cascade.mSections[section], selectFromLanes(states, [section](auto& state) {
                      return &state.mSections[section];
                  }));
}

template <typename Scalar>
void CAtomEq<Scalar>::processPlacementSlot(std::uint32_t slot, eBandPlacement placement,
                                           bool targetWet, tChannels channels,
                                           std::uint32_t sampleCount) noexcept {
    switch (placement) {
    case eBandPlacement::STEREO:
        for (std::uint32_t channel = 0; channel < channels.size(); ++channel)
            processBandOnChannel(slot, channel, targetWet, channels, sampleCount);
        break;
    case eBandPlacement::LEFT:
    case eBandPlacement::MID:
        processBandOnChannel(slot, 0, targetWet, channels, sampleCount);
        break;
    case eBandPlacement::RIGHT:
    case eBandPlacement::SIDE:
        processBandOnChannel(slot, 1, targetWet, channels, sampleCount);
        break;
    }
}

template <typename Scalar>
void CAtomEq<Scalar>::processBandOnChannel(std::uint32_t slot, std::uint32_t channel,
                                           bool targetWet, tChannels channels,
                                           std::uint32_t sampleCount) noexcept {
    auto& audioChannel = mChannels[channel];
    if (channel >= channels.size()) {
        audioChannel.mBands[slot].mWetSamples = 0;
        audioChannel.mActiveBands[bandWord(slot)] &= ~bandBit(slot);
        return;
    }
    if ((audioChannel.mActiveBands[bandWord(slot)] & bandBit(slot)) == 0)
        return;
    auto& state = audioChannel.mBands[slot];
    processBand({channels[channel], sampleCount}, mBands[slot], state, targetWet);
    if (targetWet || state.mWetSamples != 0)
        audioChannel.mActiveBands[bandWord(slot)] |= bandBit(slot);
    else
        audioChannel.mActiveBands[bandWord(slot)] &= ~bandBit(slot);
}

template <typename Scalar>
void CAtomEq<Scalar>::finishPlacementTransition(std::uint32_t slot) noexcept {
    auto& band = mBands[slot];
    const auto oldChannels = channelsForPlacement(band.mFilter.mOldPlacement);
    for (std::uint32_t channel = 0; channel < mChannels.size(); ++channel)
        if ((oldChannels & bandBit(channel)) != 0 &&
            mChannels[channel].mBands[slot].mWetSamples != 0)
            return;
    band.mFilter.mPlacementTransitionOut = false;
    for (std::uint32_t channel = 0; channel < mChannels.size(); ++channel) {
        auto& audioChannel = mChannels[channel];
        auto& state = audioChannel.mBands[slot];
        state = {};
        state.mFilter = band.mFilter;
        const auto targetWet = band.mTargetWet && (channelsForPlacement(band.mFilter.mPlacement) &
                                                   bandBit(channel)) != 0;
        if (targetWet)
            audioChannel.mActiveBands[bandWord(slot)] |= bandBit(slot);
        else
            audioChannel.mActiveBands[bandWord(slot)] &= ~bandBit(slot);
    }
}

template <typename Scalar>
void CAtomEq<Scalar>::processBand(std::span<Scalar> samples, const sBand& band, sChannelBand& state,
                                  bool targetWet) const noexcept {
    const auto switchTopology = !state.mFilter.hasSameTopology(band.mFilter);
    const auto processed = processBandRun(samples, !switchTopology && targetWet, state);
    if (state.mWetSamples != 0)
        return;

    state = {};
    if (!targetWet)
        return;
    state.mFilter = band.mFilter;
    processBandRun(samples.subspan(processed), targetWet, state);
}

template <typename Scalar>
std::uint32_t CAtomEq<Scalar>::processBandRun(std::span<Scalar> samples, bool targetWet,
                                              sChannelBand& state) const noexcept {
    const auto count = static_cast<std::uint32_t>(samples.size());
    const auto remaining = targetWet ? mBandFadeSamples - state.mWetSamples : state.mWetSamples;
    const auto ramp = std::min(count, remaining > 0 ? remaining - 1 : 0);
    if (ramp != 0) {
        const auto step = targetWet ? mWetStep : -mWetStep;
        processFade(samples.first(ramp), static_cast<Scalar>(state.mWetSamples) * mWetStep, step,
                    state);
    }

    const auto elapsed = std::min(count, remaining);
    if (!targetWet) {
        state.mWetSamples -= elapsed;
        return elapsed; // Includes the dry hand-off sample when the fade finishes.
    }

    state.mWetSamples += elapsed;
    if (ramp < count)
        processSteady(samples.subspan(ramp), state);
    return count;
}

template <typename Scalar>
void CAtomEq<Scalar>::processSteady(std::span<Scalar> samples, sChannelBand& state) noexcept {
    CSectionQueue<1, Scalar, tSection, sIntegrators> queue{
        {samples.data()}, static_cast<std::uint32_t>(samples.size())};
    queueSections(std::array{&state}, queue);
    queue.flush();
}

template <typename Scalar>
void CAtomEq<Scalar>::processFade(std::span<Scalar> samples, Scalar wet, Scalar wetStep,
                                  sChannelBand& state) noexcept {
    // Short enough for the stack. The dry signal stays in the samples meanwhile.
    std::array<Scalar, FADE_CHUNK_SAMPLES> filteredBuffer;
    for (std::size_t start = 0; start < samples.size(); start += FADE_CHUNK_SAMPLES) {
        const auto chunk =
            samples.subspan(start, std::min(FADE_CHUNK_SAMPLES, samples.size() - start));
        const auto filtered = std::span<Scalar>{filteredBuffer}.first(chunk.size());
        std::ranges::copy(chunk, filtered.begin());
        processSteady(filtered, state);
        for (std::size_t sample = 0; sample < chunk.size(); ++sample) {
            wet += wetStep;
            chunk[sample] += wet * (filtered[sample] - chunk[sample]);
        }
    }
}

template <typename Scalar> Scalar CAtomEq<Scalar>::getMagnitude(Scalar frequencyHz) const noexcept {
    const auto point = makeResponsePoint(frequencyHz);
    Scalar power{1};
    for (const auto& band : mBands)
        power *= bandPower(band, point);
    return std::sqrt(power);
}

template <typename Scalar>
Scalar CAtomEq<Scalar>::getMagnitude(Scalar frequencyHz, std::uint32_t slot) const noexcept {
    return getMagnitude(makeResponsePoint(frequencyHz), slot);
}

template <typename Scalar>
Scalar CAtomEq<Scalar>::getMagnitude(sResponsePoint<Scalar> point,
                                     std::uint32_t slot) const noexcept {
    return std::sqrt(bandPower(mBands[slot], point));
}

template <typename Scalar>
Scalar CAtomEq<Scalar>::getMagnitude(sResponsePoint<Scalar> point,
                                     std::span<const std::uint32_t> slots) const noexcept {
    Scalar power{1};
    for (const auto slot : slots)
        power *= bandPower(mBands[slot], point);
    return std::sqrt(power);
}

template <typename Scalar>
const sBandSettings<Scalar>& CAtomEq<Scalar>::getBandSettings(std::uint32_t slot) const noexcept {
    return mBands[slot].mSettings;
}

template <typename Scalar>
std::complex<Scalar> CAtomEq<Scalar>::getBandResponse(sResponsePoint<Scalar> point,
                                                      std::uint32_t slot) const noexcept {
    auto response = std::complex<Scalar>{Scalar{1}, Scalar{}};
    for (const auto& section : responseSections(mBands[slot]))
        response *= section.response(point);
    return response;
}

template <typename Scalar>
Scalar CAtomEq<Scalar>::getComplementMagnitude(Scalar frequencyHz,
                                               std::uint32_t slot) const noexcept {
    return std::abs(Scalar{1} - getBandResponse(makeResponsePoint(frequencyHz), slot));
}

template <typename Scalar>
sResponsePoint<Scalar> CAtomEq<Scalar>::makeResponsePoint(Scalar frequencyHz) const noexcept {
    if (frequencyHz >= mSampleRateHz / Scalar{2})
        return {Scalar{0}, true};
    return {std::tan(std::numbers::pi_v<Scalar> * std::max(frequencyHz, Scalar{0}) / mSampleRateHz),
            false};
}

template <typename Scalar>
auto CAtomEq<Scalar>::responseSections(const sBand& band) noexcept -> std::span<const tSection> {
    const auto& cascade = band.mFilter.mCascade;
    return std::span{cascade.mSections}.first(band.mTargetWet ? cascade.mCount : 0);
}

template <typename Scalar>
Scalar CAtomEq<Scalar>::bandPower(const sBand& band, sResponsePoint<Scalar> point) noexcept {
    auto power = Scalar{1};
    for (const auto& section : responseSections(band))
        power *= section.power(point);
    return power;
}

template <typename Scalar>
void CAtomEq<Scalar>::updateBand(sBand& band,
                                 const sBandSettings<Scalar>& settings) const noexcept {
    band.mSettings = settings;
    // Only a brickwall needs its cutoff below Nyquist; the skirt of other cuts stays audible.
    const auto silent = isBrickwall(settings.mShape, static_cast<float>(settings.mSlopeDb)) &&
                        settings.mFrequencyHz >= mSampleRateHz / Scalar{2};
    band.mTargetWet = settings.mUsed && !settings.mBypassed && !silent;
    if (!band.mTargetWet)
        return;
    band.mFilter = {designBand(settings, mLimits, mSampleRateHz), settings.mShape,
                    settings.mPlacement};
    band.mTargetWet = band.mFilter.mCascade.mCount != 0;
}

template class CAtomEq<float>;
template class CAtomEq<double>;
template struct sBandSettings<float>;
template struct sBandSettings<double>;
} // namespace NDspAtoms
