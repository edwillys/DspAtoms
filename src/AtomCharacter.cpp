#include "DspAtoms/AtomCharacter.h"
#include "DspAtoms/RingBuffer.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <numbers>
#include <span>

namespace NDspAtoms {
namespace {
constexpr double MAX_DRIVE_DB = 24.0;
// Natural logarithm of the amplitude ratio of one decibel.
constexpr double LOG_RATIO_PER_DB = std::numbers::ln10_v<double> / 20.0;

constexpr std::size_t voiceIndexOf(eCharacterMode mode) noexcept {
    return mode == eCharacterMode::WARM ? 1 : 0;
}

template <typename Scalar> Scalar logCosh(Scalar magnitude) noexcept {
    if (magnitude < Scalar{1}) {
        const auto halfSinh = std::sinh(magnitude / Scalar{2});
        return std::log1p(Scalar{2} * halfSinh * halfSinh);
    }
    return magnitude + std::log1p(std::exp(Scalar{-2} * magnitude)) - std::numbers::ln2_v<Scalar>;
}

/** One side of the curve. The square term changes its sign below zero. */
template <typename Scalar> struct sCurveSide {
    Scalar mKnee;
    Scalar mRange;
    Scalar mTanhShare;
    Scalar mSquare;
};

template <typename Scalar>
sCurveSide<Scalar> curveSide(const sCharacterCurve& curve, Scalar input) noexcept {
    const auto negative = input < Scalar{0};
    const auto& knee = negative ? curve.mNegative : curve.mPositive;
    return {static_cast<Scalar>(knee.mStart), static_cast<Scalar>(knee.mRange),
            static_cast<Scalar>(knee.mTanhShare),
            static_cast<Scalar>(negative ? -curve.mSquare : curve.mSquare)};
}

/** How far the curve departs from a straight line, before its gain. */
template <typename Scalar> Scalar curveBend(const sCharacterCurve& curve, Scalar input) noexcept {
    const auto side = curveSide(curve, input);
    const auto magnitude = std::abs(input);
    auto shaped = magnitude;
    if (magnitude > side.mKnee) {
        const auto position = (magnitude - side.mKnee) / side.mRange;
        shaped = side.mKnee + side.mRange * std::lerp(-std::expm1(-position), std::tanh(position),
                                                      side.mTanhShare);
    }
    return std::copysign(Scalar{1}, input) * (shaped + side.mSquare * shaped * shaped - magnitude);
}

/** Antiderivative of curveBend(), zero at zero. */
template <typename Scalar>
Scalar bendPrimitive(const sCharacterCurve& curve, Scalar input) noexcept {
    constexpr auto THIRD = Scalar{1} / Scalar{3};
    const auto side = curveSide(curve, input);
    const auto magnitude = std::abs(input);
    const auto linear = std::min(magnitude, side.mKnee);
    auto level = linear * linear / Scalar{2};
    auto square = linear * linear * linear * THIRD;
    if (magnitude > side.mKnee) {
        const auto position = (magnitude - side.mKnee) / side.mRange;
        const auto rangeSquared = side.mRange * side.mRange;
        const auto exponential = -std::expm1(-position);
        const auto tanhArea = side.mTanhShare > Scalar{0} ? logCosh(position) : Scalar{0};
        const auto area = std::lerp(position - exponential, tanhArea, side.mTanhShare);
        level += side.mKnee * side.mRange * position + rangeSquared * area;
        square += side.mKnee * side.mKnee * side.mRange * position +
                  Scalar{2} * side.mKnee * rangeSquared * area +
                  rangeSquared * side.mRange *
                      (position - exponential - exponential * exponential / Scalar{2});
    }
    return level + side.mSquare * square - magnitude * magnitude / Scalar{2};
}
} // namespace

template <typename Scalar>
CAtomCharacter<Scalar>::CAtomCharacter(const sCharacterCurves& curves) noexcept
    : mCurves{curves.mSubtle, curves.mWarm} {}

template <typename Scalar>
std::uint32_t CAtomCharacter<Scalar>::latencySamples(eCharacterOversampling oversampling) noexcept {
    switch (oversampling) {
    case eCharacterOversampling::X2:
        return static_cast<std::uint32_t>(CHalfBandOversampler<Scalar>::LATENCY_2X_SAMPLES);
    case eCharacterOversampling::X4:
        return static_cast<std::uint32_t>(CHalfBandOversampler<Scalar>::LATENCY_4X_SAMPLES);
    case eCharacterOversampling::X1:
    default:
        return 0;
    }
}

template <typename Scalar> void CAtomCharacter<Scalar>::prepare(Scalar sampleRateHz) noexcept {
    mSampleRateHz = std::max(sampleRateHz, Scalar{1});
    mParameterSmoothing =
        Scalar{1} - std::exp(Scalar{-1} / (mSampleRateHz * PARAMETER_SMOOTHING_SECONDS));
    mModeFadeSamples =
        std::max(std::uint32_t{1}, static_cast<std::uint32_t>(mSampleRateHz * MODE_FADE_SECONDS));
    mModeFadeRemaining = 0;
    mMode = mTargetMode = mRequestedMode;
    mDrive = mTargetDrive;
    mMix = mTargetMix;
    mAdaaBlend = mTargetAdaaBlend;
    for (std::size_t voice = 0; voice < VOICE_COUNT; ++voice) {
        const auto cornerHz = static_cast<Scalar>(mCurves[voice].mBassCornerHz);
        const auto zeroHz = cornerHz * static_cast<Scalar>(mCurves[voice].mBassBoost);
        mEmphasis[voice] = {
            designShelf({.mPoleHz = cornerHz, .mZeroHz = zeroHz}),
            designShelf({.mPoleHz = zeroHz, .mZeroHz = cornerHz}),
            designShelf({.mPoleHz = static_cast<Scalar>(mCurves[voice].mOffsetBlockerHz),
                         .mZeroHz = Scalar{0}})};
    }
    resetProcessingState();
}

template <typename Scalar>
typename CAtomCharacter<Scalar>::sFirstOrder
CAtomCharacter<Scalar>::designShelf(sShelf shelf) const noexcept {
    // Bilinear transform of (s + zero) / (s + pole): unity at the top, zero / pole at DC.
    const auto warp = [this](Scalar frequencyHz) {
        return std::tan(std::numbers::pi_v<Scalar> * frequencyHz / mSampleRateHz);
    };
    const auto pole = warp(shelf.mPoleHz);
    const auto zero = warp(shelf.mZeroHz);
    const auto scale = Scalar{1} / (Scalar{1} + pole);
    return {(Scalar{1} + zero) * scale, (zero - Scalar{1}) * scale, (pole - Scalar{1}) * scale};
}

template <typename Scalar>
Scalar CAtomCharacter<Scalar>::filter(Scalar input, const sFirstOrder& section,
                                      Scalar& state) noexcept {
    const auto output = section.mB0 * input + state;
    state = section.mB1 * input - section.mA1 * output;
    return output;
}

template <typename Scalar>
void CAtomCharacter<Scalar>::setSettings(const sCharacterSettings<Scalar>& settings) noexcept {
    constexpr auto maxDriveDb = static_cast<Scalar>(MAX_DRIVE_DB);
    mTargetDrive = std::exp(std::clamp(settings.mDriveDb, -maxDriveDb, maxDriveDb) *
                            static_cast<Scalar>(LOG_RATIO_PER_DB));
    mTargetMix = std::clamp(settings.mMix, Scalar{0}, Scalar{1});
    mTargetAdaaBlend = settings.mAdaaEnabled ? Scalar{1} : Scalar{0};
    if (mOversampling != settings.mOversampling) {
        mOversampling = settings.mOversampling;
        resetProcessingState();
    }
    mRequestedMode = settings.mMode;
    if (mModeFadeSamples == 0) {
        mMode = mTargetMode = mRequestedMode;
        return;
    }
    if (mModeFadeRemaining == 0 && mRequestedMode != mMode)
        startModeFade();
}

template <typename Scalar> void CAtomCharacter<Scalar>::startModeFade() noexcept {
    mTargetMode = mRequestedMode;
    mModeFadeRemaining = mModeFadeSamples;
    if (mTargetMode == eCharacterMode::CLEAN)
        return;
    for (auto& channel : mChannels)
        channel.mVoices[voiceIndexOf(mTargetMode)] = {};
}

template <typename Scalar> void CAtomCharacter<Scalar>::finishModeFade() noexcept {
    mModeFadeRemaining = 0;
    mMode = mTargetMode;
    if (mRequestedMode != mMode)
        startModeFade();
}

template <typename Scalar>
Scalar CAtomCharacter<Scalar>::shapeSample(Scalar input, sShaping shaping, std::size_t voiceIndex,
                                           sVoice& voice) const noexcept {
    // The quotient needs double precision; near cancellation the midpoint is accurate enough.
    constexpr auto RELATIVE_ADAA_CUTOFF = tWide{0x1p-17};
    const auto& curve = mCurves[voiceIndex];
    const auto driven = static_cast<tWide>(input * shaping.mDrive);
    const auto previous = static_cast<tWide>(voice.mPreviousInput);
    const auto primitive = bendPrimitive(curve, driven);
    const auto difference = driven - previous;
    const auto scale = std::max(tWide{1}, std::max(std::abs(driven), std::abs(previous)));
    const auto averaged = std::abs(difference) > RELATIVE_ADAA_CUTOFF * scale
                              ? (primitive - voice.mPreviousPrimitive) / difference
                              : curveBend(curve, (driven + previous) / tWide{2});
    voice.mPreviousInput = static_cast<Scalar>(driven);
    voice.mPreviousPrimitive = primitive;
    const auto blend = static_cast<tWide>(shaping.mAdaaBlend);
    const auto bend = shaping.mAdaaBlend < Scalar{1}
                          ? std::lerp(curveBend(curve, driven), averaged, blend)
                          : averaged;
    // The average lies half a sample back. Extrapolate, so it lines up with the clean signal.
    const auto change = bend - static_cast<tWide>(voice.mPreviousBend);
    const auto aligned = bend + blend * change / tWide{2};
    voice.mPreviousBend = static_cast<Scalar>(bend);
    // The straight part needs no anti-aliasing, so it keeps its treble.
    const auto gain = static_cast<tWide>(curve.mGain);
    return static_cast<Scalar>(gain * aligned + (gain - tWide{1}) * driven) / shaping.mDrive;
}

template <typename Scalar>
template <std::size_t Rate>
void CAtomCharacter<Scalar>::shapeSamples(std::span<Scalar> samples, std::size_t voiceIndex,
                                          sVoice& voice) const noexcept {
    for (std::size_t start = 0; start < samples.size(); start += Rate) {
        const sShaping shaping{mDriveRamp[start / Rate], mAdaaRamp[start / Rate]};
        for (auto& sample : samples.subspan(start, Rate))
            sample = shapeSample(sample, shaping, voiceIndex, voice);
    }
}

template <typename Scalar>
void CAtomCharacter<Scalar>::shapeBlock(std::span<Scalar> samples, std::size_t voiceIndex,
                                        sVoice& voice) const noexcept {
    constexpr std::size_t DOUBLE = 2;
    constexpr std::size_t QUADRUPLE = 4;
    if (mOversampling == eCharacterOversampling::X1) {
        shapeSamples<1>(samples, voiceIndex, voice);
        return;
    }
    std::array<Scalar, DOUBLE * CHUNK_SAMPLES> doubledBuffer;
    const auto doubled = std::span<Scalar>{doubledBuffer}.first(DOUBLE * samples.size());
    voice.mStage1.upsample2x(samples, doubled);
    if (mOversampling == eCharacterOversampling::X2) {
        shapeSamples<DOUBLE>(doubled, voiceIndex, voice);
    } else {
        std::array<Scalar, QUADRUPLE * CHUNK_SAMPLES> quadrupledBuffer;
        const auto quadrupled =
            std::span<Scalar>{quadrupledBuffer}.first(QUADRUPLE * samples.size());
        voice.mStage2.upsample2x(doubled, quadrupled);
        shapeSamples<QUADRUPLE>(quadrupled, voiceIndex, voice);
        voice.mStage2.downsample2x(quadrupled, doubled);
    }
    voice.mStage1.downsample2x(doubled, samples);
}

template <typename Scalar>
void CAtomCharacter<Scalar>::processVoice(const sSignal& signal, eCharacterMode mode,
                                          sChannelState& state,
                                          std::span<Scalar> added) const noexcept {
    if (mode == eCharacterMode::CLEAN) {
        std::ranges::fill(added, Scalar{0});
        return;
    }
    const auto voiceIndex = voiceIndexOf(mode);
    const auto& emphasis = mEmphasis[voiceIndex];
    auto& voice = state.mVoices[voiceIndex];
    for (std::size_t sample = 0; sample < added.size(); ++sample)
        added[sample] = filter(signal.mInput[sample], emphasis.mBoost, voice.mBoostState);
    shapeBlock(added, voiceIndex, voice);
    const auto cleanShare = mCurves[voiceIndex].mBlocksCleanSignal ? Scalar{1} : Scalar{0};
    for (std::size_t sample = 0; sample < added.size(); ++sample) {
        const auto levelled = filter(added[sample], emphasis.mCut, voice.mCutState);
        const auto clean = cleanShare * signal.mDry[sample];
        added[sample] =
            filter(clean + levelled, emphasis.mOffsetBlocker, voice.mBlockerState) - clean;
    }
}

template <typename Scalar>
void CAtomCharacter<Scalar>::delayDry(std::span<const Scalar> input, std::span<Scalar> dry,
                                      sChannelState& state) const noexcept {
    const std::span<Scalar> ring{state.mDryDelay};
    const auto delay = latencySamples();
    const auto start = state.mDryDelayWrite;
    state.mDryDelayWrite = writeRing(ring, start, input);
    readRing(std::span<const Scalar>{ring},
             start >= delay ? start - delay : start + ring.size() - delay, dry);
}

template <typename Scalar>
void CAtomCharacter<Scalar>::advanceControls(std::uint32_t sampleCount) noexcept {
    for (std::uint32_t sample = 0; sample < sampleCount; ++sample) {
        mDrive += mParameterSmoothing * (mTargetDrive - mDrive);
        mMix += mParameterSmoothing * (mTargetMix - mMix);
        mAdaaBlend += mParameterSmoothing * (mTargetAdaaBlend - mAdaaBlend);
        mDriveRamp[sample] = mDrive;
        mMixRamp[sample] = mMix;
        mAdaaRamp[sample] = mAdaaBlend;
    }
}

template <typename Scalar>
void CAtomCharacter<Scalar>::processChunk(std::span<Scalar> samples,
                                          sChannelState& state) const noexcept {
    tChunk dryBuffer, addedBuffer;
    const auto dry = std::span<Scalar>{dryBuffer}.first(samples.size());
    const auto added = std::span<Scalar>{addedBuffer}.first(samples.size());
    delayDry(samples, dry, state);
    const sSignal signal{samples, dry};
    processVoice(signal, mMode, state, added);
    if (mModeFadeRemaining != 0) {
        tChunk nextBuffer;
        const auto next = std::span<Scalar>{nextBuffer}.first(samples.size());
        processVoice(signal, mTargetMode, state, next);
        const auto step = Scalar{1} / static_cast<Scalar>(mModeFadeSamples);
        auto blend = Scalar{1} - static_cast<Scalar>(mModeFadeRemaining) * step;
        for (std::size_t sample = 0; sample < samples.size(); ++sample) {
            blend += step;
            added[sample] = std::lerp(added[sample], next[sample], blend);
        }
    }
    for (std::size_t sample = 0; sample < samples.size(); ++sample)
        samples[sample] = dry[sample] + mMixRamp[sample] * added[sample];
}

template <typename Scalar>
std::uint32_t CAtomCharacter<Scalar>::beginChunk(std::uint32_t sampleCount) noexcept {
    // The sample that ends a fade already belongs to the new mode alone.
    if (mModeFadeRemaining == 1)
        finishModeFade();
    const auto length = std::min(CHUNK_SAMPLES, sampleCount);
    return mModeFadeRemaining != 0 ? std::min(length, mModeFadeRemaining - 1) : length;
}

template <typename Scalar>
void CAtomCharacter<Scalar>::process(tChannels channels, std::uint32_t sampleCount) noexcept {
    const auto channelCount = std::min(channels.size(), mChannels.size());
    for (std::uint32_t start = 0; start < sampleCount;) {
        const auto length = beginChunk(sampleCount - start);
        if (mMode == eCharacterMode::CLEAN && mTargetMode == eCharacterMode::CLEAN) {
            processClean(channels.first(channelCount), start, length);
        } else {
            advanceControls(length);
            for (std::size_t channel = 0; channel < channelCount; ++channel)
                processChunk({channels[channel] + start, length}, mChannels[channel]);
        }
        mModeFadeRemaining -= std::min(length, mModeFadeRemaining);
        start += length;
    }
}

template <typename Scalar>
void CAtomCharacter<Scalar>::processClean(tChannels channels, std::uint32_t start,
                                          std::uint32_t sampleCount) noexcept {
    // Nothing is shaped, so the controls can jump to their targets.
    mDrive = mTargetDrive;
    mMix = mTargetMix;
    mAdaaBlend = mTargetAdaaBlend;
    if (latencySamples() == 0)
        return;
    for (std::size_t channel = 0; channel < channels.size(); ++channel) {
        const std::span samples{channels[channel] + start, sampleCount};
        delayDry(samples, samples, mChannels[channel]);
    }
}

template <typename Scalar> std::uint32_t CAtomCharacter<Scalar>::latencySamples() const noexcept {
    return latencySamples(mOversampling);
}

template <typename Scalar> void CAtomCharacter<Scalar>::resetProcessingState() noexcept {
    mChannels = {};
}

template class CAtomCharacter<float>;
template class CAtomCharacter<double>;
} // namespace NDspAtoms
