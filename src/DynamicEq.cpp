#include "DspAtoms/DynamicEq.h"

#include "DspAtoms/Utils.h"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <numbers>
#include <span>

namespace NDspAtoms {
namespace {
constexpr double AMPLITUDE_DB_SCALE = 20.0;
constexpr double MILLISECONDS_PER_SECOND = 1000.0;
constexpr double MIN_PEAK_RELEASE_MS = 3.0;
constexpr double MIN_SMOOTHING_MS = 0.1;
} // namespace

template <typename Scalar>
Scalar sLevelTracking<Scalar>::fadeCoefficient(Scalar elapsedSeconds) const noexcept {
    return Scalar{1} - std::exp(-elapsedSeconds / mFadeSeconds);
}

template <typename Scalar>
Scalar sLevelTracking<Scalar>::follow(Scalar trackedDb, Scalar levelDb,
                                      Scalar fadeCoefficient) const noexcept {
    const auto fadeTargetDb = levelDb - mFadeDepthDb;
    return std::max({mFloorDb, levelDb, trackedDb + fadeCoefficient * (fadeTargetDb - trackedDb)});
}

template <typename Scalar>
Scalar calculateDynamicGainDb(Scalar levelDb, Scalar thresholdDb, Scalar rangeDb,
                              Scalar kneeDb) noexcept {
    const auto distance = levelDb - thresholdDb;
    const auto halfKnee = kneeDb / Scalar{2};
    auto gain = std::max(distance, Scalar{0});
    if (std::abs(distance) < halfKnee) {
        const auto kneePosition = distance + halfKnee;
        gain = kneePosition * kneePosition / (Scalar{2} * kneeDb);
    }
    return std::copysign(std::min(std::abs(rangeDb), gain), rangeDb);
}

template <typename Scalar>
Scalar CDynamicDetector<Scalar>::smoothingCoefficient(Scalar timeMs, Scalar sampleRateHz) noexcept {
    const auto timeSeconds =
        std::max(timeMs, Scalar{MIN_SMOOTHING_MS}) / Scalar{MILLISECONDS_PER_SECOND};
    return smoothingStep(timeSeconds, sampleRateHz);
}

template <typename Scalar>
// NOLINTNEXTLINE(bugprone-easily-swappable-parameters) - Usual filter design order.
void CDynamicDetector<Scalar>::sSection::design(Scalar frequencyHz, Scalar quality,
                                                Scalar sampleRateHz) noexcept {
    constexpr auto MIN_NORMALIZED_FREQUENCY = Scalar{1.0e-5};
    constexpr auto MAX_NORMALIZED_FREQUENCY = Scalar{0.49};
    constexpr auto MIN_QUALITY = Scalar{0.1};
    const auto frequency =
        std::clamp(frequencyHz / sampleRateHz, MIN_NORMALIZED_FREQUENCY, MAX_NORMALIZED_FREQUENCY);
    const auto g = std::tan(std::numbers::pi_v<Scalar> * frequency);
    mDamping = Scalar{1} / std::max(quality, MIN_QUALITY);
    mA1 = Scalar{1} / (Scalar{1} + g * (g + mDamping));
    mA2 = g * mA1;
    mA3 = g * mA2;
}

template <typename Scalar>
typename CDynamicDetector<Scalar>::sSectionOutput
CDynamicDetector<Scalar>::sSection::process(Scalar input, sSectionState& state) const noexcept {
    const auto difference = input - state.mIntegrator2;
    const auto band = mA1 * state.mIntegrator1 + mA2 * difference;
    const auto low = state.mIntegrator2 + mA2 * state.mIntegrator1 + mA3 * difference;
    state.mIntegrator1 = Scalar{2} * band - state.mIntegrator1;
    state.mIntegrator2 = Scalar{2} * low - state.mIntegrator2;
    return {low, band * mDamping, input - mDamping * band - low};
}

template <typename Scalar> void CDynamicDetector<Scalar>::prepare(Scalar sampleRateHz) noexcept {
    mSampleRateHz = std::max(sampleRateHz, Scalar{1});
    mSettingsSet = false;
    clear();
}

template <typename Scalar>
void CDynamicDetector<Scalar>::setSettings(const sDynamicEqSettings<Scalar>& settings,
                                           Scalar centreHz, Scalar quality) noexcept {
    if (mSettingsSet && settings == mSettings && centreHz == mCentreHz && quality == mQuality)
        return;
    mSettings = settings;
    mCentreHz = centreHz;
    mQuality = quality;
    mSettingsSet = true;
    mRangeDb =
        std::clamp(settings.mRangeDb, Scalar{-MAX_DYNAMIC_RANGE_DB}, Scalar{MAX_DYNAMIC_RANGE_DB});
    mGainDb = std::clamp(mGainDb, std::min(mRangeDb, Scalar{0}), std::max(mRangeDb, Scalar{0}));
    mThresholdDb = std::clamp(settings.mThresholdDb, Scalar{MIN_DYNAMIC_THRESHOLD_DB}, Scalar{0});
    mKneeDb = std::max(settings.mKneeDb, Scalar{0});
    setTimes(settings.mAttackMs, settings.mReleaseMs);
    mTrackingCoefficient = settings.mTracking.fadeCoefficient(
        static_cast<Scalar>(GAIN_UPDATE_SAMPLES) / mSampleRateHz);
    designFilter();
}

template <typename Scalar> void CDynamicDetector<Scalar>::designFilter() noexcept {
    auto lowestHz = mCentreHz;
    if (mSettings.mDetectorMode == eDetectorMode::FREE) {
        lowestHz = std::sqrt(std::max(mSettings.mHighPassHz * mSettings.mLowPassHz, Scalar{0}));
        mFirstSection.design(mSettings.mHighPassHz, mSettings.mEdgeQuality, mSampleRateHz);
        mSecondSection.design(mSettings.mLowPassHz, mSettings.mEdgeQuality, mSampleRateHz);
    } else {
        mFirstSection.design(mCentreHz, mQuality, mSampleRateHz);
    }
    // Hold each peak for about one period so that low tones do not modulate the gain.
    const auto periodMs = Scalar{MILLISECONDS_PER_SECOND} / std::max(lowestHz, Scalar{1});
    mPeakReleaseCoefficient =
        smoothingCoefficient(std::max(periodMs, Scalar{MIN_PEAK_RELEASE_MS}), mSampleRateHz);
}

template <typename Scalar>
template <std::size_t Lanes, typename Mix>
void CDynamicDetector<Scalar>::runSection(const sSectionRun& run, const tInputs& inputs,
                                          tRunBlocks& filtered, const Mix& mix) noexcept {
    const auto section = *run.mSection;
    std::array<sSectionState, Lanes> states;
    for (std::size_t lane = 0; lane < Lanes; ++lane)
        states[lane] = mChannels[run.mFirstChannel + lane].*run.mState;
    for (std::size_t sample = 0; sample < run.mLength; ++sample)
        for (std::size_t lane = 0; lane < Lanes; ++lane)
            filtered[lane][sample] = mix(section.process(inputs[lane][sample], states[lane]));
    for (std::size_t lane = 0; lane < Lanes; ++lane)
        mChannels[run.mFirstChannel + lane].*run.mState = states[lane];
}

template <typename Scalar>
template <std::size_t Lanes>
// NOLINTNEXTLINE(bugprone-easily-swappable-parameters) - Position, then length.
void CDynamicDetector<Scalar>::filterRun(std::size_t firstChannel, const tInputs& inputs,
                                         std::size_t length, tRunBlocks& filtered) noexcept {
    // The mode picks one output of the first section; the free band adds a second section.
    const auto below = mSettings.mDetectorMode == eDetectorMode::BELOW ? Scalar{1} : Scalar{0};
    const auto band = mSettings.mDetectorMode == eDetectorMode::BAND ? Scalar{1} : Scalar{0};
    const auto above = Scalar{1} - below - band;
    runSection<Lanes>({&mFirstSection, &sChannelState::mFirst, firstChannel, length}, inputs,
                      filtered, [=](const sSectionOutput& output) {
                          return below * output.mLow + band * output.mBand + above * output.mHigh;
                      });
    if (mSettings.mDetectorMode == eDetectorMode::FREE)
        runSection<Lanes>({&mSecondSection, &sChannelState::mSecond, firstChannel, length},
                          {filtered[0].data(), filtered[1].data()}, filtered,
                          [](const sSectionOutput& output) { return output.mLow; });
}

template <typename Scalar> Scalar CDynamicDetector<Scalar>::gainDb() const noexcept {
    return mSettings.mEnabled ? mGainDb : Scalar{0};
}

template <typename Scalar>
void CDynamicDetector<Scalar>::process(std::span<const Scalar* const> channels,
                                       std::size_t sampleCount,
                                       std::span<Scalar* const> filteredChannels) noexcept {
    const auto channelCount = std::min(channels.size(), MAX_CHANNELS);
    if (!mSettings.mEnabled || channelCount == 0)
        return;
    for (std::size_t start = 0; start < sampleCount;) {
        const auto length =
            std::min(sampleCount - start, std::size_t{GAIN_UPDATE_SAMPLES} - mGainSampleCount);
        tRunBlock levels{};
        for (std::size_t first = 0; first < channelCount; first += MAX_LANES) {
            const auto lanes = std::min(channelCount - first, MAX_LANES);
            tInputs inputs{};
            for (std::size_t lane = 0; lane < lanes; ++lane)
                inputs[lane] = channels[first + lane] + start;
            tRunBlocks filtered{};
            if (lanes == MAX_LANES)
                filterRun<MAX_LANES>(first, inputs, length, filtered);
            else
                filterRun<1>(first, inputs, length, filtered);
            for (std::size_t sample = 0; sample < length; ++sample)
                levels[sample] = std::max(
                    {levels[sample], std::abs(filtered[0][sample]), std::abs(filtered[1][sample])});
            for (std::size_t lane = 0; !filteredChannels.empty() && lane < lanes; ++lane)
                std::copy_n(filtered[lane].begin(), length, filteredChannels[first + lane] + start);
        }
        followLevel(std::span{levels}.first(length));
        start += length;
    }
}

template <typename Scalar>
void CDynamicDetector<Scalar>::followLevel(std::span<const Scalar> levels) noexcept {
    auto peakLevel = mPeakLevel;
    for (const auto level : levels)
        peakLevel = std::max(level, peakLevel + mPeakReleaseCoefficient * (level - peakLevel));
    mPeakLevel = peakLevel;
    mGainSampleCount += static_cast<std::uint32_t>(levels.size());
    if (mGainSampleCount == GAIN_UPDATE_SAMPLES) {
        mGainSampleCount = 0;
        updateGain();
    }
}

template <typename Scalar> void CDynamicDetector<Scalar>::updateGain() noexcept {
    const auto levelDb = envelopeDb();
    auto thresholdDb = mThresholdDb;
    if (mSettings.mThresholdTracking) {
        mTrackedLevelDb =
            mSettings.mTracking.follow(mTrackedLevelDb, levelDb, mTrackingCoefficient);
        thresholdDb += mTrackedLevelDb;
    }
    const auto targetDb = calculateDynamicGainDb(levelDb, thresholdDb, mRangeDb, mKneeDb);
    const auto coefficient =
        std::abs(targetDb) > std::abs(mGainDb) ? mAttackCoefficient : mReleaseCoefficient;
    mGainDb += coefficient * (targetDb - mGainDb);
}

template <typename Scalar>
void CDynamicDetector<Scalar>::setTimes(Scalar attackMs, Scalar releaseMs) noexcept {
    const auto updateRateHz = mSampleRateHz / static_cast<Scalar>(GAIN_UPDATE_SAMPLES);
    mAttackCoefficient = smoothingCoefficient(attackMs, updateRateHz);
    mReleaseCoefficient = smoothingCoefficient(releaseMs, updateRateHz);
}

template <typename Scalar> Scalar CDynamicDetector<Scalar>::envelopeDb() const noexcept {
    return mPeakLevel > Scalar{0} ? std::max(Scalar{AMPLITUDE_DB_SCALE} * std::log10(mPeakLevel),
                                             MIN_DETECTOR_LEVEL_DB)
                                  : MIN_DETECTOR_LEVEL_DB;
}

template <typename Scalar> void CDynamicDetector<Scalar>::clear() noexcept {
    mPeakLevel = Scalar{0};
    mGainDb = Scalar{0};
    mGainSampleCount = 0;
    mTrackedLevelDb = MIN_DETECTOR_LEVEL_DB;
    mChannels = {};
}

template class CDynamicDetector<float>;
template class CDynamicDetector<double>;
template struct sLevelTracking<float>;
template struct sLevelTracking<double>;
template float calculateDynamicGainDb(float, float, float, float) noexcept;
template double calculateDynamicGainDb(double, double, double, double) noexcept;
} // namespace NDspAtoms
