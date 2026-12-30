#include "DspAtoms/SpectralDynamics.h"

#include <algorithm>
#include <cmath>
#include <numeric>
#include <tuple>

namespace NDspAtoms {
namespace {
constexpr double MIN_MASK_WEIGHT = 0.01;
constexpr double TILT_DB_PER_OCTAVE = 3.0;
constexpr double TILT_REFERENCE_HZ = 1000.0;
// Half width of the area that a single tone moves; the wide part disappears at full density.
constexpr double MIN_SPREAD_HZ = 48.0;
constexpr double WIDE_SPREAD_HZ = 25.0;
constexpr double WIDE_SPREAD_PER_HZ = 0.05;
// Two box averages round the edges of each area, which the finite filter length cannot follow.
constexpr std::size_t GAIN_SMOOTHING_BINS = 2;
constexpr std::size_t GAIN_SMOOTHING_PASSES = 2;
constexpr double POWER_DB_SCALE = 10.0;
constexpr double DB_LOG_BASE = 10.0;
constexpr double AMPLITUDE_DB_SCALE = 20.0;
constexpr double MILLISECONDS_PER_SECOND = 1000.0;
constexpr double MINIMUM_LEVEL_DB = -120.0;
constexpr double MIN_QUALITY = 0.1;
constexpr double MAX_QUALITY = 40.0;
constexpr double MIN_ATTACK_MS = 0.1;
constexpr double MAX_ATTACK_MS = 500.0;
constexpr double MIN_RELEASE_MS = 5.0;
constexpr double MAX_RELEASE_MS = 2000.0;

template <typename Scalar> Scalar powerToDb(Scalar power) noexcept {
    return power > Scalar{0}
               ? std::max(Scalar{POWER_DB_SCALE} * std::log10(power), Scalar{MINIMUM_LEVEL_DB})
               : Scalar{MINIMUM_LEVEL_DB};
}

/** Share of the range that a band applies at each frequency. */
template <typename Scalar> class CMaskShape final {
  public:
    explicit CMaskShape(const sSpectralEqSettings<Scalar>& settings) noexcept
        : mSettings(settings),
          mSquaredGain(
              std::pow(Scalar{DB_LOG_BASE}, settings.mRangeDb / Scalar{AMPLITUDE_DB_SCALE})) {}

    Scalar weight(Scalar frequencyHz) const noexcept {
        const auto isHeard =
            mSettings.mDetectorMode == eDetectorMode::BAND ||
            (frequencyHz >= mSettings.mHighPassHz && frequencyHz <= mSettings.mLowPassHz);
        if (!isHeard)
            return Scalar{0};
        const auto share = mSettings.mShape == eSpectralBandShape::BELL ? bellWeight(frequencyHz)
                                                                        : shelfWeight(frequencyHz);
        return share >= Scalar{MIN_MASK_WEIGHT} ? share : Scalar{0};
    }

  private:
    // Follows an analog bell with this gain and Q.
    Scalar bellWeight(Scalar frequencyHz) const noexcept {
        const auto ratio = frequencyHz / mSettings.mFrequencyHz;
        const auto squaredRatio = ratio * ratio;
        const auto reactance = (Scalar{1} - squaredRatio) * (Scalar{1} - squaredRatio);
        const auto resistance = squaredRatio / (mSettings.mQuality * mSettings.mQuality);
        const auto power =
            (reactance + resistance * mSquaredGain) / (reactance + resistance / mSquaredGain);
        return Scalar{POWER_DB_SCALE} * std::log10(power) / mSettings.mRangeDb;
    }

    // Keeps the transition mostly on the shelf's own side of its frequency.
    Scalar shelfWeight(Scalar frequencyHz) const noexcept {
        constexpr auto STEEPNESS_PER_OCTAVE = Scalar{2.6};
        constexpr auto OFFSET_OCTAVES = Scalar{0.25};
        const auto isLowShelf = mSettings.mShape == eSpectralBandShape::LOW_SHELF;
        if (frequencyHz <= Scalar{0})
            return isLowShelf ? Scalar{1} : Scalar{0};
        const auto octaves = std::log2(frequencyHz / mSettings.mFrequencyHz);
        const auto towardsShelf = isLowShelf ? -octaves : octaves;
        return Scalar{1} /
               (Scalar{1} + std::exp(-STEEPNESS_PER_OCTAVE * (towardsShelf - OFFSET_OCTAVES)));
    }

    const sSpectralEqSettings<Scalar>& mSettings;
    Scalar mSquaredGain;
};

template <typename Scalar>
Scalar smoothingCoefficient(Scalar elapsedSeconds, Scalar timeMs) noexcept {
    return Scalar{1} - std::exp(-elapsedSeconds * Scalar{MILLISECONDS_PER_SECOND} / timeMs);
}

template <typename Scalar> bool changesLevel(Scalar gainDb) noexcept {
    constexpr auto MIN_AUDIBLE_GAIN_DB = Scalar{1.0e-5};
    return std::abs(gainDb) > MIN_AUDIBLE_GAIN_DB;
}

/** Whether both settings lead to the same mask weights. */
template <typename Scalar>
bool hasSameMask(const sSpectralEqSettings<Scalar>& first,
                 const sSpectralEqSettings<Scalar>& second) noexcept {
    const auto maskValues = [](const auto& settings) {
        return std::tie(settings.mShape, settings.mDetectorMode, settings.mFrequencyHz,
                        settings.mQuality, settings.mRangeDb, settings.mHighPassHz,
                        settings.mLowPassHz);
    };
    return maskValues(first) == maskValues(second);
}

template <typename Scalar>
bool isSameInput(std::span<const sDetectorSpectrum<Scalar>> first,
                 std::span<const sDetectorSpectrum<Scalar>> second) noexcept {
    return std::ranges::equal(first, second, [](const auto& one, const auto& other) {
        return one.mFirst.data() == other.mFirst.data() &&
               one.mSecond.data() == other.mSecond.data() && one.mSecondSign == other.mSecondSign;
    });
}

/** Raises each power to the one of this spectrum. */
template <typename Scalar>
void addPowers(const sDetectorSpectrum<Scalar>& spectrum, std::span<Scalar> powers) noexcept {
    constexpr auto PAIR_SCALE = Scalar{0.25}; // Half the level of the sum.
    if (spectrum.mSecond.empty())
        for (std::size_t bin = 0; bin < powers.size(); ++bin)
            powers[bin] = std::max(powers[bin], std::norm(spectrum.mFirst[bin]));
    else
        for (std::size_t bin = 0; bin < powers.size(); ++bin)
            powers[bin] = std::max(
                powers[bin], PAIR_SCALE * std::norm(spectrum.mFirst[bin] +
                                                    spectrum.mSecondSign * spectrum.mSecond[bin]));
}
} // namespace

template <typename Scalar>
CSpectralDynamics<Scalar>::CSpectralDynamics(std::uint32_t bandCount) : mBands(bandCount) {
    for (auto& band : mBands)
        clear(band);
}

template <typename Scalar>
void CSpectralDynamics<Scalar>::prepare(Scalar sampleRateHz, std::uint32_t fftSize,
                                        std::uint32_t hopSize, std::uint32_t windowSamples) {
    mSampleRateHz = std::max(sampleRateHz, Scalar{2});
    mFftSize = fftSize;
    mHopSeconds = static_cast<Scalar>(hopSize) / mSampleRateHz;
    mSpectrumScale = Scalar{2} / static_cast<Scalar>(windowSamples);
    const auto bins = std::size_t{fftSize / 2 + 1};
    for (auto* values :
         {&mFrequencyHz, &mTiltDb, &mLevelDb, &mTiltedLevelDb, &mSpreadLevelDb, &mTotalGainDb})
        values->assign(bins, Scalar{0});
    mSpreadQueue.assign(bins, 0);
    for (std::size_t bin = 1; bin < bins; ++bin) {
        mFrequencyHz[bin] = static_cast<Scalar>(bin) * mSampleRateHz / static_cast<Scalar>(fftSize);
        mTiltDb[bin] =
            Scalar{TILT_DB_PER_OCTAVE} * std::log2(mFrequencyHz[bin] / Scalar{TILT_REFERENCE_HZ});
    }
    for (auto& band : mBands) {
        for (auto* values : {&band.mBinGainDb, &band.mMask, &band.mWeightDb})
            values->assign(bins, Scalar{0});
        band.mMaskChanged = true;
        updateCoefficients(band);
    }
    clear();
}

template <typename Scalar>
void CSpectralDynamics<Scalar>::updateCoefficients(sBandState& band) noexcept {
    const auto& settings = band.mSettings;
    band.mAttack = smoothingCoefficient(mHopSeconds, settings.mAttackMs);
    band.mRelease = smoothingCoefficient(mHopSeconds, settings.mReleaseMs);
    band.mTrackingCoefficient = settings.mTracking.fadeCoefficient(mHopSeconds);
}

template <typename Scalar>
void CSpectralDynamics<Scalar>::setBand(std::uint32_t slot,
                                        const sSpectralEqSettings<Scalar>& settings) noexcept {
    const auto nyquistHz = mSampleRateHz / Scalar{2};
    auto bounded = settings;
    bounded.mFrequencyHz = std::clamp(settings.mFrequencyHz, Scalar{1}, nyquistHz);
    bounded.mQuality = std::clamp(settings.mQuality, Scalar{MIN_QUALITY}, Scalar{MAX_QUALITY});
    bounded.mRangeDb =
        std::clamp(settings.mRangeDb, Scalar{-MAX_DYNAMIC_RANGE_DB}, Scalar{MAX_DYNAMIC_RANGE_DB});
    bounded.mThresholdDb =
        std::clamp(settings.mThresholdDb, Scalar{MIN_DYNAMIC_THRESHOLD_DB}, Scalar{0});
    bounded.mAttackMs =
        std::clamp(settings.mAttackMs, Scalar{MIN_ATTACK_MS}, Scalar{MAX_ATTACK_MS});
    bounded.mReleaseMs =
        std::clamp(settings.mReleaseMs, Scalar{MIN_RELEASE_MS}, Scalar{MAX_RELEASE_MS});
    bounded.mKneeDb = std::max(settings.mKneeDb, Scalar{0});
    bounded.mDensity = std::clamp(settings.mDensity, Scalar{0}, Scalar{1});
    bounded.mHighPassHz = std::clamp(settings.mHighPassHz, Scalar{1}, nyquistHz);
    bounded.mLowPassHz = std::clamp(settings.mLowPassHz, Scalar{1}, nyquistHz);
    auto& band = mBands[slot];
    if (band.mSettings == bounded)
        return;
    if (band.mSettings.changesSound() != bounded.changesSound())
        clear(band);
    band.mMaskChanged = band.mMaskChanged || !hasSameMask(band.mSettings, bounded);
    band.mSettings = bounded;
    updateCoefficients(band);
    updateActivity();
}

template <typename Scalar>
const sSpectralEqSettings<Scalar>&
CSpectralDynamics<Scalar>::settings(std::uint32_t slot) const noexcept {
    return mBands[slot].mSettings;
}

template <typename Scalar>
void CSpectralDynamics<Scalar>::process(std::span<const tInput> bandInputs) noexcept {
    tInput measured;
    for (std::size_t slot = 0; slot < mBands.size(); ++slot) {
        auto& band = mBands[slot];
        if (!band.mSettings.changesSound())
            continue;
        const auto input = bandInputs[slot];
        if (input.empty()) {
            band.mLevelDb = Scalar{MINIMUM_LEVEL_DB};
            band.mGainDb = Scalar{0};
            continue;
        }
        // Most bands hear the same.
        if (!isSameInput(input, measured))
            measureLevels(input);
        measured = input;
        processBand(band);
    }
}

template <typename Scalar> void CSpectralDynamics<Scalar>::measureLevels(tInput input) noexcept {
    std::ranges::fill(mLevelDb, Scalar{0});
    for (const auto& spectrum : input)
        addPowers<Scalar>(spectrum, mLevelDb);
    const auto scale = mSpectrumScale * mSpectrumScale;
    // The scale doubles the amplitude for the mirrored half, which DC and Nyquist do not have.
    constexpr auto MIRRORED_HALF_POWER = Scalar{4};
    mLevelDb.front() /= MIRRORED_HALF_POWER;
    mLevelDb.back() /= MIRRORED_HALF_POWER;
    for (auto& level : mLevelDb)
        level = powerToDb(level * scale);
}

template <typename Scalar>
bool CSpectralDynamics<Scalar>::writeGains(std::span<const std::uint32_t> slots,
                                           std::span<Scalar> binGains) noexcept {
    constexpr auto MIN_TOTAL_GAIN_DB = Scalar{-60};
    constexpr auto MAX_TOTAL_GAIN_DB = Scalar{30};
    std::ranges::fill(binGains, Scalar{1});
    std::ranges::fill(mTotalGainDb, Scalar{0});
    for (const auto slot : slots) {
        const auto& band = mBands[slot];
        // A band that hears nothing holds its gains, but does not apply them.
        if (!band.mSettings.changesSound() || !changesLevel(band.mGainDb))
            continue;
        for (auto bin = band.mMaskRange.mBegin; bin < band.mMaskRange.mEnd; ++bin)
            mTotalGainDb[bin] += band.mBinGainDb[bin] * band.mMask[bin];
    }
    if (std::ranges::none_of(mTotalGainDb, changesLevel<Scalar>))
        return false;
    for (std::size_t pass = 0; pass < GAIN_SMOOTHING_PASSES; ++pass)
        smoothGains();
    for (std::size_t bin = 0; bin < binGains.size(); ++bin) {
        const auto gain = mTotalGainDb[bin];
        if (gain != Scalar{0})
            binGains[bin] = std::pow(Scalar{DB_LOG_BASE},
                                     std::clamp(gain, MIN_TOTAL_GAIN_DB, MAX_TOTAL_GAIN_DB) /
                                         Scalar{AMPLITUDE_DB_SCALE});
    }
    return true;
}

template <typename Scalar> void CSpectralDynamics<Scalar>::smoothGains() noexcept {
    constexpr auto WIDTH = 2 * GAIN_SMOOTHING_BINS + 1;
    auto& smoothed = mSpreadLevelDb;
    std::ranges::copy(mTotalGainDb, smoothed.begin());
    for (std::size_t first = 0; first + WIDTH <= mTotalGainDb.size(); ++first) {
        const auto window = std::span{smoothed}.subspan(first, WIDTH);
        mTotalGainDb[first + GAIN_SMOOTHING_BINS] =
            std::accumulate(window.begin(), window.end(), Scalar{0}) / static_cast<Scalar>(WIDTH);
    }
}

template <typename Scalar> void CSpectralDynamics<Scalar>::processBand(sBandState& band) noexcept {
    const auto& settings = band.mSettings;
    // Several settings often change together, so the weights wait until they are needed.
    if (band.mMaskChanged)
        updateMask(band);
    tiltLevels(settings);
    spreadLevels(band);
    auto thresholdDb = settings.mThresholdDb;
    if (settings.mThresholdTracking) {
        band.mTrackedLevelDb = settings.mTracking.follow(band.mTrackedLevelDb, band.mLevelDb,
                                                         band.mTrackingCoefficient);
        thresholdDb += band.mTrackedLevelDb;
    }
    smoothBandGains(band, thresholdDb);
}

template <typename Scalar>
void CSpectralDynamics<Scalar>::tiltLevels(const sSpectralEqSettings<Scalar>& settings) noexcept {
    const auto tiltScale = settings.mTiltEnabled ? Scalar{1} : Scalar{0};
    const auto tiltOffset =
        Scalar{TILT_DB_PER_OCTAVE} * std::log2(settings.mFrequencyHz / Scalar{TILT_REFERENCE_HZ});
    for (std::size_t bin = 0; bin < mLevelDb.size(); ++bin)
        mTiltedLevelDb[bin] = mLevelDb[bin] + tiltScale * (mTiltDb[bin] - tiltOffset);
}

template <typename Scalar> void CSpectralDynamics<Scalar>::spreadLevels(sBandState& band) noexcept {
    // Running maximum over a width that grows with frequency. The queue holds falling levels.
    const auto range = band.mMaskRange;
    const auto wide = Scalar{1} - band.mSettings.mDensity;
    const auto binHz = mSampleRateHz / static_cast<Scalar>(mFftSize);
    // Keep the triggering tone inside the flat part of its smoothed area.
    constexpr auto MIN_SPREAD_BINS =
        static_cast<Scalar>(GAIN_SMOOTHING_BINS * GAIN_SMOOTHING_PASSES);
    const auto baseBins =
        std::max(MIN_SPREAD_BINS, (Scalar{MIN_SPREAD_HZ} + wide * Scalar{WIDE_SPREAD_HZ}) / binHz);
    const auto slope = wide * Scalar{WIDE_SPREAD_PER_HZ};
    const auto& tilted = mTiltedLevelDb;
    auto& queue = mSpreadQueue;
    std::size_t head = 0;
    std::size_t tail = 0;
    std::size_t next = 0;
    band.mLevelDb = Scalar{MINIMUM_LEVEL_DB};
    for (auto bin = range.mBegin; bin < range.mEnd; ++bin) {
        const auto halfWidth =
            static_cast<std::size_t>(baseBins + slope * static_cast<Scalar>(bin));
        const auto last = std::min(tilted.size(), bin + halfWidth + 1);
        const auto first = bin - std::min(bin, halfWidth);
        next = std::max(next, first);
        for (; next < last; ++next) {
            while (tail > head && tilted[queue[tail - 1]] <= tilted[next])
                --tail;
            queue[tail++] = static_cast<std::uint32_t>(next);
        }
        while (queue[head] < first)
            ++head;
        mSpreadLevelDb[bin] = tilted[queue[head]] + band.mWeightDb[bin];
        band.mLevelDb = std::max(band.mLevelDb, mSpreadLevelDb[bin]);
    }
}

template <typename Scalar>
void CSpectralDynamics<Scalar>::smoothBandGains(sBandState& band, Scalar thresholdDb) noexcept {
    auto gainSum = Scalar{0};
    auto maskSum = Scalar{0};
    // updateMask bounds this range to the bins that the band can change.
    for (auto bin = band.mMaskRange.mBegin; bin < band.mMaskRange.mEnd; ++bin) {
        const auto mask = band.mMask[bin];
        const auto target = calculateDynamicGainDb(mSpreadLevelDb[bin], thresholdDb,
                                                   band.mSettings.mRangeDb, band.mSettings.mKneeDb);
        auto& gain = band.mBinGainDb[bin];
        const auto coefficient = std::abs(target) > std::abs(gain) ? band.mAttack : band.mRelease;
        gain += coefficient * (target - gain);
        const auto weightedGain = gain * mask;
        gainSum += weightedGain;
        maskSum += mask;
    }
    band.mGainsCleared = false;
    band.mGainDb = maskSum > Scalar{0} ? gainSum / maskSum : Scalar{0};
}

template <typename Scalar> void CSpectralDynamics<Scalar>::updateMask(sBandState& band) noexcept {
    const auto shape = CMaskShape<Scalar>{band.mSettings};
    for (std::size_t bin = 0; bin < band.mMask.size(); ++bin) {
        const auto weight = shape.weight(mFrequencyHz[bin]);
        band.mMask[bin] = weight;
        // Away from the centre the band also hears less, by half of its gain loss in decibels.
        band.mWeightDb[bin] =
            Scalar{POWER_DB_SCALE} * std::log10(std::max(weight, Scalar{MIN_MASK_WEIGHT}));
    }
    const auto isUsed = [](Scalar weight) { return weight != Scalar{0}; };
    const auto first = std::ranges::find_if(band.mMask, isUsed);
    const auto last = std::find_if(band.mMask.rbegin(), band.mMask.rend(), isUsed).base();
    band.mMaskRange = {static_cast<std::size_t>(first - band.mMask.begin()),
                       static_cast<std::size_t>(last - band.mMask.begin())};
    band.mMaskChanged = false;
}

template <typename Scalar> void CSpectralDynamics<Scalar>::updateActivity() noexcept {
    mAnyEnabled =
        std::ranges::any_of(mBands, [](const auto& band) { return band.mSettings.changesSound(); });
    mAnyExternalSidechain = std::ranges::any_of(mBands, [](const auto& band) {
        return band.mSettings.changesSound() && band.mSettings.mExternalSidechain;
    });
}

template <typename Scalar>
Scalar CSpectralDynamics<Scalar>::levelDb(std::uint32_t slot) const noexcept {
    return mBands[slot].mLevelDb;
}

template <typename Scalar>
Scalar CSpectralDynamics<Scalar>::gainDb(std::uint32_t slot) const noexcept {
    return mBands[slot].mGainDb;
}

template <typename Scalar> bool CSpectralDynamics<Scalar>::isActive() const noexcept {
    return mAnyEnabled;
}

template <typename Scalar>
bool CSpectralDynamics<Scalar>::requiresExternalSidechain() const noexcept {
    return mAnyExternalSidechain;
}

template <typename Scalar> void CSpectralDynamics<Scalar>::clear() noexcept {
    for (auto& band : mBands)
        clear(band);
}

template <typename Scalar> void CSpectralDynamics<Scalar>::clear(sBandState& band) noexcept {
    if (!band.mGainsCleared)
        std::ranges::fill(band.mBinGainDb, Scalar{0});
    band.mGainsCleared = true;
    band.mTrackedLevelDb = Scalar{MINIMUM_LEVEL_DB};
    band.mLevelDb = Scalar{MINIMUM_LEVEL_DB};
    band.mGainDb = Scalar{0};
}

template class CSpectralDynamics<float>;
template class CSpectralDynamics<double>;
} // namespace NDspAtoms
