#pragma once

#include "DspAtoms/DynamicEq.h"

#include <complex>
#include <cstdint>
#include <span>
#include <vector>

namespace NDspAtoms {
inline constexpr float DEFAULT_SPECTRAL_FREQUENCY_HZ = 1000.0f;
inline constexpr float DEFAULT_SPECTRAL_DENSITY = 0.5f;
inline constexpr float DEFAULT_SPECTRAL_TRACKING_FLOOR_DB = -60.0f;

enum class eSpectralBandShape : std::uint8_t { BELL, LOW_SHELF, HIGH_SHELF };

/**
 * Density sets how selective the band is: a triggering tone also moves its neighbours within a
 * width that shrinks as density rises. Tilt raises the detected level by 3 dB per octave around the
 * band's frequency.
 */
template <typename Scalar> struct sSpectralEqSettings {
    bool mEnabled{};
    bool mExternalSidechain{};
    bool mThresholdTracking{};
    bool mTiltEnabled = true;
    eDetectorMode mDetectorMode = eDetectorMode::BAND;
    eSpectralBandShape mShape = eSpectralBandShape::BELL;
    Scalar mFrequencyHz = Scalar{DEFAULT_SPECTRAL_FREQUENCY_HZ};
    Scalar mQuality = Scalar{1};
    Scalar mRangeDb{};
    Scalar mThresholdDb = Scalar{DEFAULT_DYNAMIC_THRESHOLD_DB};
    Scalar mAttackMs = Scalar{DEFAULT_DYNAMIC_ATTACK_MS};
    Scalar mReleaseMs = Scalar{DEFAULT_DYNAMIC_RELEASE_MS};
    Scalar mKneeDb = Scalar{DEFAULT_DYNAMIC_KNEE_DB};
    Scalar mDensity = Scalar{DEFAULT_SPECTRAL_DENSITY};
    Scalar mHighPassHz = Scalar{DEFAULT_DETECTOR_HIGH_PASS_HZ};
    Scalar mLowPassHz = Scalar{DEFAULT_DETECTOR_LOW_PASS_HZ};
    sLevelTracking<Scalar> mTracking{.mFloorDb = Scalar{DEFAULT_SPECTRAL_TRACKING_FLOOR_DB}};
    bool operator==(const sSpectralEqSettings&) const noexcept = default;

    bool changesSound() const noexcept {
        return mEnabled && mRangeDb != Scalar{0};
    }
};

/** The spectrum of one channel, or of the middle or the side of two channels. */
template <typename Scalar> struct sDetectorSpectrum {
    std::span<const std::complex<Scalar>> mFirst;
    std::span<const std::complex<Scalar>> mSecond; // Empty for one channel.
    Scalar mSecondSign{};                          // 1 for the middle, -1 for the side.
};

/**
 * Per-bin dynamics on short spectra. The input spectra need a tapered window, so that a loud tone
 * does not trigger bins far away from it.
 */
template <typename Scalar> class CSpectralDynamics final {
  public:
    using tInput = std::span<const sDetectorSpectrum<Scalar>>;

    explicit CSpectralDynamics(std::uint32_t bandCount);
    // Allocates the state of every band for this resolution. Processing never allocates.
    void prepare(Scalar sampleRateHz, std::uint32_t fftSize, std::uint32_t hopSize,
                 std::uint32_t windowSamples);
    void setBand(std::uint32_t slot, const sSpectralEqSettings<Scalar>& settings) noexcept;
    const sSpectralEqSettings<Scalar>& settings(std::uint32_t slot) const noexcept;
    // Follows what each band hears. Each bin counts with the loudest spectrum. A band that hears
    // nothing changes nothing.
    void process(std::span<const tInput> bandInputs) noexcept;
    // The gain of these bands together. Returns whether it changes any bin.
    bool writeGains(std::span<const std::uint32_t> slots, std::span<Scalar> binGains) noexcept;
    Scalar levelDb(std::uint32_t slot) const noexcept;
    Scalar gainDb(std::uint32_t slot) const noexcept;
    bool isActive() const noexcept;
    bool requiresExternalSidechain() const noexcept;
    void clear() noexcept;

  private:
    using tBins = std::vector<Scalar>;
    struct sBinRange {
        std::size_t mBegin{};
        std::size_t mEnd{};
    };

    struct sBandState {
        sSpectralEqSettings<Scalar> mSettings;
        tBins mBinGainDb;
        tBins mMask;
        tBins mWeightDb;
        sBinRange mMaskRange;
        bool mMaskChanged = true;
        bool mGainsCleared = true;
        Scalar mTrackedLevelDb{};
        Scalar mLevelDb{};
        Scalar mGainDb{};
        Scalar mTrackingCoefficient{};
        Scalar mAttack{};
        Scalar mRelease{};
    };

    void clear(sBandState& band) noexcept;
    void updateCoefficients(sBandState& band) noexcept;
    void updateMask(sBandState& band) noexcept;
    void tiltLevels(const sSpectralEqSettings<Scalar>& settings) noexcept;
    void spreadLevels(sBandState& band) noexcept;
    void smoothGains() noexcept;
    void measureLevels(tInput input) noexcept;
    void processBand(sBandState& band) noexcept;
    void smoothBandGains(sBandState& band, Scalar thresholdDb) noexcept;
    void updateActivity() noexcept;

    static constexpr Scalar DEFAULT_SAMPLE_RATE_HZ = Scalar{48000};
    std::vector<sBandState> mBands;
    tBins mFrequencyHz;
    tBins mTiltDb;
    tBins mLevelDb;
    tBins mTiltedLevelDb;
    tBins mSpreadLevelDb;
    tBins mTotalGainDb;
    std::vector<std::uint32_t> mSpreadQueue;
    Scalar mSampleRateHz = DEFAULT_SAMPLE_RATE_HZ;
    Scalar mSpectrumScale{};
    Scalar mHopSeconds{};
    std::uint32_t mFftSize{};
    bool mAnyEnabled{};
    bool mAnyExternalSidechain{};
};

extern template class CSpectralDynamics<float>;
extern template class CSpectralDynamics<double>;
} // namespace NDspAtoms
