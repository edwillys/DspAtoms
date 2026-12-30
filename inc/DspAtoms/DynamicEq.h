#pragma once

#include <array>
#include <cstddef>
#include <cstdint>
#include <span>

namespace NDspAtoms {
/**
 * Detector filter: a band-pass at the centre, everything below or above the centre, or a free band
 * between two cutoffs.
 */
enum class eDetectorMode : std::uint8_t { BAND, FREE, BELOW, ABOVE };

inline constexpr float DEFAULT_DYNAMIC_THRESHOLD_DB = -24.0f;
inline constexpr float DEFAULT_DYNAMIC_ATTACK_MS = 10.0f;
inline constexpr float DEFAULT_DYNAMIC_RELEASE_MS = 100.0f;
inline constexpr float DEFAULT_DYNAMIC_KNEE_DB = 6.0f;
inline constexpr float DEFAULT_DETECTOR_HIGH_PASS_HZ = 20.0f;
inline constexpr float DEFAULT_DETECTOR_LOW_PASS_HZ = 20000.0f;
inline constexpr float DEFAULT_DETECTOR_EDGE_QUALITY = 0.7071f;
inline constexpr float DEFAULT_TRACKING_FLOOR_DB = -40.0f;
inline constexpr float MAX_DYNAMIC_RANGE_DB = 30.0f; // In either direction.
inline constexpr float MIN_DYNAMIC_THRESHOLD_DB = -96.0f;
// The peak that an automatic threshold follows fades by one to two decibels per second, faster
// after a larger level drop.
inline constexpr float DEFAULT_TRACKING_FADE_SECONDS = 23.0f;
inline constexpr float DEFAULT_TRACKING_FADE_DEPTH_DB = 25.0f;

/** How a relative threshold follows the loudest recent level. */
template <typename Scalar> struct sLevelTracking {
    Scalar mFloorDb = Scalar{DEFAULT_TRACKING_FLOOR_DB}; // Lowest level that is followed.
    Scalar mFadeSeconds = Scalar{DEFAULT_TRACKING_FADE_SECONDS};
    // The level fades towards this far below the input.
    Scalar mFadeDepthDb = Scalar{DEFAULT_TRACKING_FADE_DEPTH_DB};

    bool operator==(const sLevelTracking&) const noexcept = default;
    // Share of the way that the level fades in this time.
    Scalar fadeCoefficient(Scalar elapsedSeconds) const noexcept;
    // Rises at once, then fades slowly. The result never drops below the current level.
    Scalar follow(Scalar trackedDb, Scalar levelDb, Scalar fadeCoefficient) const noexcept;
};

/**
 * Gain above a threshold with a quadratic soft knee. The gain grows by 1 dB per dB until it reaches
 * the range; a negative range cuts and a positive range boosts.
 */
template <typename Scalar>
Scalar calculateDynamicGainDb(Scalar levelDb, Scalar thresholdDb, Scalar rangeDb,
                              Scalar kneeDb) noexcept;

template <typename Scalar> struct sDynamicEqSettings {
    bool mEnabled{};
    bool mThresholdTracking{}; // Make the threshold relative to the loudest recent level.
    eDetectorMode mDetectorMode = eDetectorMode::BAND;
    Scalar mRangeDb{};
    Scalar mThresholdDb = Scalar{DEFAULT_DYNAMIC_THRESHOLD_DB};
    Scalar mAttackMs = Scalar{DEFAULT_DYNAMIC_ATTACK_MS};
    Scalar mReleaseMs = Scalar{DEFAULT_DYNAMIC_RELEASE_MS};
    Scalar mKneeDb = Scalar{DEFAULT_DYNAMIC_KNEE_DB};
    Scalar mHighPassHz = Scalar{DEFAULT_DETECTOR_HIGH_PASS_HZ};
    Scalar mLowPassHz = Scalar{DEFAULT_DETECTOR_LOW_PASS_HZ};
    Scalar mEdgeQuality =
        Scalar{DEFAULT_DETECTOR_EDGE_QUALITY}; // Resonance of a free band's edges.
    sLevelTracking<Scalar> mTracking;
    // Same values, not nearly the same: any change has to reach the detector.
    bool operator==(const sDynamicEqSettings&) const noexcept = default;
};

extern template struct sLevelTracking<float>;
extern template struct sLevelTracking<double>;

/**
 * Level-dependent gain for one band: filter, peak level, gain curve, then attack and release on the
 * gain in dB. Smoothing after the curve keeps the release time independent of the input level.
 */
template <typename Scalar> class CDynamicDetector final {
  public:
    static constexpr std::size_t MAX_CHANNELS = 16;

    void prepare(Scalar sampleRateHz) noexcept;
    void setSettings(const sDynamicEqSettings<Scalar>& settings, Scalar centreHz,
                     Scalar quality) noexcept;
    // Follows one block of each channel. The detector's own sound goes to the filtered channels,
    // if there are any.
    // The loudest channel sets the level.
    void process(std::span<const Scalar* const> channels, std::size_t sampleCount,
                 std::span<Scalar* const> filteredChannels = {}) noexcept;
    Scalar gainDb() const noexcept;
    Scalar envelopeDb() const noexcept;
    void clear() noexcept;

  private:
    struct sSectionState {
        Scalar mIntegrator1{};
        Scalar mIntegrator2{};
    };
    struct sSectionOutput {
        Scalar mLow{};
        Scalar mBand{};
        Scalar mHigh{};
    };
    /** Second-order state-variable section. */
    struct sSection {
        void design(Scalar frequencyHz, Scalar quality, Scalar sampleRateHz) noexcept;
        sSectionOutput process(Scalar input, sSectionState& state) const noexcept;
        Scalar mA1{};
        Scalar mA2{};
        Scalar mA3{};
        Scalar mDamping{};
    };
    struct sChannelState {
        sSectionState mFirst;
        sSectionState mSecond;
    };
    using tSectionStateMember = sSectionState sChannelState::*;
    struct sSectionRun {
        const sSection* mSection;
        tSectionStateMember mState;
        std::size_t mFirstChannel;
        std::size_t mLength;
    };

    static constexpr std::size_t MAX_LANES = 2; // Channels that share one filter loop.
    // Level and gain conversions need a logarithm; run them well below the shortest attack.
    static constexpr std::uint32_t GAIN_UPDATE_SAMPLES = 8;
    using tRunBlock = std::array<Scalar, GAIN_UPDATE_SAMPLES>;
    using tInputs = std::array<const Scalar*, MAX_LANES>;
    using tRunBlocks = std::array<tRunBlock, MAX_LANES>;

    static Scalar smoothingCoefficient(Scalar timeMs, Scalar sampleRateHz) noexcept;
    template <std::size_t Lanes>
    void filterRun(std::size_t firstChannel, const tInputs& inputs, std::size_t length,
                   tRunBlocks& filtered) noexcept;
    template <std::size_t Lanes, typename Mix>
    void runSection(const sSectionRun& run, const tInputs& inputs, tRunBlocks& filtered,
                    const Mix& mix) noexcept;
    void followLevel(std::span<const Scalar> levels) noexcept;
    void designFilter() noexcept;
    void setTimes(Scalar attackMs, Scalar releaseMs) noexcept;
    void updateGain() noexcept;

    static constexpr Scalar MIN_DETECTOR_LEVEL_DB = Scalar{-120};
    static constexpr Scalar DEFAULT_SAMPLE_RATE_HZ = Scalar{48000};
    Scalar mSampleRateHz = DEFAULT_SAMPLE_RATE_HZ;
    sSection mFirstSection;
    sSection mSecondSection;
    Scalar mPeakReleaseCoefficient{};
    Scalar mAttackCoefficient{};
    Scalar mReleaseCoefficient{};
    Scalar mTrackingCoefficient{};
    Scalar mPeakLevel{};
    Scalar mGainDb{};
    Scalar mTrackedLevelDb = MIN_DETECTOR_LEVEL_DB;
    Scalar mRangeDb{};
    Scalar mThresholdDb = Scalar{DEFAULT_DYNAMIC_THRESHOLD_DB};
    Scalar mKneeDb = Scalar{DEFAULT_DYNAMIC_KNEE_DB};
    sDynamicEqSettings<Scalar> mSettings{};
    Scalar mCentreHz{};
    Scalar mQuality{};
    std::uint32_t mGainSampleCount{};
    bool mSettingsSet{};
    std::array<sChannelState, MAX_CHANNELS> mChannels{};
};

extern template float calculateDynamicGainDb(float, float, float, float) noexcept;
extern template double calculateDynamicGainDb(double, double, double, double) noexcept;
extern template class CDynamicDetector<float>;
extern template class CDynamicDetector<double>;
} // namespace NDspAtoms
