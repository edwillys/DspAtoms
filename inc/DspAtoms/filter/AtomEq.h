#pragma once

#include "DspAtoms/DspAtom.h"
#include "DspAtoms/filter/EqLimits.h"
#include "DspAtoms/filter/StateVariable.h"

#include <array>
#include <complex>
#include <cstdint>
#include <span>
#include <vector>

namespace NDspAtoms {
inline constexpr std::uint32_t CHANNEL_COUNT = 2;
inline constexpr float MAX_SLOPE_DB = 96.0f;
// Cuts with this slope use an elliptic brickwall; other shapes use the steepest slope.
inline constexpr float BRICKWALL_SLOPE_DB = 97.0f;
inline constexpr float MINIMUM_CUT_SLOPE_DB = 0.0f;
inline constexpr float SLOPE_DB_PER_POLE = 6.0f;
inline constexpr float SLOPE_DB_PER_BIQUAD = 2 * SLOPE_DB_PER_POLE;
inline constexpr float MINIMUM_SHELF_SLOPE_DB = SLOPE_DB_PER_POLE;
inline constexpr float DEFAULT_SLOPE_DB = SLOPE_DB_PER_BIQUAD;

enum class eBandShape : std::uint8_t {
    BELL,
    LOW_SHELF,
    HIGH_SHELF,
    LOW_CUT,
    HIGH_CUT,
    NOTCH,
    BAND_PASS,
    TILT_SHELF,
    FLAT_TILT,
    ALL_PASS
};
enum class eBandPlacement : std::uint8_t { STEREO, LEFT, RIGHT, MID, SIDE };
inline constexpr std::size_t PLACEMENT_COUNT = 5;
std::uint8_t placementChannel(eBandPlacement placement) noexcept;
bool isCut(eBandShape shape) noexcept;
bool supportsGain(eBandShape shape) noexcept;
float minimumSlopeDb(eBandShape shape) noexcept;
bool isBrickwall(eBandShape shape, float slopeDb) noexcept;
bool supportsQuality(eBandShape shape, float slopeDb) noexcept;

template <typename Scalar> struct sBandSettings {
    Scalar mFrequencyHz = DEFAULT_FREQUENCY_HZ;
    Scalar mGainDb = 0;
    Scalar mQ = DEFAULT_Q;
    bool mUsed = false;
    bool mBypassed = false;
    eBandShape mShape = eBandShape::BELL;
    eBandPlacement mPlacement = eBandPlacement::STEREO;
    Scalar mSlopeDb = DEFAULT_SLOPE_DB;
    bool operator==(const sBandSettings& other) const noexcept;
};

extern template struct sBandSettings<float>;
extern template struct sBandSettings<double>;

template <typename Scalar> class CAtomEq : public NDspAtoms::CDspAtom<Scalar> {
  public:
    using typename NDspAtoms::CDspAtom<Scalar>::tChannels;

    // Capacity and design limits are fixed at construction. Slots must be below bandCount.
    explicit CAtomEq(std::uint32_t bandCount, sEqLimits<Scalar> limits = {});
    void prepare(Scalar sampleRateHz) noexcept override;
    void process(tChannels channels, std::uint32_t sampleCount) noexcept override;
    // Forgets the sound and finishes all fades, but keeps the filters.
    void reset() noexcept;
    // With fade enabled, a topology change fades through dry before switching filters.
    void setBand(std::uint32_t slot, const sBandSettings<Scalar>& settings,
                 bool fade = false) noexcept;
    // Sets the band as in an atom with the same rate and limits. Saves a new filter design.
    void takeBand(std::uint32_t slot, const CAtomEq& source, bool fade = false) noexcept;
    // Gain of all bands together, or of one band alone.
    Scalar getMagnitude(Scalar frequencyHz) const noexcept;
    Scalar getMagnitude(Scalar frequencyHz, std::uint32_t slot) const noexcept;
    // Gain of the part that a band takes away.
    Scalar getComplementMagnitude(Scalar frequencyHz, std::uint32_t slot) const noexcept;

    // Reuse one point for all responses at a frequency.
    sResponsePoint<Scalar> makeResponsePoint(Scalar frequencyHz) const noexcept;
    Scalar getMagnitude(sResponsePoint<Scalar> point, std::uint32_t slot) const noexcept;
    Scalar getMagnitude(sResponsePoint<Scalar> point,
                        std::span<const std::uint32_t> slots) const noexcept;
    std::complex<Scalar> getBandResponse(sResponsePoint<Scalar> point,
                                         std::uint32_t slot) const noexcept;
    const sBandSettings<Scalar>& getBandSettings(std::uint32_t slot) const noexcept;

  private:
    using tSection = sStateVariableSection<Scalar>;

    struct sBandFilter {
        sBandCascade<Scalar> mCascade;
        eBandShape mShape = eBandShape::BELL;
        eBandPlacement mPlacement = eBandPlacement::STEREO;
        bool mPlacementTransitionOut{};
        eBandPlacement mOldPlacement = eBandPlacement::STEREO;

        bool hasSameTopology(const sBandFilter& other) const noexcept;
    };

    struct sBand {
        sBandSettings<Scalar> mSettings{};
        sBandFilter mFilter;
        bool mTargetWet{};
    };

    struct sIntegrators {
        Scalar mFirst{};
        Scalar mSecond{};
    };

    struct sChannelBand {
        std::array<sIntegrators, MAX_BAND_SECTIONS> mSections{};
        sBandFilter mFilter;
        std::uint32_t mWetSamples{};
    };

    struct sChannel {
        std::vector<sChannelBand> mBands;
        std::vector<std::uint32_t> mActiveBands;
    };

    void updateChannelBand(sChannelBand& state, const sBand& band, bool fade,
                           bool targetWet) const noexcept;
    void updateBandChannels(std::uint32_t slot, bool fade) noexcept;
    void replaceBand(std::uint32_t slot, const sBand& next, bool fade) noexcept;
    void beginPlacementChange(std::uint32_t slot, eBandPlacement previous) noexcept;
    void processBandOnChannel(std::uint32_t slot, std::uint32_t channel, bool targetWet,
                              tChannels channels, std::uint32_t sampleCount) noexcept;
    void finishPlacementTransition(std::uint32_t slot) noexcept;
    static std::uint32_t channelsForPlacement(eBandPlacement placement) noexcept;
    void processGroup(std::span<const std::uint32_t> group, tChannels channels,
                      std::uint32_t sampleCount) noexcept;
    void processSlot(std::uint32_t slot, tChannels channels, std::uint32_t sampleCount) noexcept;
    // The placement that currently carries sound, which is the old one while it fades out.
    eBandPlacement activePlacement(std::uint32_t slot) const noexcept;
    // Splits the active bands into the two run groups and reports whether any is mid or side.
    bool collectRunBands() noexcept;
    void processPlacementSlot(std::uint32_t slot, eBandPlacement placement, bool targetWet,
                              tChannels channels, std::uint32_t sampleCount) noexcept;
    void processBand(std::span<Scalar> samples, const sBand& band, sChannelBand& state,
                     bool targetWet) const noexcept;
    std::uint32_t processBandRun(std::span<Scalar> samples, bool targetWet,
                                 sChannelBand& state) const noexcept;
    static void processSteady(std::span<Scalar> samples, sChannelBand& state) noexcept;
    // Queues a band whose two channels are fully faded in, and reports whether it could.
    template <typename Queue> bool queueSteadyStereo(std::uint32_t slot, Queue& queue) noexcept;
    template <std::size_t Lanes, typename Queue>
    static void queueSections(const std::array<sChannelBand*, Lanes>& states,
                              Queue& queue) noexcept;
    static void processFade(std::span<Scalar> samples, Scalar wet, Scalar wetStep,
                            sChannelBand& state) noexcept;
    // Empty for a band that is bypassed or has no effect.
    static std::span<const tSection> responseSections(const sBand& band) noexcept;
    static Scalar bandPower(const sBand& band, sResponsePoint<Scalar> point) noexcept;
    void updateBand(sBand& band, const sBandSettings<Scalar>& settings) const noexcept;

    static constexpr Scalar DEFAULT_SAMPLE_RATE_HZ = 48000;
    static constexpr Scalar BAND_FADE_SECONDS = static_cast<Scalar>(0.01);
    Scalar mSampleRateHz = DEFAULT_SAMPLE_RATE_HZ;
    std::uint32_t mBandFadeSamples =
        static_cast<std::uint32_t>(DEFAULT_SAMPLE_RATE_HZ * BAND_FADE_SECONDS);
    Scalar mWetStep = Scalar{1} / static_cast<Scalar>(mBandFadeSamples);
    sEqLimits<Scalar> mLimits;
    std::vector<sBand> mBands;
    std::array<sChannel, CHANNEL_COUNT> mChannels{};
    std::vector<std::uint32_t> mLeftRightRunBands;
    std::vector<std::uint32_t> mMidSideRunBands;
};

extern template class CAtomEq<float>;
extern template class CAtomEq<double>;
} // namespace NDspAtoms
