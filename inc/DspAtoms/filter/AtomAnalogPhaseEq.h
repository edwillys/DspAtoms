#pragma once

#include "DspAtoms/FractionalDelay.h"
#include "DspAtoms/Oversampler.h"
#include "DspAtoms/filter/AtomEq.h"

#include <array>
#include <cstddef>
#include <cstdint>
#include <span>
#include <vector>

namespace NDspAtoms {
// Runs the EQ filters at four times the host rate between linear-phase half-band
// stages. Far below the raised Nyquist limit, the filters follow the analog phase, except
// that some, mostly high cuts, respond a fraction of a sample early. Two delays, one for left and
// right and one for mid and side, add the missing time. Each has a base delay of one host sample.
inline constexpr std::uint32_t ANALOG_PHASE_OVERSAMPLING = 4;
inline constexpr std::uint32_t ANALOG_PHASE_LATENCY_SAMPLES =
    STEEP_HALF_BAND_LENGTH + SHORT_HALF_BAND_LENGTH / 2 + 2;

template <typename Scalar> class CAtomAnalogPhaseEq : public CDspAtom<Scalar> {
  public:
    using typename CDspAtom<Scalar>::tChannels;

    explicit CAtomAnalogPhaseEq(std::uint32_t bandCount, const sEqLimits<Scalar>& limits = {});
    void prepare(Scalar sampleRateHz) noexcept override;
    void process(tChannels channels, std::uint32_t sampleCount) noexcept override;
    void setBand(std::uint32_t slot, const sBandSettings<Scalar>& settings) noexcept;
    // Sets the band as in an atom with the same rate and limits. Saves a new filter design.
    void takeBand(std::uint32_t slot, const CAtomAnalogPhaseEq& source) noexcept;
    // Forgets the sound, but keeps the filters.
    void reset() noexcept;
    Scalar getMagnitude(Scalar frequencyHz) const noexcept;
    std::uint32_t latencySamples() const noexcept;

  private:
    static constexpr std::uint32_t CHUNK_SAMPLES = 32;
    using tDelays = std::array<Scalar, CHANNEL_COUNT>;
    using tDelayLines = std::array<CFractionalDelay<Scalar>, CHANNEL_COUNT>;

    struct sBandState {
        sBandSettings<Scalar> mSettings{};
        Scalar mLeadSamples{};
        bool mLeadChanged{};
    };

    struct sResampler {
        CHalfBandOversampler<Scalar, STEEP_HALF_BAND_LENGTH> mFirst;
        CHalfBandOversampler<Scalar, SHORT_HALF_BAND_LENGTH> mSecond;
    };

    static void upsample(sResampler& resampler, std::span<const Scalar> input,
                         std::span<Scalar> output) noexcept;
    static void downsample(sResampler& resampler, std::span<const Scalar> input,
                           std::span<Scalar> output) noexcept;

    void markChanged(std::uint32_t slot, const sBandSettings<Scalar>& settings) noexcept;
    // Oversampled samples by which a band responds earlier than its analog version.
    Scalar leadSamples(std::uint32_t slot, const sBandSettings<Scalar>& settings) noexcept;
    // Finds the lead of up to this many changed bands. Each one costs two filter designs, so a
    // running atom spreads them over its chunks while the delays glide.
    void updateLeads(std::size_t limit) noexcept;
    void updateDelays() noexcept;
    void compensateLead(std::span<Scalar* const> channels, std::uint32_t sampleCount) noexcept;

    CAtomEq<Scalar> mEq;
    CAtomEq<Scalar> mAnalogEq; // Designed at a rate where the response is analog. Never runs.
    std::vector<sBandState> mBands;
    std::size_t mChangedLeads{};
    bool mRunning{}; // Whether there was any sound since the last reset.
    tDelays mLeftRightDelays{};
    tDelays mMidSideDelays{};
    tDelayLines mLeftRightLines{};
    tDelayLines mMidSideLines{};
    std::array<sResampler, CHANNEL_COUNT> mResamplers{};
    std::array<std::array<Scalar, std::size_t{CHUNK_SAMPLES} * ANALOG_PHASE_OVERSAMPLING>,
               CHANNEL_COUNT>
        mOversampled{};
    Scalar mMinimumFrequencyHz;
    static constexpr auto DEFAULT_SAMPLE_RATE_HZ = Scalar{48000};
    Scalar mSampleRateHz = DEFAULT_SAMPLE_RATE_HZ;
};

extern template class CAtomAnalogPhaseEq<float>;
extern template class CAtomAnalogPhaseEq<double>;
} // namespace NDspAtoms
