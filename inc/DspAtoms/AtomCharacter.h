#pragma once

#include "DspAtoms/DspAtom.h"
#include "DspAtoms/Oversampler.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <span>
#include <type_traits>

namespace NDspAtoms {
enum class eCharacterMode : std::uint8_t { CLEAN, SUBTLE, WARM };
enum class eCharacterOversampling : std::uint8_t { X1, X2, X4 };

/** Where one side of a curve starts to bend, and how far it can still rise from there. */
struct sCurveKnee {
    double mStart{};
    double mRange{};
    // A tanh bend starts gently; the exponential rest bends at once.
    double mTanhShare{};
};

/**
 * Static curve, split into a straight and a saturated part:
 *   s = u inside the knees, then s = knee + range * bend(x) with x = (|u| - knee) / range
 *   bend(x) = share * tanh(x) + (1 - share) * (1 - exp(-x))
 *   y = gain * (s + square * s^2)
 * Everything has a closed-form antiderivative, which the anti-aliasing needs. For the square term
 * that only holds without a tanh share.
 */
struct sCharacterCurve {
    sCurveKnee mPositive;
    sCurveKnee mNegative;
    double mSquare{};
    double mGain{};
    // The bass is boosted by this factor before the curve, so it saturates first.
    double mBassBoost{};
    double mBassCornerHz{};
    double mOffsetBlockerHz{};
    // Whether the offset blocker also filters the clean signal.
    bool mBlocksCleanSignal{};

    constexpr bool isValid() const noexcept {
        return mSquare == 0.0 || (mPositive.mTanhShare == 0.0 && mNegative.mTanhShare == 0.0);
    }
};

struct sCharacterCurves {
    sCharacterCurve mSubtle;
    sCharacterCurve mWarm;
};

template <typename Scalar> struct sCharacterSettings {
    eCharacterMode mMode = eCharacterMode::CLEAN;
    Scalar mDriveDb{};
    Scalar mMix = Scalar{1};
    eCharacterOversampling mOversampling = eCharacterOversampling::X1;
    bool mAdaaEnabled = true;
};

template <typename Scalar> class CAtomCharacter final : public CDspAtom<Scalar> {
  public:
    using typename CDspAtom<Scalar>::tChannels;

    explicit CAtomCharacter(const sCharacterCurves& curves) noexcept;
    void prepare(Scalar sampleRateHz) noexcept override;
    void process(tChannels channels, std::uint32_t sampleCount) noexcept override;
    void setSettings(const sCharacterSettings<Scalar>& settings) noexcept;
    void resetProcessingState() noexcept;
    std::uint32_t latencySamples() const noexcept;
    static std::uint32_t latencySamples(eCharacterOversampling oversampling) noexcept;

  private:
    // Subtle and Warm; Clean adds nothing and needs no voice.
    static constexpr std::size_t VOICE_COUNT = 2;

    /** First-order section in transposed direct form II. */
    struct sFirstOrder {
        Scalar mB0 = Scalar{1};
        Scalar mB1{};
        Scalar mA1{};
    };

    struct sShelf {
        Scalar mPoleHz{};
        Scalar mZeroHz{};
    };

    /** Bass emphasis before the curve, and its removal together with any offset after it. */
    struct sEmphasis {
        sFirstOrder mBoost;
        sFirstOrder mCut;
        sFirstOrder mOffsetBlocker;
    };

    static constexpr std::uint32_t CHUNK_SAMPLES = 32;
    using tChunk = std::array<Scalar, CHUNK_SAMPLES>;
    // The anti-aliasing quotient needs at least double precision.
    using tWide = std::conditional_t<std::is_same_v<Scalar, float>, double, Scalar>;

    struct sShaping {
        Scalar mDrive;
        Scalar mAdaaBlend;
    };

    /** A driven block and the clean signal, which arrives aligned with the shaped result. */
    struct sSignal {
        std::span<const Scalar> mInput;
        std::span<const Scalar> mDry;
    };

    /** Running state of one mode on one channel. */
    struct sVoice {
        Scalar mBoostState{};
        Scalar mCutState{};
        Scalar mBlockerState{};
        Scalar mPreviousInput{};
        Scalar mPreviousBend{};
        tWide mPreviousPrimitive{};
        CHalfBandOversampler<Scalar> mStage1;
        CHalfBandOversampler<Scalar> mStage2;
    };

    struct sChannelState {
        std::array<sVoice, VOICE_COUNT> mVoices{};
        std::array<Scalar, CHalfBandOversampler<Scalar>::LATENCY_4X_SAMPLES + CHUNK_SAMPLES>
            mDryDelay{};
        std::size_t mDryDelayWrite{};
    };

    void startModeFade() noexcept;
    void finishModeFade() noexcept;
    /** Returns how many samples to process before the mode can change. */
    std::uint32_t beginChunk(std::uint32_t sampleCount) noexcept;
    void advanceControls(std::uint32_t sampleCount) noexcept;
    void processClean(tChannels channels, std::uint32_t start, std::uint32_t sampleCount) noexcept;
    void processChunk(std::span<Scalar> samples, sChannelState& state) const noexcept;
    /** Writes what the mode adds to the clean signal. */
    void processVoice(const sSignal& signal, eCharacterMode mode, sChannelState& state,
                      std::span<Scalar> added) const noexcept;
    void shapeBlock(std::span<Scalar> samples, std::size_t voiceIndex,
                    sVoice& voice) const noexcept;
    // The rate is the number of samples for each entry of the control ramps.
    template <std::size_t Rate>
    void shapeSamples(std::span<Scalar> samples, std::size_t voiceIndex,
                      sVoice& voice) const noexcept;
    Scalar shapeSample(Scalar input, sShaping shaping, std::size_t voiceIndex,
                       sVoice& voice) const noexcept;
    static Scalar filter(Scalar input, const sFirstOrder& section, Scalar& state) noexcept;
    sFirstOrder designShelf(sShelf shelf) const noexcept;
    void delayDry(std::span<const Scalar> input, std::span<Scalar> dry,
                  sChannelState& state) const noexcept;

    static constexpr std::size_t MAX_CHANNELS = 2;
    static constexpr Scalar MODE_FADE_SECONDS = Scalar{0.01};
    static constexpr Scalar PARAMETER_SMOOTHING_SECONDS = Scalar{0.005};
    static constexpr Scalar DEFAULT_SAMPLE_RATE_HZ = Scalar{48000};
    std::array<sCharacterCurve, VOICE_COUNT> mCurves;
    Scalar mSampleRateHz = DEFAULT_SAMPLE_RATE_HZ;
    Scalar mParameterSmoothing{};
    Scalar mDrive = Scalar{1};
    Scalar mTargetDrive = Scalar{1};
    Scalar mMix = Scalar{1};
    Scalar mTargetMix = Scalar{1};
    Scalar mAdaaBlend = Scalar{1};
    Scalar mTargetAdaaBlend = Scalar{1};
    std::uint32_t mModeFadeRemaining{};
    std::uint32_t mModeFadeSamples{};
    eCharacterMode mMode = eCharacterMode::CLEAN;
    eCharacterMode mTargetMode = eCharacterMode::CLEAN;
    eCharacterMode mRequestedMode = eCharacterMode::CLEAN;
    eCharacterOversampling mOversampling = eCharacterOversampling::X1;
    tChunk mDriveRamp{}, mMixRamp{}, mAdaaRamp{};
    std::array<sEmphasis, VOICE_COUNT> mEmphasis{};
    std::array<sChannelState, MAX_CHANNELS> mChannels{};
};

extern template class CAtomCharacter<float>;
extern template class CAtomCharacter<double>;
} // namespace NDspAtoms
