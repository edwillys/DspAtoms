#pragma once

#include <cstdint>

namespace NDspAtoms {
inline constexpr float DEFAULT_FREQUENCY_HZ = 1000.0f;
inline constexpr float DEFAULT_Q = 1.0f;
inline constexpr float DEFAULT_MINIMUM_EQ_FREQUENCY_HZ = 10.0f;
inline constexpr float DEFAULT_MAXIMUM_EQ_FREQUENCY_HZ = 30000.0f;
inline constexpr float DEFAULT_MINIMUM_EQ_Q = 0.1f;
inline constexpr float DEFAULT_MAXIMUM_EQ_Q = 20.0f;
inline constexpr float DEFAULT_STEEP_BAND_PASS_ANCHOR_FRACTION = 0.75f;

// Bank of first-order shelves that share the gain of a flat tilt. The defaults cover the audible
// range with a gain change of 0.2 dB per octave for each dB of band gain.
inline constexpr std::uint32_t DEFAULT_TILT_SECTIONS = 3;
inline constexpr float DEFAULT_TILT_FIRST_SHELF_HZ = 8.0f;
inline constexpr float DEFAULT_TILT_SPACING_OCTAVES = 2.5f;
inline constexpr float DEFAULT_TILT_SLOPE_PER_GAIN_DB = 0.2f;

template <typename Scalar> struct sWideTiltDesign {
    std::uint32_t mSectionPairs{DEFAULT_TILT_SECTIONS}; // Each section holds two shelves.
    Scalar mFirstShelfHz{DEFAULT_TILT_FIRST_SHELF_HZ};
    Scalar mSpacingOctaves{DEFAULT_TILT_SPACING_OCTAVES};
    Scalar mSlopePerGainDb{DEFAULT_TILT_SLOPE_PER_GAIN_DB};
};

template <typename Scalar> struct sWideBandPassDesign {
    Scalar mAnchorFraction{}; // Between 0.5 and 1; zero disables the DC-preserving power fit.
    Scalar mNumeratorCurvature{};
    Scalar mNumeratorCurvatureRange{};
};

// The conditions a shelf fit tries first to follow its analog version.
enum class eShelfFit : std::uint8_t {
    TURNING_POINTS, // Overshoot first; best for a flat plateau on both sides.
    TRANSITION      // The gain through the transition; best when the pivot matters most.
};

// Limits and design parameters apply to filter design, not to stored band settings.
template <typename Scalar> struct sEqLimits {
    Scalar mMinimumFrequencyHz{DEFAULT_MINIMUM_EQ_FREQUENCY_HZ};
    Scalar mMaximumFrequencyHz{DEFAULT_MAXIMUM_EQ_FREQUENCY_HZ};
    Scalar mMinimumQ{DEFAULT_MINIMUM_EQ_Q};
    Scalar mMaximumQ{DEFAULT_MAXIMUM_EQ_Q};
    Scalar mShelfQExponent{1};
    eShelfFit mTiltShelfFit{eShelfFit::TURNING_POINTS};
    sWideTiltDesign<Scalar> mWideTilt{};
    Scalar mSteepBandPassAnchorFraction{DEFAULT_STEEP_BAND_PASS_ANCHOR_FRACTION};
    sWideBandPassDesign<Scalar> mWideBandPass{};
};
} // namespace NDspAtoms
