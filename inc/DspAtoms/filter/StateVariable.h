#pragma once

#include <array>
#include <complex>
#include <cstddef>
#include <cstdint>

namespace NDspAtoms {
/** A frequency at which filters report their response. */
template <typename Scalar> struct sResponsePoint {
    Scalar mWarpedFrequency; // tan(pi * frequency / rate), which has no value at Nyquist.
    bool mAtNyquist;
};

/**
 * Second-order section in trapezoidal state-variable form. It keeps its state while its settings
 * change and stays accurate at low frequencies.
 */
template <typename Scalar> struct sStateVariableSection {
    Scalar mFirst;
    Scalar mSecond;
    Scalar mThird;
    Scalar mDirectMix;
    Scalar mBandMix;
    Scalar mLowMix;
    Scalar mWarp;
    Scalar mDamping;

    void scaleOutput(Scalar gain) noexcept;
    std::complex<Scalar> response(sResponsePoint<Scalar> point) const noexcept;
    // Squared magnitude of the response, without the cost of complex numbers and a root.
    Scalar power(sResponsePoint<Scalar> point) const noexcept;
};

/** Shares of the input, the band-pass output, and the low-pass output in a section's sound. */
template <typename Scalar> struct sSectionMix {
    Scalar mDirect;
    Scalar mBand;
    Scalar mLow;
};

template <typename Scalar>
sStateVariableSection<Scalar> makeStateVariableSection(Scalar warp, Scalar damping,
                                                       sSectionMix<Scalar> mix) noexcept;

// The steepest slope needs one section for each pair of its 16 poles.
inline constexpr std::size_t MAX_BAND_SECTIONS = 8;

/** The sections of one band, in processing order. An empty cascade leaves the signal alone. */
template <typename Scalar> struct sBandCascade {
    std::array<sStateVariableSection<Scalar>, MAX_BAND_SECTIONS> mSections{};
    std::uint8_t mCount{};

    void append(const sStateVariableSection<Scalar>& section) noexcept {
        mSections[mCount++] = section;
    }
};

extern template struct sStateVariableSection<float>;
extern template struct sStateVariableSection<double>;
extern template sStateVariableSection<float> makeStateVariableSection(float, float,
                                                                      sSectionMix<float>) noexcept;
extern template sStateVariableSection<double>
makeStateVariableSection(double, double, sSectionMix<double>) noexcept;
} // namespace NDspAtoms
