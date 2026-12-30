#pragma once

#include "DspAtoms/filter/EqLimits.h"
#include "DspAtoms/filter/StateVariable.h"
#include "PowerFit.h"

#include <array>
#include <cstdint>

namespace NDspAtoms {
template <typename Scalar> struct sSlopeCascade {
    std::array<sFittedSection<Scalar>, MAX_BAND_SECTIONS> mSections{};
    std::uint32_t mCount{};

    void append(const sFittedSection<Scalar>& section) noexcept {
        mSections[mCount++] = section;
    }
};

// The order counts the poles on each side of the transition and can be fractional.
template <typename Scalar> struct sSlopeDesign {
    Scalar mCentre; // Half the cutoff angle.
    Scalar mOrder;
    Scalar mQuality;
};

// Cuts use slopes from 0 to 16 poles.
template <typename Scalar>
sSlopeCascade<Scalar> designCut(const sSlopeDesign<Scalar>& design, bool highPass) noexcept;

// A 12-pole elliptic cut with a 0.025 dB passband ripple and a 90 dB stopband.
template <typename Scalar>
sSlopeCascade<Scalar> designBrickwall(Scalar centre, bool highPass) noexcept;

// High shelf with the pivot at half gain. Orders run from 1 to 16.
template <typename Scalar>
sSlopeCascade<Scalar> designHighShelf(const sSlopeDesign<Scalar>& design, Scalar gainDb,
                                      eShelfFit shelfFit) noexcept;

// Orders run from 1 to 8. A cut is the exact inverse of the same boost.
template <typename Scalar>
sSlopeCascade<Scalar> designBell(const sSlopeDesign<Scalar>& design, Scalar gainDb) noexcept;

// Orders run from 0 to 1. Whole orders are designed separately.
template <typename Scalar>
sSlopeCascade<Scalar> designGentleBandPass(const sSlopeDesign<Scalar>& design) noexcept;

// Orders run from 1 to 16. An odd pole count inverts the polarity at DC.
template <typename Scalar>
sSlopeCascade<Scalar> designAllPass(const sSlopeDesign<Scalar>& design) noexcept;

extern template sSlopeCascade<float> designCut(const sSlopeDesign<float>&, bool) noexcept;
extern template sSlopeCascade<double> designCut(const sSlopeDesign<double>&, bool) noexcept;
extern template sSlopeCascade<float> designBrickwall(float, bool) noexcept;
extern template sSlopeCascade<double> designBrickwall(double, bool) noexcept;
extern template sSlopeCascade<float> designHighShelf(const sSlopeDesign<float>&, float,
                                                     eShelfFit) noexcept;
extern template sSlopeCascade<double> designHighShelf(const sSlopeDesign<double>&, double,
                                                      eShelfFit) noexcept;
extern template sSlopeCascade<float> designBell(const sSlopeDesign<float>&, float) noexcept;
extern template sSlopeCascade<double> designBell(const sSlopeDesign<double>&, double) noexcept;
extern template sSlopeCascade<float> designGentleBandPass(const sSlopeDesign<float>&) noexcept;
extern template sSlopeCascade<float> designAllPass(const sSlopeDesign<float>&) noexcept;
extern template sSlopeCascade<double> designGentleBandPass(const sSlopeDesign<double>&) noexcept;
extern template sSlopeCascade<double> designAllPass(const sSlopeDesign<double>&) noexcept;
} // namespace NDspAtoms
