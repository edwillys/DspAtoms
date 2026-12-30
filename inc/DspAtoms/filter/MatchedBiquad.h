#pragma once

namespace NDspAtoms {
template <typename Scalar> struct sWideBandPassDesign;

template <typename Scalar> struct sBiquad {
    Scalar mB0 = 1;
    Scalar mB1 = 0;
    Scalar mB2 = 0;
    Scalar mA1 = 0;
    Scalar mA2 = 0;
};

template <typename Scalar> struct sMatchedBandPassSettings {
    Scalar mCentre; // Angle of the centre frequency, where Nyquist is pi.
    Scalar mDamping;
    // Stopband point that the skirt goes through, between the centre and Nyquist.
    Scalar mAnchorFraction;
};

/** Band-pass with the poles, centre gain, and one skirt point of its analog version. */
template <typename Scalar>
sBiquad<Scalar> makeMatchedBandPass(const sMatchedBandPassSettings<Scalar>& settings) noexcept;

template <typename Scalar> struct sWideBandPassSection {
    Scalar mWarp;
    Scalar mDamping;
    Scalar mDirect;
    Scalar mBand;
};

template <typename Scalar> struct sWideBandPassPrototype {
    Scalar mHalfAngle;
    Scalar mDamping;
    Scalar mDcSlope;
};

template <typename Scalar>
sWideBandPassSection<Scalar>
fitWideBandPass(const sWideBandPassDesign<Scalar>& design,
                const sWideBandPassPrototype<Scalar>& prototype) noexcept;

extern template sBiquad<float> makeMatchedBandPass(const sMatchedBandPassSettings<float>&) noexcept;
extern template sBiquad<double>
makeMatchedBandPass(const sMatchedBandPassSettings<double>&) noexcept;
extern template sWideBandPassSection<float>
fitWideBandPass(const sWideBandPassDesign<float>&, const sWideBandPassPrototype<float>&) noexcept;
extern template sWideBandPassSection<double>
fitWideBandPass(const sWideBandPassDesign<double>&, const sWideBandPassPrototype<double>&) noexcept;
} // namespace NDspAtoms
