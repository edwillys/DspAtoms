#include "DspAtoms/filter/StateVariable.h"

namespace NDspAtoms {
template <typename Scalar> void sStateVariableSection<Scalar>::scaleOutput(Scalar gain) noexcept {
    mDirectMix *= gain;
    mBandMix *= gain;
    mLowMix *= gain;
}

template <typename Scalar>
std::complex<Scalar>
sStateVariableSection<Scalar>::response(sResponsePoint<Scalar> point) const noexcept {
    if (point.mAtNyquist)
        return mDirectMix;
    const auto ratio = point.mWarpedFrequency / mWarp;
    const auto lowPass =
        Scalar{1} / std::complex<Scalar>{Scalar{1} - ratio * ratio, mDamping * ratio};
    const auto bandPass = std::complex<Scalar>{Scalar{0}, ratio} * lowPass;
    return mDirectMix + mBandMix * bandPass + mLowMix * lowPass;
}

template <typename Scalar>
Scalar sStateVariableSection<Scalar>::power(sResponsePoint<Scalar> point) const noexcept {
    if (point.mAtNyquist)
        return mDirectMix * mDirectMix;
    const auto ratio = point.mWarpedFrequency / mWarp;
    const auto squared = ratio * ratio;
    const auto real = Scalar{1} - squared;
    const auto realZero = mDirectMix * real + mLowMix;
    const auto imaginaryZero = mDirectMix * mDamping + mBandMix;
    return (realZero * realZero + squared * imaginaryZero * imaginaryZero) /
           (real * real + squared * mDamping * mDamping);
}

template <typename Scalar>
// NOLINTNEXTLINE(bugprone-easily-swappable-parameters) - Usual filter design order.
sStateVariableSection<Scalar> makeStateVariableSection(Scalar warp, Scalar damping,
                                                       sSectionMix<Scalar> mix) noexcept {
    const auto first = Scalar{1} / (Scalar{1} + warp * (warp + damping));
    const auto second = warp * first;
    return {first, second, warp * second, mix.mDirect, mix.mBand, mix.mLow, warp, damping};
}

template struct sStateVariableSection<float>;
template struct sStateVariableSection<double>;
template sStateVariableSection<float> makeStateVariableSection(float, float,
                                                               sSectionMix<float>) noexcept;
template sStateVariableSection<double> makeStateVariableSection(double, double,
                                                                sSectionMix<double>) noexcept;
} // namespace NDspAtoms
