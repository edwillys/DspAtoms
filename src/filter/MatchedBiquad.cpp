#include "DspAtoms/filter/MatchedBiquad.h"

#include "DspAtoms/filter/EqLimits.h"

#include <algorithm>
#include <cmath>
#include <complex>
#include <numbers>

namespace NDspAtoms {
template <typename Scalar>
sBiquad<Scalar> makeMatchedBandPass(const sMatchedBandPassSettings<Scalar>& settings) noexcept {
    const auto centre = settings.mCentre;
    const auto decay = -settings.mDamping / Scalar{2};
    const auto root = std::sqrt(std::complex<Scalar>{decay * decay - Scalar{1}, Scalar{0}});
    const auto poleOne = std::exp(centre * (decay + root));
    const auto poleTwo = std::exp(centre * (decay - root));
    // Factor out the exact DC zero, then fit the remaining first-order numerator.
    // Use an interior stopband point: anchoring at Nyquist overweights the band edge.
    const auto power = [&](Scalar angle) {
        const auto inverseZ = std::polar(Scalar{1}, -angle);
        const auto dcZero = Scalar{2} * std::sin(angle / Scalar{2});
        const std::complex<Scalar> frequency{Scalar{0}, angle / centre};
        const auto band = settings.mDamping * frequency;
        return std::norm(band / (Scalar{1} + band + frequency * frequency)) *
               std::norm((Scalar{1} - poleOne * inverseZ) * (Scalar{1} - poleTwo * inverseZ)) /
               (dcZero * dcZero);
    };
    const auto anchor = std::lerp(centre, std::numbers::pi_v<Scalar>, settings.mAnchorFraction);
    const auto centrePower = power(centre);
    const auto product =
        (centrePower - power(anchor)) / (Scalar{2} * (std::cos(centre) - std::cos(anchor)));
    const auto sine = Scalar{2} * std::sin(centre / Scalar{2});
    const auto cosine = Scalar{2} * std::cos(centre / Scalar{2});
    // Keep the centre gain exact even when the stopband target has no real spectral factor.
    const auto realizable =
        std::clamp(product, -centrePower / (sine * sine), centrePower / (cosine * cosine));
    const auto sum = std::sqrt(std::max(Scalar{0}, centrePower + realizable * sine * sine));
    const auto difference =
        std::sqrt(std::max(Scalar{0}, centrePower - realizable * cosine * cosine));
    const auto leading = (sum + difference) / Scalar{2};
    const auto trailing = (sum - difference) / Scalar{2};
    return {leading, trailing - leading, -trailing, -(poleOne + poleTwo).real(),
            (poleOne * poleTwo).real()};
}

template <typename Scalar>
sWideBandPassSection<Scalar>
fitWideBandPass(const sWideBandPassDesign<Scalar>& design,
                const sWideBandPassPrototype<Scalar>& prototype) noexcept {
    constexpr auto HALF_NYQUIST_ANGLE = std::numbers::pi_v<Scalar> / Scalar{2};
    const auto anchor = HALF_NYQUIST_ANGLE * std::tanh(design.mAnchorFraction *
                                                       prototype.mHalfAngle / HALF_NYQUIST_ANGLE);
    const auto sine = std::sin(anchor);
    const auto position = sine * sine;
    const auto curvature =
        std::fma(design.mNumeratorCurvatureRange, position, design.mNumeratorCurvature);
    const auto toAnalog = [&](Scalar halfAngle) {
        const auto ratio = halfAngle / prototype.mHalfAngle;
        const auto real = Scalar{1} - ratio * ratio;
        const auto imag = prototype.mDamping * ratio;
        return real * real + imag * imag;
    };

    // Fit D(x) in |H|² = 4*dcSlope²*x*(1 + curvature*x)/D(x), with x = sin²(w/2).
    // Match the analog low-frequency curvature and an interior magnitude.
    const auto halfAngleSquared = prototype.mHalfAngle * prototype.mHalfAngle;
    const auto linear = (prototype.mDamping * prototype.mDamping - Scalar{2}) / halfAngleSquared +
                        curvature - Scalar{1} / Scalar{3};
    const auto sinc = sine / anchor;
    const auto atAnchor = sinc * sinc * (Scalar{1} + curvature * position) * toAnalog(anchor);
    const auto quadratic =
        (atAnchor - std::fma(linear, position, Scalar{1})) / (position * position);

    // If the unconstrained fit is too resonant, limit Nyquist lift and retain damping.
    constexpr auto MIN_NYQUIST_POWER_RATIO = Scalar{0.5};
    constexpr auto MIN_DAMPING_RATIO = Scalar{0.5};
    const auto nyquistTarget = (Scalar{1} + curvature) * toAnalog(HALF_NYQUIST_ANGLE) /
                               (HALF_NYQUIST_ANGLE * HALF_NYQUIST_ANGLE);
    const auto nyquistRoot = std::sqrt(
        std::max(Scalar{1} + linear + quadratic, MIN_NYQUIST_POWER_RATIO * nyquistTarget));
    const auto warp = Scalar{1} / std::sqrt(nyquistRoot);
    const auto minDamping = MIN_DAMPING_RATIO * prototype.mDamping;
    const auto damping = std::sqrt(
        std::max(Scalar{2} + (Scalar{2} + linear) / nyquistRoot, minDamping * minDamping));
    const auto gain = Scalar{2} * prototype.mDcSlope * warp;
    return {warp, damping, gain * std::sqrt(Scalar{1} + curvature) * warp, gain};
}

template sBiquad<float> makeMatchedBandPass(const sMatchedBandPassSettings<float>&) noexcept;
template sBiquad<double> makeMatchedBandPass(const sMatchedBandPassSettings<double>&) noexcept;
template sWideBandPassSection<float> fitWideBandPass(const sWideBandPassDesign<float>&,
                                                     const sWideBandPassPrototype<float>&) noexcept;
template sWideBandPassSection<double>
fitWideBandPass(const sWideBandPassDesign<double>&, const sWideBandPassPrototype<double>&) noexcept;
} // namespace NDspAtoms
