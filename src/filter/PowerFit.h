#pragma once

#include <array>
#include <cstddef>
#include <cstdint>
#include <optional>

namespace NDspAtoms {
inline constexpr std::size_t QUADRATIC_TERM_COUNT = 3;

// Ascending powers of s, normalized to the cutoff frequency.
template <typename Scalar> using tQuadratic = std::array<Scalar, QUADRATIC_TERM_COUNT>;

template <typename Scalar> struct sAnalogSection {
    tQuadratic<Scalar> mNumerator;
    tQuadratic<Scalar> mDenominator;
};

// A state-variable section: H = direct + (band * t + low) / (1 + damping * t + t^2).
template <typename Scalar> struct sFittedSection {
    Scalar mWarp;
    Scalar mDamping;
    Scalar mDirect;
    Scalar mBand;
    Scalar mLow;
};

template <typename Scalar> struct sTurningPoints {
    std::array<Scalar, 2> mRatios{};
    std::uint32_t mCount{};
};

// Fits the squared magnitude of an analog section with a digital biquad. The
// response at DC is fixed; callers choose the four remaining conditions.
// Frequencies are ratios to the cutoff, and centre is the cutoff's half angle.
template <typename Scalar> class CPowerFit {
  public:
    enum class eTerm : std::uint8_t {
        NUMERATOR_LINEAR,
        NUMERATOR_QUADRATIC,
        DENOMINATOR_LINEAR,
        DENOMINATOR_QUADRATIC
    };

    CPowerFit(const sAnalogSection<Scalar>& section, Scalar centre) noexcept;
    CPowerFit& matchPower(Scalar ratio) noexcept {
        return matchPower(ratio, ratio);
    }
    // Gives the digital filter at ratio the analog power at sourceRatio.
    CPowerFit& matchPower(Scalar ratio, Scalar sourceRatio) noexcept;
    // Matches the power and a zero slope.
    CPowerFit& matchTurningPoint(Scalar ratio) noexcept;
    CPowerFit& fixTerm(eTerm term, Scalar value) noexcept;
    // Empty if the conditions have no stable, minimum-phase solution.
    std::optional<sFittedSection<Scalar>> solve() const noexcept;

  private:
    static constexpr std::size_t TERM_COUNT = 4;
    using tEquation = std::array<Scalar, TERM_COUNT + 1>;

    void addEquation(const tEquation& equation) noexcept;
    Scalar position(Scalar ratio) const noexcept;

    tQuadratic<Scalar> mNumeratorPower;
    tQuadratic<Scalar> mDenominatorPower;
    Scalar mCentre;
    Scalar mSine;
    std::array<tEquation, TERM_COUNT> mEquations{};
    std::uint32_t mEquationCount{};
};

// Coefficients of |c0 + c1 s + c2 s^2|^2 in the squared frequency ratio.
template <typename Scalar>
tQuadratic<Scalar> powerTerms(const tQuadratic<Scalar>& section) noexcept;

// Finds a minimum-phase quadratic in the TPT frequency variable with the given
// power in sin^2(w/2) / sineSquared.
template <typename Scalar>
std::optional<tQuadratic<Scalar>> spectralFactor(const tQuadratic<Scalar>& power,
                                                 Scalar sineSquared) noexcept;

// Positive frequencies, in ascending order, where the section's gain changes direction.
template <typename Scalar>
sTurningPoints<Scalar> turningPoints(const sAnalogSection<Scalar>& section) noexcept;

// Uses the prewarped bilinear transform.
template <typename Scalar>
sFittedSection<Scalar> bilinearSection(const sAnalogSection<Scalar>& section,
                                       Scalar centre) noexcept;

template <typename Scalar>
sFittedSection<Scalar> invertedSection(const sFittedSection<Scalar>& section) noexcept;

// Keeps the analog response of a first-order section up to Nyquist.
template <typename Scalar>
sFittedSection<Scalar> firstOrderSection(const sAnalogSection<Scalar>& section,
                                         Scalar centre) noexcept;

extern template class CPowerFit<float>;
extern template class CPowerFit<double>;
extern template tQuadratic<float> powerTerms(const tQuadratic<float>&) noexcept;
extern template tQuadratic<double> powerTerms(const tQuadratic<double>&) noexcept;
extern template std::optional<tQuadratic<float>> spectralFactor(const tQuadratic<float>&,
                                                                float) noexcept;
extern template std::optional<tQuadratic<double>> spectralFactor(const tQuadratic<double>&,
                                                                 double) noexcept;
extern template sTurningPoints<float> turningPoints(const sAnalogSection<float>&) noexcept;
extern template sTurningPoints<double> turningPoints(const sAnalogSection<double>&) noexcept;
extern template sFittedSection<float> bilinearSection(const sAnalogSection<float>&, float) noexcept;
extern template sFittedSection<double> bilinearSection(const sAnalogSection<double>&,
                                                       double) noexcept;
extern template sFittedSection<float> firstOrderSection(const sAnalogSection<float>&,
                                                        float) noexcept;
extern template sFittedSection<double> firstOrderSection(const sAnalogSection<double>&,
                                                         double) noexcept;
extern template sFittedSection<float> invertedSection(const sFittedSection<float>&) noexcept;
extern template sFittedSection<double> invertedSection(const sFittedSection<double>&) noexcept;
} // namespace NDspAtoms
