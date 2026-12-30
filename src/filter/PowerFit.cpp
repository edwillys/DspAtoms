#include "PowerFit.h"

#include "EqFilterConstants.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numbers>
#include <utility>

namespace NDspAtoms {
namespace {
template <typename Scalar>
Scalar evaluate(const tQuadratic<Scalar>& polynomial, Scalar value) noexcept {
    return polynomial[0] + value * (polynomial[1] + value * polynomial[2]);
}

template <typename Scalar>
sFittedSection<Scalar> toSection(const tQuadratic<Scalar>& numerator,
                                 const tQuadratic<Scalar>& denominator, Scalar scale) noexcept {
    const auto constant = denominator[0];
    const auto root = std::sqrt(denominator[2] / constant);
    const auto damping = denominator[1] / (constant * root);
    const auto direct = numerator[2] / denominator[2];
    return {scale / root, damping, direct, numerator[1] / (constant * root) - direct * damping,
            numerator[0] / constant - direct};
}

template <typename Scalar, std::size_t Count>
bool pivotRows(std::array<std::array<Scalar, Count + 1>, Count>& rows,
               std::size_t column) noexcept {
    const auto first = rows.begin() + static_cast<std::ptrdiff_t>(column);
    const auto pivot = std::max_element(first, rows.end(), [column](const auto& a, const auto& b) {
        return std::abs(a[column]) < std::abs(b[column]);
    });
    std::swap(*first, *pivot);
    return std::abs((*first)[column]) > std::numeric_limits<Scalar>::min();
}

template <typename Scalar, std::size_t Count>
void eliminateBelow(std::array<std::array<Scalar, Count + 1>, Count>& rows,
                    std::size_t column) noexcept {
    for (std::size_t row = column + 1; row < Count; ++row) {
        const auto factor = rows[row][column] / rows[column][column];
        for (std::size_t term = column; term <= Count; ++term)
            rows[row][term] -= factor * rows[column][term];
    }
}

template <typename Scalar, std::size_t Count>
std::optional<std::array<Scalar, Count>>
solveLinear(std::array<std::array<Scalar, Count + 1>, Count> rows) noexcept {
    for (std::size_t column = 0; column < Count; ++column) {
        if (!pivotRows<Scalar, Count>(rows, column))
            return std::nullopt;
        eliminateBelow<Scalar, Count>(rows, column);
    }
    std::array<Scalar, Count> solution{};
    for (std::size_t remaining = Count; remaining > 0; --remaining) {
        const auto row = remaining - 1;
        auto value = rows[row][Count];
        for (std::size_t term = remaining; term < Count; ++term)
            value -= rows[row][term] * solution[term];
        solution[row] = value / rows[row][row];
    }
    return solution;
}
} // namespace

template <typename Scalar>
tQuadratic<Scalar> powerTerms(const tQuadratic<Scalar>& section) noexcept {
    const auto [constant, linear, quadratic] = section;
    return {constant * constant, linear * linear - Scalar{2} * constant * quadratic,
            quadratic * quadratic};
}

template <typename Scalar>
std::optional<tQuadratic<Scalar>> spectralFactor(const tQuadratic<Scalar>& power,
                                                 Scalar sineSquared) noexcept {
    // Changing to the TPT frequency variable before factoring gives stable poles
    // and minimum-phase zeros whenever both squared terms are real.
    const auto fourth = sineSquared * (sineSquared * power[0] + power[1]) + power[2];
    if (!(fourth > Scalar{0}) || !std::isfinite(fourth))
        return std::nullopt;
    const auto constant = std::sqrt(power[0]);
    const auto quadratic = std::sqrt(fourth);
    const auto squaredLinear =
        Scalar{2} * (sineSquared * power[0] + constant * quadratic) + power[1];
    if (!(squaredLinear >= Scalar{0}) || !std::isfinite(squaredLinear))
        return std::nullopt;
    return tQuadratic<Scalar>{constant, std::sqrt(squaredLinear), quadratic};
}

template <typename Scalar>
sTurningPoints<Scalar> turningPoints(const sAnalogSection<Scalar>& section) noexcept {
    const auto n = powerTerms(section.mNumerator);
    const auto d = powerTerms(section.mDenominator);
    // The derivative of n(x) / d(x) is zero where a*x^2 + b*x + c is zero.
    const auto a = n[2] * d[1] - n[1] * d[2];
    const auto b = Scalar{2} * (n[2] * d[0] - n[0] * d[2]);
    const auto c = n[1] * d[0] - n[0] * d[1];
    const auto discriminant = b * b - Scalar{4} * a * c;
    if (!(discriminant > Scalar{0}))
        return {};
    // This form keeps the finite root accurate when the quadratic term vanishes.
    const auto sum = -(b + std::copysign(std::sqrt(discriminant), b)) / Scalar{2};
    std::array roots{sum / a, c / sum};
    std::sort(roots.begin(), roots.end());
    sTurningPoints<Scalar> result;
    for (const auto root : roots) {
        if (root > Scalar{0} && std::isfinite(root))
            result.mRatios[result.mCount++] = std::sqrt(root);
    }
    return result;
}

template <typename Scalar>
CPowerFit<Scalar>::CPowerFit(const sAnalogSection<Scalar>& section, Scalar centre) noexcept
    : mNumeratorPower(powerTerms(section.mNumerator)),
      mDenominatorPower(powerTerms(section.mDenominator)), mCentre(centre),
      mSine(std::sin(centre)) {}

template <typename Scalar> Scalar CPowerFit<Scalar>::position(Scalar ratio) const noexcept {
    const auto relativeSine = std::sin(mCentre * ratio) / mSine;
    return relativeSine * relativeSine;
}

template <typename Scalar> void CPowerFit<Scalar>::addEquation(const tEquation& equation) noexcept {
    auto largest = Scalar{0};
    for (std::size_t term = 0; term < TERM_COUNT; ++term)
        largest = std::max(largest, std::abs(equation[term]));
    auto& row = mEquations[mEquationCount++];
    std::transform(equation.begin(), equation.end(), row.begin(),
                   [largest](Scalar term) { return term / largest; });
}

template <typename Scalar>
// NOLINTNEXTLINE(bugprone-easily-swappable-parameters) - A digital ratio and its analog source.
CPowerFit<Scalar>& CPowerFit<Scalar>::matchPower(Scalar ratio, Scalar sourceRatio) noexcept {
    const auto squared = sourceRatio * sourceRatio;
    const auto power = evaluate(mNumeratorPower, squared) / evaluate(mDenominatorPower, squared);
    const auto x = position(ratio);
    addEquation({Scalar{1}, x, -power, -power * x, (power - mNumeratorPower[0]) / x});
    return *this;
}

template <typename Scalar>
CPowerFit<Scalar>& CPowerFit<Scalar>::matchTurningPoint(Scalar ratio) noexcept {
    matchPower(ratio);
    const auto squared = ratio * ratio;
    const auto power = evaluate(mNumeratorPower, squared) / evaluate(mDenominatorPower, squared);
    const auto doubled = Scalar{2} * position(ratio);
    addEquation({Scalar{1}, doubled, -power, -power * doubled, Scalar{0}});
    return *this;
}

template <typename Scalar>
CPowerFit<Scalar>& CPowerFit<Scalar>::fixTerm(eTerm term, Scalar value) noexcept {
    tEquation equation{};
    equation[static_cast<std::size_t>(term)] = Scalar{1};
    equation[TERM_COUNT] = value;
    addEquation(equation);
    return *this;
}

template <typename Scalar>
std::optional<sFittedSection<Scalar>> CPowerFit<Scalar>::solve() const noexcept {
    const auto terms = solveLinear<Scalar, TERM_COUNT>(mEquations);
    if (!terms)
        return std::nullopt;
    const auto& [n1, n2, d1, d2] = *terms;
    const auto sineSquared = mSine * mSine;
    const auto numerator =
        spectralFactor(tQuadratic<Scalar>{mNumeratorPower[0], n1, n2}, sineSquared);
    const auto denominator = spectralFactor(tQuadratic<Scalar>{Scalar{1}, d1, d2}, sineSquared);
    if (!numerator || !denominator)
        return std::nullopt;
    return toSection(*numerator, *denominator, mSine);
}

template <typename Scalar>
sFittedSection<Scalar> bilinearSection(const sAnalogSection<Scalar>& section,
                                       Scalar centre) noexcept {
    constexpr auto MAX_CENTRE = FILTER_CENTRE_WARP_LIMIT<Scalar> * std::numbers::pi_v<Scalar>;
    return toSection(section.mNumerator, section.mDenominator,
                     std::tan(std::min(centre, MAX_CENTRE)));
}

template <typename Scalar>
sFittedSection<Scalar> invertedSection(const sFittedSection<Scalar>& section) noexcept {
    const tQuadratic<Scalar> numerator{section.mLow + section.mDirect,
                                       section.mBand + section.mDirect * section.mDamping,
                                       section.mDirect};
    return toSection({Scalar{1}, section.mDamping, Scalar{1}}, numerator, section.mWarp);
}

template <typename Scalar>
sFittedSection<Scalar> firstOrderSection(const sAnalogSection<Scalar>& section,
                                         Scalar centre) noexcept {
    // Replace w^2 with x*(4 + n2*x) / (1 + d1*x + d2*x^2), where x = sin^2(w/2).
    // The slope at DC is exact, and the terms solve w^2 at 0.09, 0.9 and 1 times Nyquist.
    constexpr Scalar DC_SLOPE = Scalar{4};
    constexpr Scalar NUMERATOR_QUADRATIC = Scalar{-3.72696};
    constexpr Scalar DENOMINATOR_LINEAR = Scalar{-1.266051};
    constexpr Scalar DENOMINATOR_QUADRATIC = Scalar{0.293715};
    const auto angle = Scalar{2} * centre;
    const auto angleSquared = angle * angle;
    const auto mapped = [angleSquared](const tQuadratic<Scalar>& polynomial) {
        const auto constant = polynomial[0] * polynomial[0];
        const auto slope = polynomial[1] * polynomial[1] / angleSquared;
        const tQuadratic<Scalar> power{constant, constant * DENOMINATOR_LINEAR + slope * DC_SLOPE,
                                       constant * DENOMINATOR_QUADRATIC +
                                           slope * NUMERATOR_QUADRATIC};
        // The mapping is positive up to Nyquist, so every first-order section has a factor.
        return *spectralFactor(power, Scalar{1});
    };
    return toSection(mapped(section.mNumerator), mapped(section.mDenominator), Scalar{1});
}

template class CPowerFit<float>;
template class CPowerFit<double>;
template tQuadratic<float> powerTerms(const tQuadratic<float>&) noexcept;
template tQuadratic<double> powerTerms(const tQuadratic<double>&) noexcept;
template std::optional<tQuadratic<float>> spectralFactor(const tQuadratic<float>&, float) noexcept;
template std::optional<tQuadratic<double>> spectralFactor(const tQuadratic<double>&,
                                                          double) noexcept;
template sTurningPoints<float> turningPoints(const sAnalogSection<float>&) noexcept;
template sTurningPoints<double> turningPoints(const sAnalogSection<double>&) noexcept;
template sFittedSection<float> bilinearSection(const sAnalogSection<float>&, float) noexcept;
template sFittedSection<double> bilinearSection(const sAnalogSection<double>&, double) noexcept;
template sFittedSection<float> firstOrderSection(const sAnalogSection<float>&, float) noexcept;
template sFittedSection<double> firstOrderSection(const sAnalogSection<double>&, double) noexcept;
template sFittedSection<float> invertedSection(const sFittedSection<float>&) noexcept;
template sFittedSection<double> invertedSection(const sFittedSection<double>&) noexcept;
} // namespace NDspAtoms
