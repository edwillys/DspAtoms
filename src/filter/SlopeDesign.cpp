#include "SlopeDesign.h"

#include "EqFilterConstants.h"

#include <algorithm>
#include <cmath>
#include <complex>
#include <numbers>
#include <numeric>
#include <optional>
#include <utility>

namespace NDspAtoms {
namespace {
constexpr float PAIR_GAIN_DB_SCALE = 80.0f; // One pole radius of a pair, for amplitude in dB.
constexpr float POLE_GAIN_DB_SCALE = PAIR_GAIN_DB_SCALE / 2;

template <typename Scalar> Scalar decibelRatio(Scalar gainDb, float scale) noexcept {
    constexpr Scalar DB_LOG_BASE = Scalar{10};
    return std::pow(DB_LOG_BASE, gainDb / static_cast<Scalar>(scale));
}

// Butterworth poles for a fractional order. Poles keep the spacing of the exact
// order, so the damping changes smoothly between whole orders.
template <typename Scalar> struct sButterworth {
    explicit sButterworth(Scalar order) noexcept
        : mOrder(order), mPoleCount(static_cast<std::uint32_t>(std::ceil(order))),
          mPairCount(mPoleCount / 2), mHasRealPole(mPoleCount != 2 * mPairCount) {}

    Scalar angle(std::uint32_t pair) const noexcept {
        constexpr auto RIGHT_ANGLE = std::numbers::pi_v<Scalar> / Scalar{2};
        return RIGHT_ANGLE * (Scalar{1} - static_cast<Scalar>(2 * pair + 1) / mOrder);
    }
    Scalar damping(std::uint32_t pair) const noexcept {
        return Scalar{2} * std::cos(angle(pair));
    }
    // The first pair is the most resonant one. Its Q fades in above the first order.
    Scalar resonance(std::uint32_t pair, Scalar quality) const noexcept {
        if (pair != 0)
            return Scalar{1};
        return std::lerp(Scalar{1}, quality, std::min(mOrder - Scalar{1}, Scalar{1}));
    }
    // Damping for sections that share a gain. Just above an odd order, the last pair
    // starts as the split real poles of that order. The product of all dampings then
    // moves geometrically to sqrt(2), its value at the next even order.
    Scalar sharedGainDamping(std::uint32_t pair, Scalar gainDb) const noexcept {
        if (mHasRealPole || pair + 1 != mPairCount)
            return damping(pair);
        const auto lowerOrder = static_cast<Scalar>(mPoleCount - 1);
        const auto radius = decibelRatio(gainDb / lowerOrder, PAIR_GAIN_DB_SCALE);
        auto product =
            std::pow(radius + Scalar{1} / radius, static_cast<Scalar>(mPoleCount) - mOrder) *
            std::pow(std::numbers::sqrt2_v<Scalar>, mOrder - lowerOrder);
        for (std::uint32_t other = 0; other < pair; ++other)
            product /= damping(other);
        return product;
    }
    // Share of the total gain, in poles.
    Scalar pairWeight(std::uint32_t pair) const noexcept {
        return std::min(Scalar{2}, mOrder - static_cast<Scalar>(2 * pair));
    }
    Scalar realWeight() const noexcept {
        return mOrder - static_cast<Scalar>(2 * mPairCount);
    }

    Scalar mOrder;
    std::uint32_t mPoleCount;
    std::uint32_t mPairCount;
    bool mHasRealPole;
};

template <typename Scalar> Scalar nyquistRatio(Scalar centre) noexcept {
    return std::numbers::pi_v<Scalar> / (Scalar{2} * centre);
}

// A section centred above Nyquist: follow the part of its analog curve that remains.
// The base already holds any fixed terms, which replace the lowest anchors.
template <typename Scalar>
std::optional<sFittedSection<Scalar>> fitBelowNyquist(const CPowerFit<Scalar>& base, Scalar centre,
                                                      std::uint32_t fixedTerms = 0) noexcept {
    // Start with the most accurate anchors. Later entries stay solvable for sharper curves.
    constexpr std::array ANCHORS{std::array{Scalar{0.4}, Scalar{0.7}, Scalar{0.9}, Scalar{1}},
                                 std::array{Scalar{0.3}, Scalar{0.6}, Scalar{0.8}, Scalar{0.9}},
                                 std::array{Scalar{0.2}, Scalar{0.4}, Scalar{0.6}, Scalar{0.8}}};
    const auto nyquist = nyquistRatio(centre);
    for (const auto& anchors : ANCHORS) {
        auto fit = base;
        for (auto index = fixedTerms; index < anchors.size(); ++index)
            fit.matchPower(anchors[index] * nyquist);
        if (const auto solution = fit.solve())
            return solution;
    }
    return std::nullopt;
}

template <typename Scalar> bool isAboveNyquist(Scalar centre) noexcept {
    return centre > FILTER_CENTRE_WARP_LIMIT<Scalar> * std::numbers::pi_v<Scalar>;
}

template <typename Scalar>
sFittedSection<Scalar> highCutSection(const sAnalogSection<Scalar>& section,
                                      Scalar centre) noexcept {
    using tFit = CPowerFit<Scalar>;
    using eTerm = typename tFit::eTerm;
    if (isAboveNyquist(centre)) {
        const auto fit = fitBelowNyquist(tFit(section, centre), centre);
        return fit ? *fit : bilinearSection(section, centre);
    }
    constexpr Scalar MINIMUM_KNEE = Scalar{0.5};
    const auto damping = section.mDenominator[1];
    const auto peak = std::sqrt(std::max(Scalar{0}, Scalar{1} - damping * damping / Scalar{2}));
    const auto knee = std::max(MINIMUM_KNEE, peak);
    if (const auto fit = tFit(section, centre)
                             .matchPower(knee / Scalar{2})
                             .matchPower(knee)
                             .matchPower(Scalar{1})
                             .matchPower(nyquistRatio(centre))
                             .solve())
        return *fit;
    // Without a stable five-point fit, keep DC, the knee and the cutoff at first order.
    if (const auto fit = tFit(section, centre)
                             .matchPower(knee)
                             .matchPower(Scalar{1})
                             .fixTerm(eTerm::NUMERATOR_QUADRATIC, Scalar{0})
                             .fixTerm(eTerm::DENOMINATOR_QUADRATIC, Scalar{0})
                             .solve())
        return *fit;
    return bilinearSection(section, centre);
}

// The base fixes the response around DC. A double zero there also fixes how fast the stopband
// falls.
template <typename Scalar>
sFittedSection<Scalar> lowCutAboveNyquist(const sAnalogSection<Scalar>& section,
                                          const CPowerFit<Scalar>& base, Scalar centre,
                                          Scalar doubleZeroTerm) noexcept {
    using eTerm = typename CPowerFit<Scalar>::eTerm;
    const auto hasDoubleZero = !(section.mNumerator[1] > Scalar{0});
    const auto fit =
        hasDoubleZero ? fitBelowNyquist(CPowerFit<Scalar>(base).fixTerm(eTerm::NUMERATOR_QUADRATIC,
                                                                        doubleZeroTerm),
                                        centre, 2)
                      : fitBelowNyquist(base, centre, 1);
    return fit ? *fit : bilinearSection(section, centre);
}

template <typename Scalar>
sFittedSection<Scalar> lowCutSection(const sAnalogSection<Scalar>& section,
                                     Scalar centre) noexcept {
    using tFit = CPowerFit<Scalar>;
    using eTerm = typename tFit::eTerm;
    constexpr Scalar LOWER_SKIRT = Scalar{0.2};
    constexpr Scalar UPPER_KNEE = Scalar{1.1};
    constexpr Scalar MAX_KNEE_NYQUIST_FRACTION = Scalar{0.95};
    constexpr Scalar DAMPING_TOLERANCE = Scalar{0.001};
    const auto nyquist = nyquistRatio(centre);
    const auto zero = section.mNumerator[1];
    const auto damping = section.mDenominator[1];
    const auto halfPower = damping * damping / Scalar{2};
    const auto resonant = halfPower < Scalar{1} - DAMPING_TOLERANCE;
    // Keep the exact response around DC: one zero has a finite slope, two have none.
    const auto sinc = std::sin(centre) / centre;
    const auto sincSquared = sinc * sinc;
    const auto base =
        tFit(section, centre).fixTerm(eTerm::NUMERATOR_LINEAR, zero * zero * sincSquared);
    if (isAboveNyquist(centre))
        return lowCutAboveNyquist(section, base, centre, sincSquared * sincSquared);
    if (!resonant || zero > Scalar{0}) {
        const auto peak =
            resonant ? Scalar{1} + halfPower * (Scalar{1} - halfPower * halfPower) / Scalar{2}
                     : Scalar{1};
        const auto knee = std::min(peak, MAX_KNEE_NYQUIST_FRACTION * nyquist);
        if (const auto fit = tFit(base)
                                 .matchPower(LOWER_SKIRT * knee)
                                 .matchPower(knee)
                                 .matchPower(nyquist)
                                 .solve())
            return *fit;
    }
    const auto upper = resonant ? std::min(UPPER_KNEE, std::midpoint(Scalar{1}, nyquist)) : nyquist;
    if (const auto fit = tFit(base)
                             .fixTerm(eTerm::NUMERATOR_QUADRATIC, sincSquared * sincSquared)
                             .matchPower(Scalar{1})
                             .matchPower(upper)
                             .solve())
        return *fit;
    return bilinearSection(section, centre);
}

template <typename Scalar>
Scalar powerAt(const tQuadratic<Scalar>& section, Scalar ratio) noexcept {
    const auto [constant, linear, quadratic] = powerTerms(section);
    const auto squared = ratio * ratio;
    return constant + squared * (linear + squared * quadratic);
}

// Geometric mean of the zero and pole radii.
template <typename Scalar> Scalar middleRatio(const sAnalogSection<Scalar>& section) noexcept {
    return Scalar{1} / std::sqrt(std::sqrt(section.mNumerator[2] * section.mDenominator[2]));
}

// A fit can meet its four conditions and still ring between them. Keep a fit only
// if it follows the analog gain around the transition.
template <typename Scalar>
bool followsAnalog(const std::optional<sFittedSection<Scalar>>& fit,
                   const sAnalogSection<Scalar>& section, Scalar centre) noexcept {
    if (!fit)
        return false;
    constexpr std::uint32_t STEP_COUNT = 8;
    constexpr Scalar MAX_NYQUIST_FRACTION = Scalar{0.8};
    constexpr Scalar LOWER_SPAN = Scalar{0.3};
    constexpr Scalar UPPER_SPAN = Scalar{3};
    constexpr Scalar MAX_POWER_RATIO = Scalar{1.2022644346174129}; // 0.8 dB
    const auto top = MAX_NYQUIST_FRACTION * nyquistRatio(centre);
    const auto middle = middleRatio(section);
    const auto lower = LOWER_SPAN * std::min(middle, top);
    const auto step =
        std::pow(std::min(UPPER_SPAN * middle, top) / lower, Scalar{1} / Scalar{STEP_COUNT});
    const tQuadratic<Scalar> numerator{fit->mDirect + fit->mLow,
                                       fit->mDirect * fit->mDamping + fit->mBand, fit->mDirect};
    const tQuadratic<Scalar> denominator{1, fit->mDamping, 1};
    auto ratio = lower;
    for (std::uint32_t point = 0; point <= STEP_COUNT; ++point) {
        const auto warped = std::tan(centre * ratio) / fit->mWarp;
        const auto difference = powerAt(numerator, warped) * powerAt(section.mDenominator, ratio) /
                                (powerAt(denominator, warped) * powerAt(section.mNumerator, ratio));
        if (!(difference < MAX_POWER_RATIO && difference * MAX_POWER_RATIO > Scalar{1}))
            return false;
        ratio *= step;
    }
    return true;
}

template <typename Scalar>
std::optional<sFittedSection<Scalar>> fitTurningPoints(const sAnalogSection<Scalar>& section,
                                                       Scalar centre) noexcept {
    using tFit = CPowerFit<Scalar>;
    constexpr Scalar MINIMUM_RATIO = Scalar{0.05};
    const auto nyquist = nyquistRatio(centre);
    const auto all = turningPoints(section);
    const auto usable = [nyquist](Scalar ratio) {
        return ratio > MINIMUM_RATIO && ratio < nyquist;
    };
    std::array<Scalar, 2> turns{};
    const auto end =
        std::copy_if(all.mRatios.begin(), all.mRatios.begin() + all.mCount, turns.begin(), usable);
    if (end == turns.begin())
        return std::nullopt;

    if (end == turns.end()) {
        // Read the gain for Nyquist closer to the second turn as it approaches Nyquist.
        constexpr Scalar FAR_NYQUIST_SOURCE = Scalar{0.8};
        constexpr Scalar NEAR_NYQUIST_RISE = Scalar{0.15};
        const auto closeness = turns[1] / nyquist;
        const auto source =
            nyquist * (FAR_NYQUIST_SOURCE + NEAR_NYQUIST_RISE * closeness * closeness);
        if (const auto fit = tFit(section, centre)
                                 .matchTurningPoint(turns[0])
                                 .matchPower(turns[1])
                                 .matchPower(nyquist, source)
                                 .solve();
            followsAnalog(fit, section, centre))
            return fit;
    }
    // Wide sections keep the skirt below the turn; the second fit keeps the turn itself.
    constexpr Scalar MAX_SKIRT_WIDTH = Scalar{0.8};
    const auto& numerator = section.mNumerator;
    const auto width =
        std::min(MAX_SKIRT_WIDTH, numerator[1] / (Scalar{2} * std::sqrt(numerator[2])));
    if (const auto fit = tFit(section, centre)
                             .matchPower((Scalar{1} - width) * turns[0])
                             .matchPower((Scalar{1} - width / Scalar{2}) * turns[0])
                             .matchPower(turns[0])
                             .matchPower(nyquist)
                             .solve();
        followsAnalog(fit, section, centre))
        return fit;
    return tFit(section, centre)
        .matchTurningPoint(turns[0])
        .matchPower(turns[0] / Scalar{2})
        .matchPower(nyquist)
        .solve();
}

template <typename Scalar> struct sTransitionAnchors {
    Scalar mUpper; // Relative to the centre of the section.
    Scalar mLower; // Relative to the upper anchor.
    Scalar mNyquistSource;
};

// A section whose zeros and poles have different radii: a shelf or half of a bell.
template <typename Scalar>
sFittedSection<Scalar> transitionSection(const sAnalogSection<Scalar>& section, Scalar centre,
                                         eShelfFit shelfFit) noexcept {
    constexpr Scalar FLAT_TOLERANCE = Scalar{0.000001};
    // The conditions become dependent as the zeros approach the poles.
    if (std::abs(section.mNumerator[1] - section.mDenominator[1]) <=
            FLAT_TOLERANCE * section.mDenominator[1] &&
        std::abs(section.mNumerator[2] - section.mDenominator[2]) <=
            FLAT_TOLERANCE * section.mDenominator[2])
        return bilinearSection(section, centre);
    if (shelfFit == eShelfFit::TURNING_POINTS) {
        const auto fit = fitTurningPoints(section, centre);
        if (followsAnalog(fit, section, centre))
            return *fit;
    }

    // Ordered by accuracy. Later entries stay solvable closer to Nyquist.
    constexpr std::array ANCHORS{sTransitionAnchors<Scalar>{Scalar{0.5}, Scalar{0.29}, Scalar{1}},
                                 sTransitionAnchors<Scalar>{Scalar{1.04}, Scalar{0.1}, Scalar{1}},
                                 sTransitionAnchors<Scalar>{Scalar{0.3}, Scalar{0.3}, Scalar{1}},
                                 sTransitionAnchors<Scalar>{Scalar{0.8}, Scalar{0.2}, Scalar{0.9}},
                                 sTransitionAnchors<Scalar>{Scalar{1}, Scalar{0.3}, Scalar{0.8}}};
    constexpr Scalar MAX_ANCHOR_NYQUIST_FRACTION = Scalar{0.9};
    constexpr Scalar MIDDLE_ANCHOR = Scalar{0.96};
    constexpr Scalar MINIMUM_SOURCE_SPACING = Scalar{1.2};
    const auto nyquist = nyquistRatio(centre);
    const auto middle = middleRatio(section);
    for (const auto& anchors : ANCHORS) {
        const auto upper = std::min(anchors.mUpper * middle, MAX_ANCHOR_NYQUIST_FRACTION * nyquist);
        const auto source = std::max(anchors.mNyquistSource * nyquist,
                                     std::min(nyquist, MINIMUM_SOURCE_SPACING * upper));
        if (const auto fit = CPowerFit<Scalar>(section, centre)
                                 .matchPower(anchors.mLower * upper)
                                 .matchPower(MIDDLE_ANCHOR * upper)
                                 .matchPower(upper)
                                 .matchPower(nyquist, source)
                                 .solve();
            followsAnalog(fit, section, centre))
            return *fit;
    }
    return bilinearSection(section, centre);
}

// A bell section with its zeros and poles at the centre frequency.
template <typename Scalar>
sFittedSection<Scalar> peakSection(const sAnalogSection<Scalar>& section, Scalar centre) noexcept {
    if (isAboveNyquist(centre)) {
        const auto fit = fitBelowNyquist(CPowerFit<Scalar>(section, centre), centre);
        return fit ? *fit : bilinearSection(section, centre);
    }
    constexpr Scalar MAX_SKIRT_WIDTH = Scalar{0.8};
    constexpr Scalar SHOULDER_FRACTION = Scalar{0.05};
    constexpr Scalar NYQUIST_SOURCE = Scalar{0.9};
    constexpr Scalar MINIMUM_NYQUIST_SOURCE = Scalar{1.2};
    const auto bandwidth =
        std::sqrt(section.mNumerator[1] * section.mDenominator[1] / section.mDenominator[2]);
    const auto width = std::min(MAX_SKIRT_WIDTH, bandwidth / std::numbers::sqrt2_v<Scalar>);
    const auto nyquist = nyquistRatio(centre);
    const auto source =
        std::min(nyquist, std::max(NYQUIST_SOURCE * nyquist, MINIMUM_NYQUIST_SOURCE));
    const auto fit = CPowerFit<Scalar>(section, centre)
                         .matchPower(Scalar{1} - width)
                         .matchPower(Scalar{1} - SHOULDER_FRACTION * width)
                         .matchPower(Scalar{1})
                         .matchPower(nyquist, source)
                         .solve();
    return fit ? *fit : bilinearSection(section, centre);
}

// Bell sections are peaks if their resonances stay at the centre.
template <typename Scalar>
sFittedSection<Scalar> bellSection(const sAnalogSection<Scalar>& section, Scalar centre) noexcept {
    constexpr Scalar CENTRE_TOLERANCE = Scalar{0.000001};
    const auto peak = std::abs(section.mNumerator[2] - Scalar{1}) < CENTRE_TOLERANCE &&
                      std::abs(section.mDenominator[2] - Scalar{1}) < CENTRE_TOLERANCE;
    return peak ? peakSection(section, centre)
                : transitionSection(section, centre, eShelfFit::TURNING_POINTS);
}

// A slope below one pole is spread over staggered pole/zero pairs.
constexpr std::uint32_t GENTLE_CELL_COUNT = 6;
template <typename Scalar> constexpr Scalar GENTLE_CELL_OCTAVES = Scalar{2.5};

// Zero-to-pole frequency ratio of one pair.
template <typename Scalar> Scalar gentleCellSpread(Scalar order) noexcept {
    // One order is 6 dB per octave, while a full pole falls by 20*log10(2) dB.
    constexpr Scalar POLES_PER_ORDER = Scalar{0.9965784284662087};
    return std::exp2(GENTLE_CELL_OCTAVES<Scalar> * order * POLES_PER_ORDER);
}

template <typename Scalar>
sSlopeCascade<Scalar> designGentleCut(const sSlopeDesign<Scalar>& design, bool highPass) noexcept {
    const auto step =
        std::exp2(highPass ? -GENTLE_CELL_OCTAVES<Scalar> : GENTLE_CELL_OCTAVES<Scalar>);
    const auto zero = Scalar{1} / gentleCellSpread(design.mOrder);
    const auto numerator =
        highPass ? tQuadratic<Scalar>{zero, 1, 0} : tQuadratic<Scalar>{1, zero, 0};
    sSlopeCascade<Scalar> cascade;
    auto centre = design.mCentre;
    for (std::uint32_t cell = 0; cell < GENTLE_CELL_COUNT; ++cell) {
        cascade.append(firstOrderSection<Scalar>({numerator, {1, 1, 0}}, centre));
        centre *= step;
    }
    return cascade;
}

// A fractional order adds one real zero, placed to keep -3 dB at the cutoff.
template <typename Scalar> Scalar fractionalZero(const sButterworth<Scalar>& poles) noexcept {
    if (std::ceil(poles.mOrder) <= poles.mOrder)
        return Scalar{0};
    auto power = poles.mHasRealPole ? Scalar{1} : Scalar{1} / Scalar{2};
    for (std::uint32_t pair = 0; pair < poles.mPairCount; ++pair)
        power *= poles.damping(pair) * poles.damping(pair);
    return std::sqrt(std::max(Scalar{0}, power - Scalar{1}));
}

template <typename Scalar> tQuadratic<Scalar> conjugatePair(std::complex<Scalar> root) noexcept {
    const auto squaredRadius = std::norm(root);
    return {Scalar{1}, -Scalar{2} * root.real() / squaredRadius, Scalar{1} / squaredRadius};
}

// Applies the low-pass to band-pass transform to a pair of poles. The two resulting
// sections have reciprocal radii; the first is below the centre frequency.
template <typename Scalar>
// NOLINTNEXTLINE(bugprone-easily-swappable-parameters) - Both describe one pole pair.
std::array<tQuadratic<Scalar>, 2> bandPoles(Scalar radius, Scalar damping) noexcept {
    const auto half = damping / Scalar{2};
    if (half <= Scalar{1}) {
        const std::complex<Scalar> pole{-half, std::sqrt(Scalar{1} - half * half)};
        const auto scaled = pole * (radius / Scalar{2});
        const auto offset = std::sqrt(scaled * scaled - Scalar{1});
        std::array poles{scaled + offset, scaled - offset};
        if (std::norm(poles[0]) > std::norm(poles[1]))
            std::swap(poles[0], poles[1]);
        return {conjugatePair(poles[0]), conjugatePair(poles[1])};
    }
    // Two real poles: each one becomes a pair of resonances at the centre.
    const auto split = std::sqrt(half * half - Scalar{1});
    return {tQuadratic<Scalar>{1, radius * (half - split), 1},
            tQuadratic<Scalar>{1, radius * (half + split), 1}};
}
} // namespace

template <typename Scalar>
sSlopeCascade<Scalar> designCut(const sSlopeDesign<Scalar>& design, bool highPass) noexcept {
    if (design.mOrder < Scalar{1})
        return designGentleCut(design, highPass);
    const sButterworth<Scalar> poles(design.mOrder);
    const auto zero = fractionalZero(poles);
    sSlopeCascade<Scalar> cascade;
    for (std::uint32_t pair = 0; pair < poles.mPairCount; ++pair) {
        const auto resonance = poles.resonance(pair, design.mQuality);
        const auto last = pair + 1 == poles.mPairCount && !poles.mHasRealPole;
        const auto linear = last ? zero / resonance : Scalar{0};
        const tQuadratic<Scalar> denominator{1, poles.damping(pair) / resonance, 1};
        cascade.append(highPass
                           ? lowCutSection<Scalar>({{0, linear, 1}, denominator}, design.mCentre)
                           : highCutSection<Scalar>({{1, linear, 0}, denominator}, design.mCentre));
    }
    if (poles.mHasRealPole) {
        const auto numerator =
            highPass ? tQuadratic<Scalar>{zero, 1, 0} : tQuadratic<Scalar>{1, zero, 0};
        cascade.append(firstOrderSection<Scalar>({numerator, {1, 1, 0}}, design.mCentre));
    }
    return cascade;
}

template <typename Scalar>
sSlopeCascade<Scalar> designBrickwall(Scalar centre, bool highPass) noexcept {
    struct sPrototype {
        Scalar mZero; // Stopband zero relative to the passband edge.
        Scalar mPoleLinear;
        Scalar mPoleQuadratic;
    };
    // Low-pass prototype: scipy.signal.ellipap(12, 0.025, 90), normalized to unity at DC.
    // Each pole pair sits next to its closest zero to keep the section gains low.
    constexpr std::array PROTOTYPE{
        sPrototype{Scalar{1.141179688356527}, Scalar{0.02924757047480203},
                   Scalar{0.9744865801988012}},
        sPrototype{Scalar{1.1801751937003597}, Scalar{0.10481638129346485},
                   Scalar{1.0249560567033675}},
        sPrototype{Scalar{1.2836986544513003}, Scalar{0.24657405108015418},
                   Scalar{1.162122449614991}},
        sPrototype{Scalar{1.5345188525313358}, Scalar{0.5746524817381359},
                   Scalar{1.507261669845479}},
        sPrototype{Scalar{2.2475026806945713}, Scalar{1.485835914251767},
                   Scalar{2.483068325512372}},
        sPrototype{Scalar{6.258082790766713}, Scalar{4.026986134533072},
                   Scalar{5.212966943489173}}};
    sSlopeCascade<Scalar> cascade;
    for (const auto& [zero, linear, quadratic] : PROTOTYPE) {
        sAnalogSection<Scalar> section{{1, 0, Scalar{1} / (zero * zero)}, {1, linear, quadratic}};
        if (highPass)
            section = {{section.mNumerator[2] / quadratic, 0, Scalar{1} / quadratic},
                       {1, linear / quadratic, Scalar{1} / quadratic}};
        cascade.append(bilinearSection(section, centre));
    }
    return cascade;
}

template <typename Scalar>
sSlopeCascade<Scalar> designHighShelf(const sSlopeDesign<Scalar>& design, Scalar gainDb,
                                      eShelfFit shelfFit) noexcept {
    const sButterworth<Scalar> poles(design.mOrder);
    const auto poleGainDb = gainDb / design.mOrder;
    sSlopeCascade<Scalar> cascade;
    for (std::uint32_t pair = 0; pair < poles.mPairCount; ++pair) {
        const auto radius = decibelRatio(poleGainDb * poles.pairWeight(pair), PAIR_GAIN_DB_SCALE);
        const auto damping =
            poles.sharedGainDamping(pair, gainDb) / poles.resonance(pair, design.mQuality);
        cascade.append(
            transitionSection<Scalar>({{1, damping * radius, radius * radius},
                                       {1, damping / radius, Scalar{1} / (radius * radius)}},
                                      design.mCentre, shelfFit));
    }
    if (poles.mHasRealPole) {
        const auto radius = decibelRatio(poleGainDb * poles.realWeight(), POLE_GAIN_DB_SCALE);
        cascade.append(firstOrderSection<Scalar>({{1, radius, 0}, {1, Scalar{1} / radius, 0}},
                                                 design.mCentre));
    }
    return cascade;
}

template <typename Scalar>
sSlopeCascade<Scalar> designBell(const sSlopeDesign<Scalar>& design, Scalar gainDb) noexcept {
    // Transform a shelf prototype to a band around the centre frequency.
    const sButterworth<Scalar> poles(design.mOrder);
    const auto poleGainDb = std::abs(gainDb) / design.mOrder;
    const auto bandwidth = std::numbers::sqrt2_v<Scalar> / design.mQuality;
    sSlopeCascade<Scalar> cascade;
    for (std::uint32_t pair = 0; pair < poles.mPairCount; ++pair) {
        const auto radius = decibelRatio(poleGainDb * poles.pairWeight(pair), PAIR_GAIN_DB_SCALE);
        const auto damping = poles.sharedGainDamping(pair, gainDb);
        const auto zeros = bandPoles(bandwidth * radius, damping);
        const auto resonances = bandPoles(bandwidth / radius, damping);
        for (std::size_t side = 0; side < zeros.size(); ++side)
            cascade.append(bellSection<Scalar>({zeros[side], resonances[side]}, design.mCentre));
    }
    if (poles.mHasRealPole) {
        const auto radius = decibelRatio(poleGainDb * poles.realWeight(), POLE_GAIN_DB_SCALE);
        cascade.append(peakSection<Scalar>({{1, bandwidth * radius, 1}, {1, bandwidth / radius, 1}},
                                           design.mCentre));
    }
    if (gainDb < Scalar{0})
        std::transform(cascade.mSections.begin(), cascade.mSections.begin() + cascade.mCount,
                       cascade.mSections.begin(),
                       [](const auto& section) { return invertedSection(section); });
    return cascade;
}

template <typename Scalar>
sSlopeCascade<Scalar> designGentleBandPass(const sSlopeDesign<Scalar>& design) noexcept {
    // Transform a gentle high cut to a band around the centre frequency.
    const auto step = std::exp2(GENTLE_CELL_OCTAVES<Scalar>);
    const auto spread = gentleCellSpread(design.mOrder);
    const auto gain = Scalar{1} / spread;
    auto bandwidth = std::numbers::sqrt2_v<Scalar> / design.mQuality;
    sSlopeCascade<Scalar> cascade;
    for (std::uint32_t cell = 0; cell < GENTLE_CELL_COUNT; ++cell) {
        // The outer gain cancels the bandwidth ratio at the centre.
        cascade.append(
            peakSection<Scalar>({{gain, bandwidth, gain}, {1, bandwidth, 1}}, design.mCentre));
        bandwidth *= step;
    }
    return cascade;
}

template <typename Scalar>
sSlopeCascade<Scalar> designAllPass(const sSlopeDesign<Scalar>& design) noexcept {
    const sButterworth<Scalar> poles(design.mOrder);
    sSlopeCascade<Scalar> cascade;
    for (std::uint32_t pair = 0; pair < poles.mPairCount; ++pair) {
        const auto damping = poles.damping(pair) / poles.resonance(pair, design.mQuality);
        cascade.append(
            bilinearSection<Scalar>({{1, -damping, 1}, {1, damping, 1}}, design.mCentre));
    }
    // (s - 1) / (s + 1), with one common factor to keep a second-order section.
    if (poles.mHasRealPole)
        cascade.append(bilinearSection<Scalar>({{-1, 0, 1}, {1, 2, 1}}, design.mCentre));
    return cascade;
}

template sSlopeCascade<float> designCut(const sSlopeDesign<float>&, bool) noexcept;
template sSlopeCascade<double> designCut(const sSlopeDesign<double>&, bool) noexcept;
template sSlopeCascade<float> designBrickwall(float, bool) noexcept;
template sSlopeCascade<double> designBrickwall(double, bool) noexcept;
template sSlopeCascade<float> designHighShelf(const sSlopeDesign<float>&, float,
                                              eShelfFit) noexcept;
template sSlopeCascade<double> designHighShelf(const sSlopeDesign<double>&, double,
                                               eShelfFit) noexcept;
template sSlopeCascade<float> designBell(const sSlopeDesign<float>&, float) noexcept;
template sSlopeCascade<double> designBell(const sSlopeDesign<double>&, double) noexcept;
template sSlopeCascade<float> designGentleBandPass(const sSlopeDesign<float>&) noexcept;
template sSlopeCascade<float> designAllPass(const sSlopeDesign<float>&) noexcept;
template sSlopeCascade<double> designGentleBandPass(const sSlopeDesign<double>&) noexcept;
template sSlopeCascade<double> designAllPass(const sSlopeDesign<double>&) noexcept;
} // namespace NDspAtoms
