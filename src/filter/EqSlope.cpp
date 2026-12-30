#include "EqSlope.h"
#include "DspAtoms/filter/EqLimits.h"
#include "DspAtoms/filter/MatchedBiquad.h"
#include "DspAtoms/filter/StateVariable.h"
#include "EqFilterConstants.h"
#include "PowerFit.h"
#include "SlopeDesign.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstdint>
#include <limits>
#include <numbers>

namespace NDspAtoms {
namespace {
template <typename Scalar> Scalar minimumSlope(eBandShape shape) noexcept {
    return static_cast<Scalar>(minimumSlopeDb(shape));
}

// Snaps a rounded slope to a whole number of steps.
template <typename Scalar> Scalar slopeSteps(Scalar slopeDb, float stepDb) noexcept {
    const auto step = static_cast<Scalar>(stepDb);
    const auto requested = slopeDb / step;
    const auto nearest = std::round(requested);
    return std::abs(slopeDb - nearest * step) <= Scalar{SLOPE_LANDMARK_TOLERANCE_DB} ? nearest
                                                                                     : requested;
}

template <typename Scalar> struct sPowerFitPoint {
    Scalar mPosition;
    Scalar mDifference;
};

template <typename Scalar> struct sPowerTerms {
    Scalar mLinear;
    Scalar mQuadratic;
};

template <typename Scalar>
sPowerTerms<Scalar> bandDenominator(std::uint32_t index, std::uint32_t order,
                                    Scalar width) noexcept {
    if (index == order - 1 && order != 2 * (order / 2))
        return {width, Scalar{1}};
    // Apply (s² + 1)/(width*s) to the normalized Butterworth poles.
    const auto pair = index / 2;
    const auto angle =
        std::numbers::pi_v<Scalar> *
        (Scalar{0.5} + static_cast<Scalar>(2 * pair + 1) / static_cast<Scalar>(2 * order));
    const auto half = std::polar(width / Scalar{2}, angle);
    const auto wide = half - std::sqrt(half * half - Scalar{1});
    const auto pole = index == 2 * pair ? Scalar{1} / wide : wide;
    const auto squared = std::norm(pole);
    return {-Scalar{2} * pole.real() / squared, Scalar{1} / squared};
}

template <typename Scalar>
sPowerTerms<Scalar> notchDenominator(Scalar centre, sPowerTerms<Scalar> prototype) noexcept {
    const auto sinc = [](Scalar angle) {
        return std::abs(angle) <= std::numeric_limits<Scalar>::epsilon() ? Scalar{1}
                                                                         : std::sin(angle) / angle;
    };
    const auto sine = std::sin(centre);
    const auto sincCentre = sinc(centre);
    const auto fit = [&](Scalar ratio) {
        const auto scale = sinc(centre * (ratio - Scalar{1})) * sinc(centre * (ratio + Scalar{1})) /
                           (sincCentre * sincCentre);
        const auto real = Scalar{1} - prototype.mQuadratic * ratio * ratio;
        const auto imag = prototype.mLinear * ratio;
        const auto power = scale * scale * (real * real + imag * imag);
        const auto relativeSine = std::sin(centre * ratio) / sine;
        const auto position = relativeSine * relativeSine;
        return sPowerFitPoint{position, (power - Scalar{1}) / position};
    };
    // Keep the digital notch zeros exact and fit the denominator at the skirt and centre.
    const auto skirt = fit(Scalar{0.5});
    const auto atCentre = fit(Scalar{1});
    const auto quadratic =
        (atCentre.mDifference - skirt.mDifference) / (atCentre.mPosition - skirt.mPosition);
    const auto linear = atCentre.mDifference - quadratic * atCentre.mPosition;
    const tQuadratic<Scalar> fitted{1, linear, quadratic};
    if (const auto denominator = spectralFactor(fitted, sine * sine))
        return {(*denominator)[1], (*denominator)[2]};

    // The prewarped transform remains stable if the two-point fit cannot be factored.
    const auto cosine = std::cos(centre);
    return {prototype.mLinear * cosine, prototype.mQuadratic * cosine * cosine};
}
template <typename Scalar>
Scalar clampFrequency(Scalar frequencyHz, const sEqLimits<Scalar>& limits,
                      Scalar sampleRateHz) noexcept {
    const auto maximum =
        std::min(limits.mMaximumFrequencyHz, sampleRateHz * FILTER_CENTRE_WARP_LIMIT<Scalar>);
    return std::clamp(frequencyHz, std::min(limits.mMinimumFrequencyHz, maximum), maximum);
}

template <typename Scalar>
Scalar clampQuality(Scalar quality, const sEqLimits<Scalar>& limits) noexcept {
    return std::clamp(quality, limits.mMinimumQ, limits.mMaximumQ);
}

template <typename Scalar>
sStateVariableSection<Scalar> blendSections(const sStateVariableSection<Scalar>& from,
                                            const sStateVariableSection<Scalar>& to,
                                            Scalar amount) noexcept {
    const auto damping = std::lerp(from.mDamping, to.mDamping, amount);
    const auto direct = std::lerp(from.mDirectMix, to.mDirectMix, amount);
    const auto band = std::lerp(from.mBandMix + from.mDirectMix * from.mDamping,
                                to.mBandMix + to.mDirectMix * to.mDamping, amount);
    return makeStateVariableSection(
        std::lerp(from.mWarp, to.mWarp, amount), damping,
        {direct, band - direct * damping, std::lerp(from.mLowMix, to.mLowMix, amount)});
}

template <typename Scalar>
sBandCascade<Scalar> toBand(const sSlopeCascade<Scalar>& cascade, Scalar gain) noexcept {
    sBandCascade<Scalar> band;
    for (std::uint32_t index = 0; index < cascade.mCount; ++index) {
        const auto& section = cascade.mSections[index];
        band.append(makeStateVariableSection(section.mWarp, section.mDamping,
                                             {section.mDirect, section.mBand, section.mLow}));
    }
    if (band.mCount != 0)
        band.mSections[0].scaleOutput(gain);
    return band;
}

template <typename Scalar>
sStateVariableSection<Scalar>
makeMatchedBandPassSection(const sMatchedBandPassSettings<Scalar>& settings) noexcept {
    const auto matched = makeMatchedBandPass(settings);
    const auto dc = Scalar{1} + matched.mA1 + matched.mA2;
    // Near DC the coefficient sum loses precision, and the plain transform is accurate there.
    constexpr auto MIN_DC_SUM = Scalar{1024} * std::numeric_limits<Scalar>::epsilon();
    if (dc <= MIN_DC_SUM)
        return makeStateVariableSection(std::tan(settings.mCentre / Scalar{2}), settings.mDamping,
                                        {Scalar{0}, settings.mDamping, Scalar{0}});

    // Undo the bilinear transform of the matched biquad to run it in the state-variable form.
    const auto nyquist = Scalar{1} - matched.mA1 + matched.mA2;
    const auto warp = std::sqrt(dc / nyquist);
    const auto damping = Scalar{2} * (Scalar{1} - matched.mA2) / (nyquist * warp);
    const auto direct = (matched.mB0 - matched.mB1 + matched.mB2) / nyquist;
    const auto low = (matched.mB0 + matched.mB1 + matched.mB2) / dc;
    const auto band = Scalar{2} * (matched.mB0 - matched.mB2) / (nyquist * warp);
    return makeStateVariableSection(warp, damping, {direct, band - direct * damping, low - direct});
}

/** Settings inside the limits, and the values that every shape derives from them. */
template <typename Scalar> struct sBandDesign {
    const sEqLimits<Scalar>& mLimits;
    Scalar mSampleRateHz;
    eBandShape mShape;
    Scalar mSlopeDb;
    Scalar mGainDb;
    Scalar mQuality;
    Scalar mCentre; // Half the angle of the centre frequency, below Nyquist.
    // Most filters may lie above Nyquist, where the lower part of their curve stays audible.
    Scalar mAnalogHz;
    Scalar mAnalogCentre;
};

template <typename Scalar>
sBandCascade<Scalar> designFlatTilt(const sBandDesign<Scalar>& band) noexcept {
    const auto& design = band.mLimits.mWideTilt;
    const auto step = std::exp2(design.mSpacingOctaves);
    const auto edge = design.mFirstShelfHz / std::sqrt(step);
    const auto slope = design.mSlopePerGainDb * band.mGainDb;
    constexpr Scalar DB_LOG_BASE = Scalar{10};
    const auto spread =
        std::pow(DB_LOG_BASE, slope * design.mSpacingOctaves / SQRT_AMPLITUDE_DB_SCALE<Scalar>);
    auto scale = std::pow(DB_LOG_BASE,
                          -slope * std::log2(band.mAnalogHz / edge) / AMPLITUDE_DB_SCALE<Scalar>);
    const auto nyquist = band.mSampleRateHz / Scalar{2};
    constexpr Scalar MAX_FIT_NYQUIST_RATIO = Scalar{0.8};
    // Keep the final fit within the transition range of the two highest shelves.
    const auto lastShelfOctaves =
        static_cast<Scalar>(2 * design.mSectionPairs - 1) * design.mSpacingOctaves;
    const auto upperFitHz = edge * std::exp2(lastShelfOctaves);
    const auto factors = [nyquist, upperFitHz, spread](Scalar shelfHz) {
        // Match each first-order shelf at DC, Nyquist, and an interior point,
        // with the opposite tilt exchanging its pole and zero.
        const auto ratio = std::min(
            {shelfHz / (Scalar{2} * nyquist), upperFitHz / nyquist, MAX_FIT_NYQUIST_RATIO});
        const auto argument = std::numbers::pi_v<Scalar> * ratio / Scalar{2};
        const auto common =
            (Scalar{2} / std::numbers::pi_v<Scalar>)*std::cos(argument) /
            ((std::sin(argument) / argument) * std::sqrt(Scalar{1} - ratio * ratio));
        const auto relative = nyquist / shelfHz;
        return std::array{common * std::hypot(Scalar{1}, relative * spread),
                          common * std::hypot(Scalar{1}, relative / spread)};
    };

    sBandCascade<Scalar> cascade;
    auto shelfHz = design.mFirstShelfHz;
    for (std::uint32_t pair = 0; pair < design.mSectionPairs; ++pair) {
        const auto [firstZero, firstPole] = factors(shelfHz);
        const auto [secondZero, secondPole] = factors(shelfHz * step);
        const auto quadratic = firstPole * secondPole;
        const auto root = std::sqrt(quadratic);
        const auto linear = firstPole + secondPole;
        const auto direct = firstZero * secondZero / quadratic;
        const auto bandMix = (firstZero + secondZero - direct * linear) / root;
        cascade.append(makeStateVariableSection(
            Scalar{1} / root, linear / root,
            {scale * direct, scale * bandMix, scale * (Scalar{1} - direct)}));
        scale = Scalar{1};
        shelfHz *= step * step;
    }
    return cascade;
}

template <typename Scalar>
sBandCascade<Scalar> designNotch(const sBandDesign<Scalar>& band) noexcept {
    const auto count = slopeSteps(band.mSlopeDb, SLOPE_DB_PER_BIQUAD);
    const auto lower = static_cast<std::uint32_t>(count);
    const auto fraction = count - static_cast<Scalar>(lower);
    const auto sine = std::sin(band.mCentre);
    const auto cosine = std::cos(band.mCentre);
    const auto width = std::numbers::sqrt2_v<Scalar> / band.mQuality;
    const auto section = [&](std::uint32_t index, std::uint32_t order) {
        return notchDenominator(band.mCentre, bandDenominator(index, order, width));
    };
    sBandCascade<Scalar> cascade;
    for (std::uint32_t index = 0; static_cast<Scalar>(index) < count; ++index) {
        const auto existing = index < lower;
        const auto start = existing ? section(index, lower) : section(index, lower + 1);
        const auto end = fraction > Scalar{} ? section(index, lower + 1) : start;
        const auto linear = std::lerp(start.mLinear, end.mLinear, fraction);
        const auto quadratic = std::lerp(start.mQuadratic, end.mQuadratic, fraction);
        const auto root = std::sqrt(quadratic);
        const auto weight = existing ? Scalar{1} : fraction;
        const auto direct = std::lerp(Scalar{1}, cosine * cosine / quadratic, weight);
        const auto bandMix = (Scalar{1} - weight - direct) * linear / root;
        cascade.append(makeStateVariableSection(sine / root, linear / root,
                                                {direct, bandMix, Scalar{1} - direct}));
    }
    return cascade;
}

template <typename Scalar> struct sBandPassSectionDesign {
    std::uint32_t mIndex;
    std::uint32_t mOrder;
    Scalar mFitAmount;
};

template <typename Scalar>
sStateVariableSection<Scalar>
designBandPassSection(const sBandDesign<Scalar>& band,
                      sBandPassSectionDesign<Scalar> design) noexcept {
    const auto width = std::numbers::sqrt2_v<Scalar> / band.mQuality;
    if (design.mOrder == 1) {
        constexpr auto SINGLE_ANCHOR_FRACTION = Scalar{1} / std::numbers::sqrt2_v<Scalar>;
        const auto quality = clampQuality(Scalar{1} / width, band.mLimits);
        return makeMatchedBandPassSection(sMatchedBandPassSettings<Scalar>{
            Scalar{2} * band.mCentre, Scalar{1} / quality, SINGLE_ANCHOR_FRACTION});
    }

    const auto prototype = bandDenominator(design.mIndex, design.mOrder, width);
    const auto relative = Scalar{1} / std::sqrt(prototype.mQuadratic);
    const auto damping = prototype.mLinear * relative;
    const auto nominal = Scalar{2} * band.mCentre * relative;
    const auto fit = [&] {
        const auto result = fitWideBandPass(
            band.mLimits.mWideBandPass, sWideBandPassPrototype{nominal / Scalar{2}, damping,
                                                               width / (Scalar{2} * band.mCentre)});
        return makeStateVariableSection(
            result.mWarp, result.mDamping,
            {result.mDirect, result.mBand - result.mDirect * result.mDamping, -result.mDirect});
    };
    if (design.mFitAmount >= Scalar{1})
        return fit();

    // Compress outlying analog sections toward Nyquist without folding their poles
    // or moving the sections near the band's centre.
    constexpr auto NYQUIST_ANGLE = std::numbers::pi_v<Scalar>;
    const auto knee = std::max(NYQUIST_ANGLE / Scalar{2}, Scalar{2} * band.mCentre);
    const auto room = NYQUIST_ANGLE - knee;
    const auto excess = std::max(Scalar{}, nominal - knee);
    const auto angle = std::min(nominal, knee) + room * (excess / (room + excess));
    const auto section = makeMatchedBandPassSection(sMatchedBandPassSettings<Scalar>{
        angle, damping, band.mLimits.mSteepBandPassAnchorFraction});
    return design.mFitAmount > Scalar{} ? blendSections(section, fit(), design.mFitAmount)
                                        : section;
}

/** How much the wide fit replaces the matched sections. */
template <typename Scalar> Scalar wideBandPassAmount(const sBandDesign<Scalar>& band) noexcept {
    if (!(band.mLimits.mWideBandPass.mAnchorFraction > Scalar{}))
        return Scalar{};
    // The blend starts when the skirt is an eighth of the way to Nyquist, and ends at a quarter.
    constexpr Scalar SKIRT_STARTS_PER_NYQUIST = 8;
    // Blend in as the analog bandwidth spans the centre and the upper skirt approaches Nyquist.
    const auto halfWidth = Scalar{1} / (std::numbers::sqrt2_v<Scalar> * band.mQuality);
    const auto upperEdge = band.mCentre * (std::hypot(Scalar{1}, halfWidth) + halfWidth);
    return std::clamp(Scalar{2} * halfWidth - Scalar{1}, Scalar{}, Scalar{1}) *
           std::clamp(SKIRT_STARTS_PER_NYQUIST * upperEdge / std::numbers::pi_v<Scalar> - Scalar{1},
                      Scalar{}, Scalar{1});
}

template <typename Scalar>
sBandCascade<Scalar> designBandPass(const sBandDesign<Scalar>& band) noexcept {
    const auto count = slopeSteps(band.mSlopeDb, SLOPE_DB_PER_BIQUAD);
    if (count < Scalar{1})
        return toBand(
            designGentleBandPass(sSlopeDesign<Scalar>{band.mCentre, count, band.mQuality}),
            Scalar{1});
    const auto lower = static_cast<std::uint32_t>(count);
    const auto fraction = count - static_cast<Scalar>(lower);
    const auto upper = fraction > Scalar{} ? lower + 1 : lower;
    const auto fitAmount = wideBandPassAmount(band);
    const sResponsePoint<Scalar> centrePoint{std::tan(band.mCentre), false};
    sBandCascade<Scalar> cascade;
    auto logGain = Scalar{};
    for (std::uint32_t index = 0; index < upper; ++index) {
        const auto end = designBandPassSection(band, {index, upper, fitAmount});
        auto section = end;
        if (upper != lower) {
            const auto start = index < lower
                                   ? designBandPassSection(band, {index, lower, fitAmount})
                                   : makeStateVariableSection(end.mWarp, end.mDamping,
                                                              {Scalar{1}, Scalar{0}, Scalar{0}});
            section = blendSections(start, end, fraction);
        }
        logGain += std::log(section.power(centrePoint)) / Scalar{2};
        cascade.append(section);
    }

    const auto peakNormalization = Scalar{1} - fitAmount * std::min(count - Scalar{1}, Scalar{1});
    const auto scale = std::exp(-peakNormalization * logGain / static_cast<Scalar>(upper));
    for (std::uint32_t index = 0; index < upper; ++index)
        cascade.mSections[index].scaleOutput(scale);
    return cascade;
}

template <typename Scalar>
sBandCascade<Scalar> designShelf(const sBandDesign<Scalar>& band) noexcept {
    const sSlopeDesign<Scalar> design{
        band.mAnalogCentre, slopeSteps(band.mSlopeDb, SLOPE_DB_PER_POLE),
        clampQuality(std::pow(band.mQuality, band.mLimits.mShelfQExponent), band.mLimits)};
    // A low shelf is a high shelf with the opposite gain, raised by its gain. A tilt
    // is a high shelf with twice the gain, lowered by half of it.
    const auto gainDb = band.mGainDb;
    auto shelfGainDb = gainDb;
    auto offsetDb = Scalar{0};
    auto shelfFit = eShelfFit::TURNING_POINTS;
    if (band.mShape == eBandShape::LOW_SHELF) {
        shelfGainDb = -gainDb;
        offsetDb = gainDb;
    } else if (band.mShape == eBandShape::TILT_SHELF) {
        shelfGainDb = Scalar{2} * gainDb;
        offsetDb = -gainDb;
        shelfFit = band.mLimits.mTiltShelfFit;
    }
    constexpr Scalar DB_LOG_BASE = Scalar{10};
    return toBand(designHighShelf(design, shelfGainDb, shelfFit),
                  std::pow(DB_LOG_BASE, offsetDb / AMPLITUDE_DB_SCALE<Scalar>));
}
} // namespace

template <typename Scalar>
sBandCascade<Scalar> designBand(const sBandSettings<Scalar>& settings,
                                const sEqLimits<Scalar>& limits, Scalar sampleRateHz) noexcept {
    constexpr auto GAIN_LIMIT_DB = FILTER_COEFFICIENT_GAIN_LIMIT_DB<Scalar>;
    constexpr auto PI = std::numbers::pi_v<Scalar>;
    const auto analogHz =
        std::clamp(settings.mFrequencyHz, limits.mMinimumFrequencyHz, limits.mMaximumFrequencyHz);
    const sBandDesign<Scalar> band{
        limits,
        sampleRateHz,
        settings.mShape,
        std::clamp(settings.mSlopeDb, minimumSlope<Scalar>(settings.mShape), Scalar{MAX_SLOPE_DB}),
        std::clamp(settings.mGainDb, -GAIN_LIMIT_DB, GAIN_LIMIT_DB),
        clampQuality(settings.mQ, limits),
        PI * clampFrequency(settings.mFrequencyHz, limits, sampleRateHz) / sampleRateHz,
        analogHz,
        PI * analogHz / sampleRateHz};
    const auto poles = slopeSteps(band.mSlopeDb, SLOPE_DB_PER_POLE);
    switch (settings.mShape) {
    case eBandShape::LOW_CUT:
    case eBandShape::HIGH_CUT: {
        const auto highPass = settings.mShape == eBandShape::LOW_CUT;
        return toBand(
            isBrickwall(settings.mShape, static_cast<float>(settings.mSlopeDb))
                ? designBrickwall(band.mCentre, highPass)
                : designCut(sSlopeDesign<Scalar>{band.mAnalogCentre, poles, band.mQuality},
                            highPass),
            Scalar{1});
    }
    case eBandShape::LOW_SHELF:
    case eBandShape::HIGH_SHELF:
    case eBandShape::TILT_SHELF:
        return designShelf(band);
    case eBandShape::BELL:
        return toBand(
            designBell(sSlopeDesign<Scalar>{band.mAnalogCentre,
                                            slopeSteps(band.mSlopeDb, SLOPE_DB_PER_BIQUAD),
                                            band.mQuality},
                       band.mGainDb),
            Scalar{1});
    case eBandShape::NOTCH:
        return designNotch(band);
    case eBandShape::BAND_PASS:
        return designBandPass(band);
    case eBandShape::FLAT_TILT:
        return designFlatTilt(band);
    case eBandShape::ALL_PASS:
        return toBand(designAllPass(sSlopeDesign<Scalar>{band.mCentre, poles, band.mQuality}),
                      Scalar{1});
    }
    return {};
}

template sBandCascade<float> designBand(const sBandSettings<float>&, const sEqLimits<float>&,
                                        float) noexcept;
template sBandCascade<double> designBand(const sBandSettings<double>&, const sEqLimits<double>&,
                                         double) noexcept;
} // namespace NDspAtoms
