#pragma once

#include "DspAtoms/filter/AtomEq.h"

namespace NDspAtoms {
/** Sections of a used band. A cut with a slope of zero has none. */
template <typename Scalar>
sBandCascade<Scalar> designBand(const sBandSettings<Scalar>& settings,
                                const sEqLimits<Scalar>& limits, Scalar sampleRateHz) noexcept;

extern template sBandCascade<float> designBand(const sBandSettings<float>&, const sEqLimits<float>&,
                                               float) noexcept;
extern template sBandCascade<double> designBand(const sBandSettings<double>&,
                                                const sEqLimits<double>&, double) noexcept;
} // namespace NDspAtoms
