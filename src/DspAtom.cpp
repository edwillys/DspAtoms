#include "DspAtoms/DspAtom.h"

namespace NDspAtoms {
template <typename Scalar> CDspAtom<Scalar>::~CDspAtom() = default;

template class CDspAtom<float>;
template class CDspAtom<double>;
} // namespace NDspAtoms
