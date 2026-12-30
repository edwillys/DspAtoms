#pragma once

#include <cstdint>
#include <span>

namespace NDspAtoms {
template <typename Scalar> class CDspAtom {
  public:
    using tChannels = std::span<Scalar* const>;

    virtual ~CDspAtom();
    // Can allocate, so call it outside the audio callback.
    virtual void prepare(Scalar sampleRateHz) = 0;
    virtual void process(tChannels channels, std::uint32_t sampleCount) noexcept = 0;
};

extern template class CDspAtom<float>;
extern template class CDspAtom<double>;
} // namespace NDspAtoms
