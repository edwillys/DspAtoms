#include "DspAtoms/Fft.h"

#include <cassert>
#include <limits>
#include <new>
#include <stdexcept>

namespace NDspAtoms::detail {
PFFFT_Setup* sPffftApi<float>::createSetup(int size, pffft_transform_t type) noexcept {
    return pffft_new_setup(size, type);
}

void sPffftApi<float>::destroySetup(tSetup* setup) noexcept {
    pffft_destroy_setup(setup);
}

bool sPffftApi<float>::isValidSize(int size, pffft_transform_t type) noexcept {
    return pffft_is_valid_size(size, type) != 0;
}

void sPffftApi<float>::transform(const tSetup* setup, const float* input, float* output,
                                 float* work, bool inverse) noexcept {
    pffft_transform_ordered(setup, input, output, work, inverse ? PFFFT_BACKWARD : PFFFT_FORWARD);
}

PFFFTD_Setup* sPffftApi<double>::createSetup(int size, pffft_transform_t type) noexcept {
    return pffftd_new_setup(size, type);
}

void sPffftApi<double>::destroySetup(tSetup* setup) noexcept {
    pffftd_destroy_setup(setup);
}

bool sPffftApi<double>::isValidSize(int size, pffft_transform_t type) noexcept {
    return pffftd_is_valid_size(size, type) != 0;
}

void sPffftApi<double>::transform(const tSetup* setup, const double* input, double* output,
                                  double* work, bool inverse) noexcept {
    pffftd_transform_ordered(setup, input, output, work, inverse ? PFFFT_BACKWARD : PFFFT_FORWARD);
}
} // namespace NDspAtoms::detail

namespace NDspAtoms {
template <typename Scalar>
CFftPlan<Scalar>::CFftPlan(std::size_t size, pffft_transform_t type)
    : mSetup(createSetup(size, type), &tApi::destroySetup), mSize(size) {}

template <typename Scalar>
void CFftPlan<Scalar>::transform(std::span<std::complex<Scalar>> values, bool inverse,
                                 std::span<std::complex<Scalar>> work) const noexcept {
    assert(values.size() == mSize);
    assert(work.size() >= mSize);
    const auto* input = reinterpret_cast<const Scalar*>(values.data());
    auto* output = reinterpret_cast<Scalar*>(values.data());
    auto* scratch = reinterpret_cast<Scalar*>(work.data());
    tApi::transform(mSetup.get(), input, output, scratch, inverse);
    if (inverse) {
        const auto scale = Scalar{1} / static_cast<Scalar>(mSize);
        for (auto& value : values)
            value *= scale;
    }
}

template <typename Scalar>
void CFftPlan<Scalar>::transformReal(std::span<std::complex<Scalar>> values, bool inverse,
                                     std::span<Scalar> work) const noexcept {
    assert(values.size() >= mSize / 2 + 1);
    assert(work.size() >= mSize);
    auto* data = reinterpret_cast<Scalar*>(values.data());
    if (inverse)
        data[1] = values[mSize / 2].real();
    tApi::transform(mSetup.get(), data, data, work.data(), inverse);
    if (inverse) {
        const auto scale = Scalar{1} / static_cast<Scalar>(mSize);
        for (auto& sample : std::span{data, mSize})
            sample *= scale;
    } else {
        values[mSize / 2] = {data[1], Scalar{0}};
        data[1] = Scalar{0};
    }
}

template <typename Scalar>
auto CFftPlan<Scalar>::createSetup(std::size_t size, pffft_transform_t type) -> tSetup* {
    if (size > static_cast<std::size_t>(std::numeric_limits<int>::max()) ||
        !tApi::isValidSize(static_cast<int>(size), type))
        throw std::invalid_argument("Unsupported PFFFT transform size");
    auto* setup = tApi::createSetup(static_cast<int>(size), type);
    if (setup == nullptr)
        throw std::bad_alloc{};
    return setup;
}

template class CFftPlan<float>;
template class CFftPlan<double>;
} // namespace NDspAtoms
