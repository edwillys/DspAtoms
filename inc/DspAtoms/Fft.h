#pragma once

#include <pffft/pffft.h>
#include <pffft/pffft_double.h>

#include <complex>
#include <cstddef>
#include <memory>
#include <new>
#include <span>
#include <vector>

namespace NDspAtoms::detail {
inline constexpr std::size_t PFFFT_ALIGNMENT_BYTES = 32;

template <typename Scalar> struct sPffftApi;

template <> struct sPffftApi<float> {
    using tSetup = PFFFT_Setup;

    static tSetup* createSetup(int size, pffft_transform_t type) noexcept;
    static void destroySetup(tSetup* setup) noexcept;
    static bool isValidSize(int size, pffft_transform_t type) noexcept;
    static void transform(const tSetup* setup, const float* input, float* output, float* work,
                          bool inverse) noexcept;
};

template <> struct sPffftApi<double> {
    using tSetup = PFFFTD_Setup;

    static tSetup* createSetup(int size, pffft_transform_t type) noexcept;
    static void destroySetup(tSetup* setup) noexcept;
    static bool isValidSize(int size, pffft_transform_t type) noexcept;
    static void transform(const tSetup* setup, const double* input, double* output, double* work,
                          bool inverse) noexcept;
};
} // namespace NDspAtoms::detail

namespace NDspAtoms {
/** Gives vectors the alignment that CFftPlan needs. */
template <typename Value> struct sFftAllocator {
    using value_type = Value;
    static constexpr std::align_val_t ALIGNMENT{detail::PFFFT_ALIGNMENT_BYTES};

    sFftAllocator() = default;
    template <typename Other> sFftAllocator(const sFftAllocator<Other>&) noexcept {}
    Value* allocate(std::size_t count) {
        return static_cast<Value*>(::operator new(count * sizeof(Value), ALIGNMENT));
    }
    void deallocate(Value* values, std::size_t) noexcept {
        ::operator delete(values, ALIGNMENT);
    }
    bool operator==(const sFftAllocator&) const noexcept = default;
};

template <typename Scalar>
using tFftBuffer = std::vector<std::complex<Scalar>, sFftAllocator<std::complex<Scalar>>>;

template <typename Scalar> class CFftPlan final {
    using tApi = detail::sPffftApi<Scalar>;
    using tSetup = typename tApi::tSetup;
    using tSetupDeleter = void (*)(tSetup*);

  public:
    explicit CFftPlan(std::size_t size, pffft_transform_t type = PFFFT_COMPLEX);

    void transform(std::span<std::complex<Scalar>> values, bool inverse,
                   std::span<std::complex<Scalar>> work) const noexcept;
    // The same aligned buffer holds N real samples or N/2+1 canonical complex bins.
    void transformReal(std::span<std::complex<Scalar>> values, bool inverse,
                       std::span<Scalar> work) const noexcept;

  private:
    static tSetup* createSetup(std::size_t size, pffft_transform_t type);

    std::unique_ptr<tSetup, tSetupDeleter> mSetup;
    std::size_t mSize{};
};

extern template class CFftPlan<float>;
extern template class CFftPlan<double>;
} // namespace NDspAtoms
