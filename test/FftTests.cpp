#include "DspAtoms/Fft.h"

#include <algorithm>
#include <array>
#include <complex>
#include <gtest/gtest.h>
#include <numbers>
#include <span>
TEST(Fft, ComplexTransformUsesCanonicalBinsAndNormalizesInverse) {
    constexpr std::size_t FFT_SIZE = 1024;
    constexpr std::size_t SIGNAL_BIN = 73;
    constexpr double MAXIMUM_BIN_ERROR = 1e-8;
    constexpr double MAXIMUM_ROUND_TRIP_ERROR = 1e-12;
    alignas(NDspAtoms::detail::PFFFT_ALIGNMENT_BYTES) std::array<std::complex<double>, FFT_SIZE>
        samples{};
    alignas(NDspAtoms::detail::PFFFT_ALIGNMENT_BYTES) std::array<std::complex<double>, FFT_SIZE>
        work{};
    for (std::size_t sample = 0; sample < FFT_SIZE; ++sample) {
        const auto phase =
            2.0 * std::numbers::pi * SIGNAL_BIN * static_cast<double>(sample) / FFT_SIZE;
        samples[sample] = std::polar(1.0, phase);
    }
    const auto original = samples;
    NDspAtoms::CFftPlan<double> fft(FFT_SIZE);

    fft.transform(std::span{samples}, false, std::span{work});
    const auto binError =
        std::abs(samples[SIGNAL_BIN] - std::complex<double>{static_cast<double>(FFT_SIZE), 0.0});
    EXPECT_LT(binError, MAXIMUM_BIN_ERROR);

    fft.transform(std::span{samples}, true, std::span{work});
    auto maximumRoundTripError = 0.0;
    for (std::size_t sample = 0; sample < FFT_SIZE; ++sample)
        maximumRoundTripError =
            std::max(maximumRoundTripError, std::abs(samples[sample] - original[sample]));
    EXPECT_LT(maximumRoundTripError, MAXIMUM_ROUND_TRIP_ERROR);
}
