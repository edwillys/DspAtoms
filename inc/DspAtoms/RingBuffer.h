#pragma once

#include <cstddef>
#include <span>

// A block is not longer than the ring. It wraps at the end of the ring, so it is at most two runs.
namespace NDspAtoms {
/** Copies a block into a ring at a position. Returns the next position. */
template <typename Scalar, typename Input>
std::size_t writeRing(std::span<Scalar> ring, std::size_t position,
                      std::span<const Input> block) noexcept;

/** Copies a block out of a ring from a position. */
template <typename Scalar>
void readRing(std::span<const Scalar> ring, std::size_t position, std::span<Scalar> block) noexcept;

/** Adds samples of a ring from a position, times a gain, to a block. */
template <typename Scalar>
void addRing(std::span<const Scalar> ring, std::size_t position, Scalar gain,
             std::span<Scalar> block) noexcept;

extern template std::size_t writeRing<float, float>(std::span<float>, std::size_t,
                                                    std::span<const float>) noexcept;
extern template std::size_t writeRing<double, double>(std::span<double>, std::size_t,
                                                      std::span<const double>) noexcept;
extern template std::size_t writeRing<double, float>(std::span<double>, std::size_t,
                                                     std::span<const float>) noexcept;
extern template void readRing<float>(std::span<const float>, std::size_t,
                                     std::span<float>) noexcept;
extern template void readRing<double>(std::span<const double>, std::size_t,
                                      std::span<double>) noexcept;
extern template void addRing<float>(std::span<const float>, std::size_t, float,
                                    std::span<float>) noexcept;
extern template void addRing<double>(std::span<const double>, std::size_t, double,
                                     std::span<double>) noexcept;
} // namespace NDspAtoms
