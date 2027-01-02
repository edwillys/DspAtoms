#include "DspAtoms/RingBuffer.h"

#include <algorithm>
#include <cassert>
#include <cstddef>
#include <span>

namespace NDspAtoms {
namespace {
/** Calls the function with the parts of the ring and of the block that belong together. */
template <typename Ring, typename Block, typename Function>
void forEachRun(std::span<Ring> ring, std::size_t position, std::span<Block> block,
                Function&& function) noexcept {
    assert(position < ring.size() && block.size() <= ring.size());
    const auto first = std::min(block.size(), ring.size() - position);
    function(ring.subspan(position, first), block.first(first));
    function(ring.first(block.size() - first), block.subspan(first));
}
} // namespace

template <typename Scalar, typename Input>
std::size_t writeRing(std::span<Scalar> ring, std::size_t position,
                      std::span<const Input> block) noexcept {
    forEachRun(ring, position, block,
               [](auto target, auto source) { std::ranges::copy(source, target.begin()); });
    const auto next = position + block.size();
    return next < ring.size() ? next : next - ring.size();
}

template <typename Scalar>
void readRing(std::span<const Scalar> ring, std::size_t position,
              std::span<Scalar> block) noexcept {
    forEachRun(ring, position, block,
               [](auto source, auto target) { std::ranges::copy(source, target.begin()); });
}

template <typename Scalar>
void addRing(std::span<const Scalar> ring, std::size_t position, Scalar gain,
             std::span<Scalar> block) noexcept {
    forEachRun(ring, position, block, [gain](auto source, auto sum) {
        for (std::size_t sample = 0; sample < sum.size(); ++sample)
            sum[sample] += gain * source[sample];
    });
}

template std::size_t writeRing<float, float>(std::span<float>, std::size_t,
                                             std::span<const float>) noexcept;
template std::size_t writeRing<double, double>(std::span<double>, std::size_t,
                                               std::span<const double>) noexcept;
template std::size_t writeRing<double, float>(std::span<double>, std::size_t,
                                              std::span<const float>) noexcept;
template void readRing<float>(std::span<const float>, std::size_t, std::span<float>) noexcept;
template void readRing<double>(std::span<const double>, std::size_t, std::span<double>) noexcept;
template void addRing<float>(std::span<const float>, std::size_t, float, std::span<float>) noexcept;
template void addRing<double>(std::span<const double>, std::size_t, double,
                              std::span<double>) noexcept;
} // namespace NDspAtoms
