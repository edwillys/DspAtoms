#pragma once

#include <algorithm>
#include <cassert>
#include <cstddef>
#include <span>

namespace NDspAtoms {
/** Copies a block into a ring at a position, in at most two runs. Returns the next position. */
template <typename Scalar, typename Input>
std::size_t writeRing(std::span<Scalar> ring, std::size_t position,
                      std::span<const Input> block) noexcept {
    assert(position < ring.size() && block.size() <= ring.size());
    const auto first = std::min(block.size(), ring.size() - position);
    std::ranges::copy(block.first(first), ring.begin() + static_cast<std::ptrdiff_t>(position));
    std::ranges::copy(block.subspan(first), ring.begin());
    const auto next = position + block.size();
    return next < ring.size() ? next : next - ring.size();
}

/** Copies a block out of a ring from a position, in at most two runs. */
template <typename Scalar>
void readRing(std::span<const Scalar> ring, std::size_t position,
              std::span<Scalar> block) noexcept {
    assert(position < ring.size() && block.size() <= ring.size());
    const auto first = std::min(block.size(), ring.size() - position);
    std::ranges::copy(ring.subspan(position, first), block.begin());
    std::ranges::copy(ring.first(block.size() - first),
                      block.begin() + static_cast<std::ptrdiff_t>(first));
}
} // namespace NDspAtoms
