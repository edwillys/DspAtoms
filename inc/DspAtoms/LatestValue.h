#pragma once

#include <array>
#include <atomic>
#include <cstddef>
#include <cstdint>

namespace NDspAtoms {
/**
 * Hands the newest value from one writer thread to one reader thread. Neither side waits or
 * allocates. A value that the reader did not take in time is replaced by the next one.
 */
template <typename Value> class CLatestValue final {
  public:
    explicit CLatestValue(const Value& initial = {}) : mValues{initial, initial, initial} {}

    // Holds an older value. Set all of it, then publish it.
    Value& writable() noexcept {
        return mValues[mWritten];
    }

    void publish() noexcept {
        mWritten = mShared.exchange(static_cast<std::uint8_t>(mWritten | FRESH),
                                    std::memory_order_acq_rel) &
                   INDEX_MASK;
    }

    // Stays valid until the next call. Null when nothing new was published.
    const Value* take() noexcept {
        if ((mShared.load(std::memory_order_acquire) & FRESH) == 0)
            return nullptr;
        mRead = mShared.exchange(mRead, std::memory_order_acq_rel) & INDEX_MASK;
        return &mValues[mRead];
    }

  private:
    // One value for the writer, one for the reader, and one in between.
    static constexpr std::size_t VALUE_COUNT = 3;
    static constexpr std::uint8_t INDEX_MASK = 3;
    static constexpr std::uint8_t FRESH = 4;

    std::array<Value, VALUE_COUNT> mValues;
    std::atomic<std::uint8_t> mShared{2};
    std::uint8_t mWritten{0};
    std::uint8_t mRead{1};
};
} // namespace NDspAtoms
