#include "DspAtoms/LatestValue.h"

#include <cstdint>
#include <gtest/gtest.h>
#include <thread>

TEST(LatestValue, ReaderGetsOnlyTheNewestValueAndOnlyOnce) {
    NDspAtoms::CLatestValue<int> value;
    EXPECT_EQ(value.take(), nullptr);
    for (const auto next : {1, 2, 3}) {
        value.writable() = next;
        value.publish();
    }
    const auto* newest = value.take();
    ASSERT_NE(newest, nullptr);
    EXPECT_EQ(*newest, 3);
    EXPECT_EQ(value.take(), nullptr);
    EXPECT_EQ(*newest, 3) << "stays valid until the next value";
}

TEST(LatestValue, ConcurrentReaderNeverSeesAHalfWrittenOrOlderValue) {
    constexpr std::uint32_t VALUE_COUNT = 200000;
    struct sPair {
        std::uint32_t mFirst{};
        std::uint32_t mSecond{};
    };
    NDspAtoms::CLatestValue<sPair> value;
    std::thread writer([&] {
        for (std::uint32_t next = 1; next <= VALUE_COUNT; ++next) {
            value.writable() = {next, next};
            value.publish();
        }
    });
    std::uint32_t previous{};
    auto consistent = true;
    while (previous != VALUE_COUNT) {
        const auto* pair = value.take();
        if (pair == nullptr)
            continue;
        consistent = consistent && pair->mFirst == pair->mSecond && pair->mFirst > previous;
        previous = pair->mFirst;
    }
    writer.join();
    EXPECT_TRUE(consistent);
}
