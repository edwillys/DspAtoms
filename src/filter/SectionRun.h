#pragma once

#include <array>
#include <cstddef>
#include <cstdint>

namespace NDspAtoms {
template <std::size_t Lanes, typename Scalar> using tLaneBlocks = std::array<Scalar*, Lanes>;

/** Collects one member of each lane's state. */
template <std::size_t Lanes, typename State, typename Member>
auto selectFromLanes(const std::array<State*, Lanes>& states, Member member) noexcept {
    std::array<decltype(member(*states[0])), Lanes> result;
    for (std::size_t lane = 0; lane < Lanes; ++lane)
        result[lane] = member(*states[lane]);
    return result;
}

/** Local state of several sections, with the lanes of a section next to each other. */
template <std::size_t Sections, std::size_t Lanes, typename Scalar>
using tLaneStates = std::array<std::array<Scalar, Lanes>, Sections>;

template <std::size_t Lanes, typename Scalar, typename Coefficients>
void processLanes(const Coefficients& filter, std::array<Scalar, Lanes>& first,
                  // NOLINTNEXTLINE(bugprone-easily-swappable-parameters) - State, then signal.
                  std::array<Scalar, Lanes>& second, std::array<Scalar, Lanes>& signal) noexcept {
    for (std::size_t lane = 0; lane < Lanes; ++lane) {
        const auto oldFirst = first[lane];
        const auto oldSecond = second[lane];
        const auto difference = signal[lane] - oldSecond;
        const auto bandPass = filter.mFirst * oldFirst + filter.mSecond * difference;
        const auto lowPass = oldSecond + filter.mSecond * oldFirst + filter.mThird * difference;
        first[lane] = Scalar{2} * bandPass - oldFirst;
        second[lane] = Scalar{2} * lowPass - oldSecond;
        signal[lane] = filter.mDirectMix * signal[lane] + filter.mBandMix * bandPass +
                       filter.mLowMix * lowPass;
    }
}

template <std::size_t Lanes, typename Scalar, typename State>
void storeLanes(const std::array<Scalar, Lanes>& first, const std::array<Scalar, Lanes>& second,
                const std::array<State*, Lanes>& states) noexcept {
    for (std::size_t lane = 0; lane < Lanes; ++lane) {
        states[lane]->mFirst = first[lane];
        states[lane]->mSecond = second[lane];
    }
}

/**
 * Runs settled filter sections over a block. Several sections and both channels share one loop,
 * with their states in registers: each section waits for its own last result, so running them
 * together fills the time that a single one would spend waiting. The inner loops have fixed sizes,
 * which lets the compiler use vector instructions.
 */
template <std::size_t Sections, std::size_t Lanes, typename Scalar, typename Coefficients,
          typename State>
void runStateVariableSections(const tLaneBlocks<Lanes, Scalar>& blocks, std::uint32_t sampleCount,
                              const Coefficients* const* filters,
                              const std::array<State*, Lanes>* states) noexcept {
    std::array<Coefficients, Sections> local;
    tLaneStates<Sections, Lanes, Scalar> first, second;
    for (std::size_t section = 0; section < Sections; ++section) {
        local[section] = *filters[section];
        first[section] =
            selectFromLanes(states[section], [](const State& state) { return state.mFirst; });
        second[section] =
            selectFromLanes(states[section], [](const State& state) { return state.mSecond; });
    }
    for (std::uint32_t sample = 0; sample < sampleCount; ++sample) {
        std::array<Scalar, Lanes> signal;
        for (std::size_t lane = 0; lane < Lanes; ++lane)
            signal[lane] = blocks[lane][sample];
        for (std::size_t section = 0; section < Sections; ++section)
            processLanes(local[section], first[section], second[section], signal);
        for (std::size_t lane = 0; lane < Lanes; ++lane)
            blocks[lane][sample] = signal[lane];
    }
    for (std::size_t section = 0; section < Sections; ++section)
        storeLanes(first[section], second[section], states[section]);
}

/** Collects consecutive state-variable sections so that they run together, in their order. */
template <std::size_t Lanes, typename Scalar, typename Coefficients, typename State>
class CSectionQueue final {
  public:
    CSectionQueue(const tLaneBlocks<Lanes, Scalar>& blocks, std::uint32_t sampleCount) noexcept
        : mBlocks(blocks), mSampleCount(sampleCount) {}

    void add(const Coefficients& filter, const std::array<State*, Lanes>& states) noexcept {
        mFilters[mCount] = &filter;
        mStates[mCount] = states;
        if (++mCount == CAPACITY)
            flush();
    }

    void flush() noexcept {
        switch (mCount) {
        case 1:
            run<1>();
            break;
        case 2:
            run<2>();
            break;
        case CAPACITY - 1:
            run<CAPACITY - 1>();
            break;
        case CAPACITY:
            run<CAPACITY>();
            break;
        default:
            break;
        }
        mCount = 0;
    }

  private:
    // More sections would not fit into the registers.
    static constexpr std::size_t CAPACITY = 4;

    template <std::size_t Sections> void run() noexcept {
        runStateVariableSections<Sections, Lanes>(mBlocks, mSampleCount, mFilters.data(),
                                                  mStates.data());
    }

    tLaneBlocks<Lanes, Scalar> mBlocks;
    std::uint32_t mSampleCount;
    std::size_t mCount{};
    std::array<const Coefficients*, CAPACITY> mFilters{};
    std::array<std::array<State*, Lanes>, CAPACITY> mStates{};
};
} // namespace NDspAtoms
