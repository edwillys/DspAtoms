#pragma once

#include "DspAtoms/PartitionedConvolver.h"
#include "DspAtoms/SpectralDynamics.h"
#include "DspAtoms/filter/LinearPhaseKernel.h"

#include <array>
#include <complex>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <optional>
#include <span>
#include <vector>

namespace NDspAtoms {
/**
 * EQ bands as one symmetric FIR filter. A worker thread builds the filters; the atom fades
 * between them. Band gains and spectral dynamics can change the filter while it runs.
 *
 * The channels form groups: pairs, whose sides a band placement can pick, and single channels.
 * Each group has its own choice of bands, and all of them change filters at the same moment.
 */
template <typename Scalar> class CAtomLinearPhaseEq : public CDspAtom<Scalar> {
  public:
    using typename CDspAtom<Scalar>::tChannels;

    // One size, 1 or 2, for each group of consecutive channels.
    CAtomLinearPhaseEq(std::uint32_t bandCount, const sEqLimits<Scalar>& limits,
                       const sLinearPhaseConfig& config,
                       std::span<const std::uint32_t> groupSizes = ONE_PAIR);

    struct sInputChannels {
        tChannels mMain;
        tChannels mSidechain;
    };

    // Drops all filters, so no build can run meanwhile. The output is silent until the first
    // filter is ready.
    void prepare(Scalar sampleRateHz) override;
    void process(tChannels channels, std::uint32_t sampleCount) noexcept override;
    void process(sInputChannels channels, std::uint32_t sampleCount) noexcept;
    void reset() noexcept;

    // Audio thread: asks for a filter, and takes over the newest one that is finished. Every group
    // has its own bands.
    void requestKernel(std::span<const sBandSettings<Scalar>> bands,
                       std::span<const tBandMask> groupBands, std::uint32_t resolutionIndex,
                       std::uint32_t reservedLatencySamples = 0) noexcept;
    // Returns whether there is a filter to run.
    bool activateReadyKernel() noexcept;
    // Stops the current filter and forgets everything that was requested.
    void invalidateKernel() noexcept;
    // Worker thread, one at a time. Allocates. Returns whether there was a request to build.
    bool buildRequestedKernel();

    // Sizes the detector for this atom. Allocates, so prepare it before attaching it.
    void prepareSpectralDynamics(CSpectralDynamics<Scalar>& dynamics) const;
    // The caller owns the detector and keeps it alive while it is attached.
    void attachSpectralDynamics(CSpectralDynamics<Scalar>& dynamics) noexcept;
    void setBandGainOffsets(std::span<const Scalar> offsetsDb) noexcept;

    // These follow the active filter.
    std::uint32_t latencySamples() const noexcept;
    std::uint32_t resolutionIndex() const noexcept;

  private:
    static constexpr std::array ONE_PAIR{CHANNEL_COUNT};
    static constexpr std::size_t DYNAMIC_KERNEL_COUNT = 2;

    enum eDetectorSource : std::uint8_t { MAIN_INPUT, SIDE_CHAIN, DETECTOR_SOURCE_COUNT };

    template <typename Value> using tChannelBuffers = std::vector<std::vector<Value>>;

    /** Consecutive channels that share a filter. */
    struct sGroup {
        std::size_t mFirst{};
        std::size_t mCount{};
    };

    /** One bit for each filter of a kernel. */
    using tFilterMask = std::uint64_t;
    static constexpr tFilterMask ALL_FILTERS = ~tFilterMask{0};

    /** A kernel in use, and which of its filters have a copy that follows the dynamics. */
    struct sRunningKernel {
        std::size_t mIndex{};
        std::size_t mDynamicPaths{};
        tFilterMask mDynamicFilters{};
    };

    struct sStorage {
        sStorage(std::uint32_t bandCount, const sEqLimits<Scalar>& limits,
                 const sLinearPhaseConfig& config, std::span<const sGroup> groups,
                 std::uint32_t rateScale);

        CPartitionedConvolver<Scalar> mConvolver;
        std::vector<CLinearPhaseKernelDesigner<Scalar>> mDesigners;
        // For each filter.
        std::array<std::vector<tKernelPaths<Scalar>>, DYNAMIC_KERNEL_COUNT> mDynamicKernels;
        tPathMagnitudes<Scalar> mDynamicMagnitudes;
        std::vector<Scalar> mDynamicGains;
        std::vector<sResponsePoint<Scalar>> mResponsePoints;
        CFftPlan<Scalar> mDetectorPlan;
        tFftBuffer<Scalar> mDetectorWork;
        tFftBuffer<Scalar> mDetectorScratch;
        std::vector<Scalar> mDetectorWindow;
        std::vector<Scalar> mDetectorGains;
        std::array<tChannelBuffers<Scalar>, DETECTOR_SOURCE_COUNT> mDetectorHistory;
        std::size_t mDetectorHistoryEnd{};
        std::array<tChannelBuffers<std::complex<Scalar>>, DETECTOR_SOURCE_COUNT> mDetectorSpectrum;
        // What each band hears of those.
        std::vector<std::vector<sDetectorSpectrum<Scalar>>> mHeardSpectra;
        std::vector<typename CSpectralDynamics<Scalar>::tInput> mBandInputs;
        std::array<tChannelBuffers<Scalar>, DETECTOR_SOURCE_COUNT> mInput;
        tChannelBuffers<Scalar> mOutput;
        tChannelBuffers<Scalar> mAlternateOutput;
        CAtomEq<Scalar> mAdjustedResponse;
    };

    struct sRun {
        std::uint32_t mOffset{};
        std::uint32_t mLength{};
    };

    std::size_t centreSamples() const noexcept;
    void exchangeRun(const sInputChannels& channels, sRun run) noexcept;
    void writeOutputRun(std::span<Scalar> output, std::size_t channel) const noexcept;
    void finishFadeRun(std::uint32_t length) noexcept;
    void prepareDetectorSpectrum(eDetectorSource source, std::size_t channel) noexcept;
    void prepareDetectorSpectra(eDetectorSource source, std::size_t channelCount) noexcept;
    // A band hears exactly what it changes, also in a side chain with the same channels. It hears
    // all of any other side chain.
    void hearSource(std::uint32_t slot, eDetectorSource source, std::size_t channelCount,
                    bool sameChannels) noexcept;
    void hearGroup(eBandPlacement placement, eDetectorSource source, sGroup group,
                   std::vector<sDetectorSpectrum<Scalar>>& heard) const noexcept;
    // Returns whether spectral dynamics can change the filter.
    bool detectSpectralDynamics(std::size_t channelCount,
                                std::size_t sidechainChannelCount) noexcept;
    void expandDetectorGains(std::size_t bins) noexcept;
    void updateDynamicKernel(sRunningKernel& running, bool spectral) noexcept;
    bool updateDynamicFilter(const sLinearPhaseKernel<Scalar>& kernel,
                             const sGroupFilter<Scalar>& filter, tKernelPaths<Scalar>& paths,
                             bool spectral) noexcept;
    bool hasOrdinaryGain(const sLinearPhaseKernel<Scalar>& kernel,
                         const sGroupFilter<Scalar>& filter) const noexcept;
    void writeOrdinaryMagnitudes(const sLinearPhaseKernel<Scalar>& kernel,
                                 const sGroupFilter<Scalar>& filter, std::size_t bins) noexcept;
    void writeSharedMagnitudes(const sLinearPhaseKernel<Scalar>& kernel,
                               const sGroupFilter<Scalar>& filter,
                               std::span<Scalar> magnitudes) noexcept;
    void setAdjustedBand(const sLinearPhaseKernel<Scalar>& kernel, std::uint32_t slot) noexcept;
    bool applySpectralGains(const sGroupFilter<Scalar>& filter, std::size_t bins) noexcept;
    // Runs the groups that use one of these filters.
    void processOutput(const sRunningKernel& running, tFilterMask filters, std::size_t channelCount,
                       tChannelBuffers<Scalar>& output) noexcept;
    void advanceDetectorHistory() noexcept;
    void processHop(std::size_t channelCount, std::size_t sidechainChannelCount) noexcept;
    void blendDynamicOutput(tFilterMask filters, std::size_t channelCount) noexcept;
    void setLatency(std::uint32_t resolutionIndex, std::uint32_t reservedLatencySamples) noexcept;

    static constexpr auto DEFAULT_SAMPLE_RATE_HZ = Scalar{48000};
    std::uint32_t mBandCount;
    sEqLimits<Scalar> mLimits;
    sLinearPhaseConfig mConfig;
    std::vector<sGroup> mGroups;
    CSpectralDynamics<Scalar>* mSpectralDynamics{};
    std::unique_ptr<sStorage> mStorage;
    CLinearPhaseKernelExchange<Scalar> mKernels;
    std::vector<Scalar> mBandGainOffsetsDb;
    Scalar mSampleRateHz = DEFAULT_SAMPLE_RATE_HZ;
    std::uint32_t mRateScale = 1;
    std::uint32_t mResolutionIndex{};
    std::uint32_t mReservedLatencySamples{};
    std::size_t mFilterSamples{};
    std::size_t mHopSamples{};
    std::size_t mInputCount{};
    std::optional<sRunningKernel> mActive;
    // The next filter waits for a block to start, then fades in during that block.
    std::optional<sRunningKernel> mNext;
    std::uint32_t mKernelFadeSamples{};
    std::uint32_t mKernelFadeRemaining{};
    // A finished fade leaves the rest of its block in the alternate output.
    bool mUseAlternateOutput{};
};

extern template class CAtomLinearPhaseEq<float>;
extern template class CAtomLinearPhaseEq<double>;
} // namespace NDspAtoms
