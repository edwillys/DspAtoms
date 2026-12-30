#pragma once

#include "DspAtoms/LatestValue.h"
#include "DspAtoms/PartitionedConvolver.h"
#include "DspAtoms/filter/AtomEq.h"

#include <array>
#include <atomic>
#include <complex>
#include <cstddef>
#include <cstdint>
#include <optional>
#include <span>
#include <vector>

namespace NDspAtoms {
/** Filter lengths and timing. All sample counts are for the base rate and grow with the rate. */
struct sLinearPhaseConfig {
    static constexpr std::uint32_t DEFAULT_HOP_SAMPLES = 1024;
    static constexpr std::uint32_t DEFAULT_DETECTOR_FFT_SIZE = 4096;
    static constexpr std::uint32_t DEFAULT_DETECTOR_WINDOW_SAMPLES = 2560;
    static constexpr double DEFAULT_MAXIMUM_UNSCALED_RATE_HZ = 72000.0;
    static constexpr std::uint32_t DEFAULT_MAXIMUM_RATE_SCALE = 4;

    // Shortest first; each is a multiple of the hop. The values must outlive the atom.
    std::span<const std::uint32_t> mFilterSizes;
    std::uint32_t mHopSamples = DEFAULT_HOP_SAMPLES;
    // The first sizes can follow dynamics, which redesign the filter at every hop.
    std::uint32_t mDynamicSizeCount = 1;
    // No longer than the shortest filter. The window is the same for every size, so spectral
    // bands react alike.
    std::uint32_t mDetectorFftSize = DEFAULT_DETECTOR_FFT_SIZE;
    std::uint32_t mDetectorWindowSamples = DEFAULT_DETECTOR_WINDOW_SAMPLES;
    // Above this rate the filters grow, which keeps their resolution in hertz about equal.
    double mMaximumUnscaledRateHz = DEFAULT_MAXIMUM_UNSCALED_RATE_HZ;
    std::uint32_t mMaximumRateScale = DEFAULT_MAXIMUM_RATE_SCALE;

    std::uint32_t rateScale(double sampleRateHz) const noexcept;
    std::size_t filterSize(std::uint32_t resolutionIndex, std::uint32_t rateScale) const noexcept;
    std::uint32_t latencySamples(std::uint32_t resolutionIndex, double sampleRateHz) const noexcept;
    std::uint32_t maximumResolution() const noexcept;
};

enum eKernelPath : std::uint8_t {
    LEFT_LEFT,
    RIGHT_RIGHT,
    LEFT_RIGHT,
    RIGHT_LEFT,
    MONO,
    PATH_COUNT
};
enum class eKernelLayout : std::uint8_t { SHARED, DIAGONAL, MATRIX };

template <typename Scalar>
eKernelLayout kernelLayout(std::span<const sBandSettings<Scalar>> bands) noexcept;
std::size_t kernelPathCount(eKernelLayout layout) noexcept;
eKernelPath directKernelPath(eKernelLayout layout, std::size_t channel, bool stereo) noexcept;
// Number of frequency bins that the blocks of one filter hold together.
std::size_t kernelBins(std::size_t filterSamples, std::size_t hopSamples) noexcept;

/** Slots of the used bands in processing order: left, right and stereo before mid and side. */
template <typename Scalar>
std::vector<std::uint32_t> activeBandSlots(std::span<const sBandSettings<Scalar>> bands);

/** One bit for each band. */
using tBandMask = std::uint64_t;
inline constexpr std::uint32_t MAX_MASKED_BANDS = 64;
inline constexpr tBandMask ALL_BANDS = ~tBandMask{0};
constexpr tBandMask bandMaskBit(std::uint32_t slot) noexcept {
    return tBandMask{1} << slot;
}

/** Magnitude of each signal path on the filter's own frequency grid. */
template <typename Scalar> using tPathMagnitudes = std::array<std::vector<Scalar>, PATH_COUNT>;
template <typename Scalar>
using tKernelPaths = std::array<std::vector<std::complex<Scalar>>, PATH_COUNT>;

template <typename Scalar>
void writeRoutedMagnitudes(tPathMagnitudes<Scalar>& destination, std::size_t bin,
                           const CAtomEq<Scalar>& response, sResponsePoint<Scalar> point,
                           std::span<const std::uint32_t> slots) noexcept;
/** Applies one gain for each bin, to the part of the sound that the placement selects. */
template <typename Scalar>
void applyPlacedGains(tPathMagnitudes<Scalar>& magnitudes, eKernelLayout layout,
                      eBandPlacement placement, std::span<const Scalar> gains) noexcept;

/** Turns magnitudes into windowed, partitioned FIR kernels. It allocates only when created. */
template <typename Scalar> class CLinearPhaseKernelDesigner final {
  public:
    CLinearPhaseKernelDesigner(std::size_t filterSize, std::size_t hopSize);
    // The half window holds one value for each distance from the filter's centre tap.
    void design(std::span<const Scalar> magnitudes, std::span<const Scalar> halfWindow,
                std::span<std::complex<Scalar>> kernel) noexcept;

  private:
    CFftPlan<Scalar> mPlan;
    CKernelPartitioner<Scalar> mPartitioner;
    tFftBuffer<Scalar> mWork;
    tFftBuffer<Scalar> mScratch;
    std::vector<Scalar> mTaps;
};

template <typename Scalar> std::vector<Scalar> makeHalfHannWindow(std::size_t length);

/** What a filter is made from. */
template <typename Scalar> struct sKernelRequest {
    std::vector<sBandSettings<Scalar>> mBands;
    // The bands that each channel group passes through.
    std::vector<tBandMask> mGroupBands;
    std::uint32_t mResolutionIndex{};
    // Latency that another stage adds. The filter becomes shorter to make room for it.
    std::uint32_t mReservedLatencySamples{};
    std::uint64_t mGeneration{};
};

/** The filter of all channel groups that share the same bands. */
template <typename Scalar> struct sGroupFilter {
    tBandMask mBands{};
    tKernelPaths<Scalar> mPaths;
    // The dynamics scale these; they stay empty when the resolution does not support that.
    tPathMagnitudes<Scalar> mMagnitudes;
    std::vector<std::uint32_t> mActiveSlots;
    // The same slots, by placement.
    std::array<std::vector<std::uint32_t>, PLACEMENT_COUNT> mPlacedSlots;
    eKernelLayout mLayout = eKernelLayout::SHARED;
};

/** Finished filters for every channel, with everything that dynamics need to change them. */
template <typename Scalar> struct sLinearPhaseKernel {
    sKernelRequest<Scalar> mRequest;
    std::vector<sGroupFilter<Scalar>> mFilters;
    // The filter that each channel group uses.
    std::vector<std::size_t> mGroupFilters;
    // Magnitude of each band with a gain, for filters whose bands are all stereo.
    std::vector<std::vector<Scalar>> mBandMagnitudes;
    std::vector<Scalar> mHalfWindow;
};

/**
 * Carries filter requests from the audio thread to a worker, and finished filters back. The audio
 * thread never waits. The worker always builds the newest request, and each finished filter can be
 * used, so the sound follows automation even when a build takes longer than the next change.
 */
template <typename Scalar> class CLinearPhaseKernelExchange final {
  public:
    CLinearPhaseKernelExchange(std::uint32_t bandCount, std::size_t groupCount,
                               const sEqLimits<Scalar>& limits, const sLinearPhaseConfig& config);
    // Drops all filters. No request or build can run meanwhile.
    void prepare(Scalar sampleRateHz) noexcept;

    // Audio thread. A new resolution or reserved latency replaces filters that are not in use yet.
    void request(std::span<const sBandSettings<Scalar>> bands,
                 std::span<const tBandMask> groupBands, std::uint32_t resolutionIndex,
                 std::uint32_t reservedLatencySamples) noexcept;
    // Nothing that was requested so far can come into use any more.
    void invalidate() noexcept;
    std::optional<std::size_t> takeNewest() noexcept;
    void release(std::size_t index) noexcept;
    const sLinearPhaseKernel<Scalar>& kernel(std::size_t index) const noexcept;

    // Worker thread, one at a time. Allocates. Returns whether there was a request to build.
    bool buildRequested();

  private:
    enum class eState : std::uint8_t { FREE, BUILDING, READY, IN_USE };
    struct sBuffer {
        sLinearPhaseKernel<Scalar> mKernel;
        std::atomic<eState> mState{eState::FREE};
    };
    // Two can be in use while the sound fades between them, which leaves one to build.
    static constexpr std::size_t BUFFER_COUNT = 3;

    static bool changeState(sBuffer& buffer, eState from, eState to) noexcept;
    sBuffer& claimBuffer() noexcept;
    void build(sLinearPhaseKernel<Scalar>& kernel) const;
    static void groupFilters(sLinearPhaseKernel<Scalar>& kernel);

    sEqLimits<Scalar> mLimits;
    sLinearPhaseConfig mConfig;
    static constexpr auto DEFAULT_SAMPLE_RATE_HZ = Scalar{48000};
    Scalar mSampleRateHz = DEFAULT_SAMPLE_RATE_HZ;
    std::array<sBuffer, BUFFER_COUNT> mBuffers;
    CLatestValue<sKernelRequest<Scalar>> mRequests;
    std::uint64_t mGeneration{};
    std::uint64_t mOldestUsableGeneration{};
    std::uint32_t mResolutionIndex{};
    std::uint32_t mReservedLatencySamples{};
};

extern template class CLinearPhaseKernelDesigner<float>;
extern template class CLinearPhaseKernelDesigner<double>;
extern template class CLinearPhaseKernelExchange<float>;
extern template class CLinearPhaseKernelExchange<double>;
} // namespace NDspAtoms
