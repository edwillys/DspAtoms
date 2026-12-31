#include "DspAtoms/filter/AtomLinearPhaseEq.h"

#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cmath>
#include <future>
#include <gtest/gtest.h>
#include <memory>
#include <numbers>
#include <numeric>
#include <span>
#include <thread>
#include <vector>

namespace {
constexpr std::uint32_t BAND_COUNT = 4;
constexpr std::array FILTER_SIZES{4096u, 8192u, 16384u, 32768u, 131072u};
constexpr NDspAtoms::sLinearPhaseConfig CONFIG{.mFilterSizes = FILTER_SIZES,
                                               .mDynamicSizeCount = 3};

constexpr std::array GROUP_BANDS{NDspAtoms::ALL_BANDS};

using tBand = NDspAtoms::sBandSettings<double>;
using tBands = std::array<tBand, BAND_COUNT>;

class CTestAtom final : public NDspAtoms::CAtomLinearPhaseEq<double> {
  public:
    CTestAtom() : CAtomLinearPhaseEq(BAND_COUNT, {}, CONFIG) {}

    // Does the work of both threads. The filter runs from the next block on.
    void setKernel(const tBands& bands, std::uint32_t resolutionIndex,
                   std::uint32_t reservedLatencySamples = 0) {
        requestKernel(bands, GROUP_BANDS, resolutionIndex, reservedLatencySamples);
        ASSERT_TRUE(buildRequestedKernel());
        ASSERT_TRUE(activateReadyKernel());
    }
};

tBand makeBell(double frequencyHz, double gainDb, double quality = 1.0) {
    return {frequencyHz, gainDb, quality, true, false, NDspAtoms::eBandShape::BELL};
}

std::ptrdiff_t peakIndex(std::span<const double> samples) {
    return std::ranges::max_element(samples, {}, [](double sample) { return std::abs(sample); }) -
           samples.begin();
}

double largestStep(std::span<const double> samples) {
    auto largest = 0.0;
    for (std::size_t sample = 1; sample < samples.size(); ++sample)
        largest = std::max(largest, std::abs(samples[sample] - samples[sample - 1]));
    return largest;
}
} // namespace

TEST(AtomLinearPhaseEq, ReportedLatencyMatchesTheMeasuredImpulseDelay) {
    constexpr double SAMPLE_RATE_HZ = 48000.0;
    constexpr std::uint32_t SAMPLE_COUNT = 16384;
    CTestAtom atom;
    atom.prepare(SAMPLE_RATE_HZ);
    atom.setKernel({}, 0);
    std::array<double, SAMPLE_COUNT> samples{};
    samples[0] = 1.0;
    const std::array channels{samples.data()};
    atom.process(channels, SAMPLE_COUNT);
    EXPECT_EQ(peakIndex(samples), atom.latencySamples());
}

TEST(AtomLinearPhaseEq, EveryResolutionReportsItsMeasuredLatencyAcrossRates) {
    constexpr std::array SAMPLE_RATES_HZ{44100.0, 48000.0, 96000.0, 192000.0};
    constexpr std::array EXPECTED_LATENCIES{3072u, 5120u, 9216u, 17408u, 66560u};
    for (const auto sampleRate : SAMPLE_RATES_HZ)
        for (std::uint32_t resolution = 0; resolution < FILTER_SIZES.size(); ++resolution) {
            CTestAtom atom;
            atom.prepare(sampleRate);
            atom.setKernel({}, resolution);
            const auto latency = atom.latencySamples();
            const auto scale = sampleRate > 96000.0 ? 4u : sampleRate > 48000.0 ? 2u : 1u;
            EXPECT_EQ(latency, EXPECTED_LATENCIES[resolution] * scale);
            std::vector<double> samples(static_cast<std::size_t>(latency) + 1);
            samples[0] = 1.0;
            const std::array channels{samples.data()};
            atom.process(channels, static_cast<std::uint32_t>(samples.size()));
            const auto peak = peakIndex(samples);
            EXPECT_EQ(peak, latency) << "sampleRate=" << sampleRate << " resolution=" << resolution;
        }
}

TEST(AtomLinearPhaseEq, MagnitudeTracksTheConfiguredBandResponse) {
    constexpr double SAMPLE_RATE_HZ = 48000.0;
    constexpr double TONE_HZ = 1000.0;
    constexpr std::uint32_t SAMPLE_COUNT = 32768;
    const auto instance = std::make_unique<CTestAtom>();
    auto& atom = *instance;
    atom.prepare(SAMPLE_RATE_HZ);
    const tBands bands{makeBell(TONE_HZ, 6.0)};
    atom.setKernel(bands, 1);
    NDspAtoms::CAtomEq<double> response(BAND_COUNT);
    response.prepare(SAMPLE_RATE_HZ);
    response.setBand(0, bands[0]);
    const auto expected = response.getMagnitude(TONE_HZ);
    std::array<double, SAMPLE_COUNT> samples{};
    for (std::uint32_t sample = 0; sample < SAMPLE_COUNT; ++sample)
        samples[sample] =
            0.1 * std::sin(2.0 * std::numbers::pi * TONE_HZ * sample / SAMPLE_RATE_HZ);
    const auto input = samples;
    const std::array channels{samples.data()};
    atom.process(channels, SAMPLE_COUNT);
    constexpr std::uint32_t MEASURE_SAMPLES = 8192;
    double inputEnergy{};
    double outputEnergy{};
    for (std::uint32_t sample = SAMPLE_COUNT - MEASURE_SAMPLES; sample < SAMPLE_COUNT; ++sample) {
        inputEnergy += input[sample] * input[sample];
        outputEnergy += samples[sample] * samples[sample];
    }
    EXPECT_NEAR(std::sqrt(outputEnergy / inputEnergy), expected, 0.08);
}

namespace {
constexpr double ROUTING_RATE_HZ = 48000.0;
constexpr double ROUTING_TONE_HZ = 1500.0;
constexpr std::uint32_t ROUTING_RESOLUTION = 1;
constexpr std::uint32_t ROUTING_SAMPLE_COUNT = 16384;
constexpr std::uint32_t ROUTING_MEASURE_COUNT = 2048;
using tStereo = std::array<double, NDspAtoms::CHANNEL_COUNT>;

tStereo measureRoutedTone(CTestAtom& atom, tStereo input, double sidechainLevel = 0.0) {
    const auto tone = [](auto sample) {
        return std::sin(2.0 * std::numbers::pi * ROUTING_TONE_HZ * sample / ROUTING_RATE_HZ);
    };
    std::array<std::array<double, ROUTING_SAMPLE_COUNT>, NDspAtoms::CHANNEL_COUNT> samples{};
    for (std::size_t channel = 0; channel < samples.size(); ++channel)
        for (std::uint32_t sample = 0; sample < ROUTING_SAMPLE_COUNT; ++sample)
            samples[channel][sample] = input[channel] * tone(sample);
    std::array<double, ROUTING_SAMPLE_COUNT> sidechain{};
    if (sidechainLevel != 0.0)
        for (std::uint32_t sample = 0; sample < ROUTING_SAMPLE_COUNT; ++sample)
            sidechain[sample] = sidechainLevel * tone(sample);
    const std::array channels{samples[0].data(), samples[1].data()};
    const std::array detectorInput{sidechain.data()};
    atom.process({channels, detectorInput}, ROUTING_SAMPLE_COUNT);
    tStereo gain{};
    for (std::size_t channel = 0; channel < gain.size(); ++channel)
        for (auto sample = ROUTING_SAMPLE_COUNT - ROUTING_MEASURE_COUNT;
             sample < ROUTING_SAMPLE_COUNT; ++sample)
            gain[channel] += samples[channel][sample] * tone(sample - atom.latencySamples()) *
                             (2.0 / ROUTING_MEASURE_COUNT);
    return gain;
}

void expectStereoNear(tStereo actual, tStereo expected, double tolerance) {
    for (std::size_t channel = 0; channel < actual.size(); ++channel)
        EXPECT_NEAR(actual[channel], expected[channel], tolerance) << "channel " << channel;
}
} // namespace

TEST(AtomLinearPhaseEq, RoutedBandsLeaveTheOtherChannelOrComponentDry) {
    using NDspAtoms::eBandPlacement;
    constexpr double GAIN_DB = 6.0206;
    constexpr double WET_TOLERANCE = 0.03;
    struct sRoutingCase {
        eBandPlacement mPlacement;
        tStereo mInput;
        tStereo mExpected;
    };
    constexpr std::array CASES{
        sRoutingCase{eBandPlacement::LEFT, {1.0, 1.0}, {2.0, 1.0}},
        sRoutingCase{eBandPlacement::RIGHT, {1.0, 1.0}, {1.0, 2.0}},
        sRoutingCase{eBandPlacement::MID, {1.0, 1.0}, {2.0, 2.0}},
        sRoutingCase{eBandPlacement::MID, {1.0, -1.0}, {1.0, -1.0}},
        sRoutingCase{eBandPlacement::SIDE, {1.0, 1.0}, {1.0, 1.0}},
        sRoutingCase{eBandPlacement::SIDE, {1.0, -1.0}, {2.0, -2.0}},
    };
    for (const auto& [placement, input, expected] : CASES) {
        SCOPED_TRACE(static_cast<int>(placement));
        CTestAtom atom;
        atom.prepare(ROUTING_RATE_HZ);
        auto band = makeBell(ROUTING_TONE_HZ, GAIN_DB);
        band.mPlacement = placement;
        atom.setKernel({band}, ROUTING_RESOLUTION);
        expectStereoNear(measureRoutedTone(atom, input), expected, WET_TOLERANCE);
    }
}

TEST(AtomLinearPhaseEq, MixedPlacementRunsLeftBeforeMidInEverySlotOrder) {
    using NDspAtoms::eBandPlacement;
    constexpr double GAIN_DB = 6.0206;
    for (const auto leftFirst : {false, true}) {
        SCOPED_TRACE(leftFirst);
        CTestAtom atom;
        atom.prepare(ROUTING_RATE_HZ);
        tBands bands{makeBell(ROUTING_TONE_HZ, GAIN_DB), makeBell(ROUTING_TONE_HZ, GAIN_DB)};
        bands[0].mPlacement = leftFirst ? eBandPlacement::LEFT : eBandPlacement::MID;
        bands[1].mPlacement = leftFirst ? eBandPlacement::MID : eBandPlacement::LEFT;
        atom.setKernel(bands, ROUTING_RESOLUTION);
        const auto output = measureRoutedTone(atom, {1.0, 0.0});
        // Left gain 2, then Mid gain 2, feeds the louder left input into the right output.
        constexpr double RESPONSE_TOLERANCE = 0.04, LEFT_GAIN = 3.0;
        expectStereoNear(output, {LEFT_GAIN, 1.0}, RESPONSE_TOLERANCE);
    }
}

namespace {
constexpr double FADE_RATE_HZ = 48000.0;
constexpr double FADE_TONE_HZ = 1000.0;
constexpr double FADE_INPUT_LEVEL = 0.1;
constexpr double FADE_GAIN_DB = 6.0;
constexpr std::uint32_t FADE_WARMUP_SAMPLES = 8192;
constexpr std::uint32_t FADE_SAMPLE_COUNT = FADE_WARMUP_SAMPLES + 4096;
// The loudest tone moves by 0.026 from one sample to the next.
constexpr double MAX_FADE_STEP = 0.04;

/** Largest step of a steady tone when the filter or the dynamics change at one of its peaks. */
template <typename Change> double largestStepAround(CTestAtom& atom, const Change& change) {
    std::array<double, FADE_SAMPLE_COUNT> samples{};
    for (std::uint32_t sample = 0; sample < FADE_SAMPLE_COUNT; ++sample)
        samples[sample] = FADE_INPUT_LEVEL *
                          std::cos(2.0 * std::numbers::pi * FADE_TONE_HZ * sample / FADE_RATE_HZ);
    atom.process(std::array{samples.data()}, FADE_WARMUP_SAMPLES);
    change();
    atom.process(std::array{samples.data() + FADE_WARMUP_SAMPLES},
                 FADE_SAMPLE_COUNT - FADE_WARMUP_SAMPLES);
    return largestStep(std::span{samples}.subspan(FADE_WARMUP_SAMPLES - 1));
}
} // namespace

TEST(AtomLinearPhaseEq, KernelChangesFadeWithoutAPlaybackDiscontinuity) {
    CTestAtom atom;
    atom.prepare(FADE_RATE_HZ);
    atom.setKernel({makeBell(FADE_TONE_HZ, FADE_GAIN_DB)}, 0);
    EXPECT_LT(largestStepAround(
                  atom, [&] { atom.setKernel({makeBell(FADE_TONE_HZ, -FADE_GAIN_DB)}, 0); }),
              MAX_FADE_STEP);
}

TEST(AtomLinearPhaseEq, KernelAndDynamicGainCanChangeInTheSameBlock) {
    CTestAtom atom;
    atom.prepare(FADE_RATE_HZ);
    atom.setKernel({makeBell(FADE_TONE_HZ, FADE_GAIN_DB)}, 0);
    constexpr std::array<double, BAND_COUNT> OFFSETS{-3.0 * FADE_GAIN_DB};
    constexpr std::array<double, BAND_COUNT> NO_OFFSETS{};
    atom.setBandGainOffsets(OFFSETS);
    EXPECT_LT(largestStepAround(atom,
                                [&] {
                                    atom.setKernel({makeBell(FADE_TONE_HZ, FADE_GAIN_DB, 2.0)}, 0);
                                    atom.setBandGainOffsets(NO_OFFSETS);
                                }),
              MAX_FADE_STEP);
}

TEST(AtomLinearPhaseEq, ReservedLatencyShortensTheFilterDelayByTheSameAmount) {
    constexpr double SAMPLE_RATE_HZ = 48000.0;
    constexpr std::uint32_t RESERVED_SAMPLES = 320;
    CTestAtom atom;
    atom.prepare(SAMPLE_RATE_HZ);
    atom.setKernel({}, 0, RESERVED_SAMPLES);

    const auto latency = CONFIG.latencySamples(0, SAMPLE_RATE_HZ) - RESERVED_SAMPLES;
    EXPECT_EQ(atom.latencySamples(), latency);
    std::vector<double> samples(static_cast<std::size_t>(latency) + 1);
    samples[0] = 1.0;
    atom.process(std::array{samples.data()}, static_cast<std::uint32_t>(samples.size()));
    EXPECT_NEAR(samples.back(), 1.0, 1.0e-10);
}

TEST(AtomLinearPhaseEq, OutdatedResolutionAndInvalidatedKernelsAreNotUsed) {
    CTestAtom atom;
    atom.prepare(ROUTING_RATE_HZ);
    const tBands bands{};
    atom.requestKernel(bands, GROUP_BANDS, 0);
    ASSERT_TRUE(atom.buildRequestedKernel());
    atom.requestKernel(bands, GROUP_BANDS, 1);
    EXPECT_FALSE(atom.activateReadyKernel());
    ASSERT_TRUE(atom.buildRequestedKernel());
    EXPECT_FALSE(atom.buildRequestedKernel());
    atom.invalidateKernel();
    EXPECT_FALSE(atom.activateReadyKernel());
    std::array<double, 1024> samples{1.0};
    atom.process(std::array{samples.data()}, static_cast<std::uint32_t>(samples.size()));
    EXPECT_TRUE(std::ranges::all_of(samples, [](double sample) { return sample == 0.0; }));
    atom.setKernel(bands, 1);
    EXPECT_EQ(atom.resolutionIndex(), 1u);
}

TEST(AtomLinearPhaseEq, ContinuousAutomationIsHeardWhileBuildsLagBehind) {
    constexpr double FINAL_GAIN_DB = 6.0206;
    constexpr double GAIN_TOLERANCE = 0.05;
    CTestAtom atom;
    atom.prepare(ROUTING_RATE_HZ);
    atom.setKernel({makeBell(ROUTING_TONE_HZ, 0.0)}, ROUTING_RESOLUTION);
    // Each filter is finished only after the next change was already requested.
    atom.requestKernel(tBands{makeBell(ROUTING_TONE_HZ, FINAL_GAIN_DB)}, GROUP_BANDS,
                       ROUTING_RESOLUTION);
    ASSERT_TRUE(atom.buildRequestedKernel());
    atom.requestKernel(tBands{makeBell(ROUTING_TONE_HZ, 0.0)}, GROUP_BANDS, ROUTING_RESOLUTION);
    EXPECT_NEAR(measureRoutedTone(atom, {1.0, 1.0})[0], 2.0, GAIN_TOLERANCE);
}

TEST(AtomLinearPhaseEq, WorkerAndAudioThreadExchangeKernelsUnderLoad) {
    constexpr std::uint32_t BLOCK_SIZE = 256;
    constexpr std::uint32_t BLOCK_COUNT = 2000;
    constexpr double MAX_OUTPUT = 4.0;
    constexpr std::chrono::seconds START_TIMEOUT{30};
    CTestAtom atom;
    atom.prepare(ROUTING_RATE_HZ);
    atom.requestKernel(tBands{makeBell(ROUTING_TONE_HZ, FADE_GAIN_DB)}, GROUP_BANDS, 0);
    std::atomic<bool> finished{};
    std::uint32_t buildCount{};
    std::promise<void> firstBuild;
    std::thread worker([&] {
        while (!finished)
            if (!atom.buildRequestedKernel())
                std::this_thread::yield();
            else if (++buildCount == 1)
                firstBuild.set_value();
    });
    // On a busy computer, all blocks can be done before the worker gets to run.
    const auto firstBuildStatus = firstBuild.get_future().wait_for(START_TIMEOUT);
    auto loudest = 0.0;
    std::array<double, BLOCK_SIZE> samples{};
    for (std::uint32_t block = 0; block < BLOCK_COUNT; ++block) {
        const auto resolution = block / (BLOCK_COUNT / 4) % 2;
        const auto gainDb = block % 2 == 0 ? FADE_GAIN_DB : -FADE_GAIN_DB;
        atom.requestKernel(tBands{makeBell(ROUTING_TONE_HZ, gainDb)}, GROUP_BANDS, resolution);
        for (std::uint32_t sample = 0; sample < BLOCK_SIZE; ++sample)
            samples[sample] = std::sin(2.0 * std::numbers::pi * ROUTING_TONE_HZ *
                                       (block * BLOCK_SIZE + sample) / ROUTING_RATE_HZ);
        atom.process(std::array{samples.data()}, BLOCK_SIZE);
        const auto peak = std::abs(samples[static_cast<std::size_t>(peakIndex(samples))]);
        ASSERT_TRUE(std::isfinite(peak));
        loudest = std::max(loudest, peak);
    }
    finished = true;
    worker.join();
    EXPECT_EQ(firstBuildStatus, std::future_status::ready);
    EXPECT_GT(loudest, 0.0);
    EXPECT_LT(loudest, MAX_OUTPUT);
}

TEST(AtomLinearPhaseEq, GainOffsetsMatchStaticGainsWithoutAnotherKernel) {
    constexpr double FIRST_HZ = 1000.0, FIRST_GAIN_DB = 5.0;
    constexpr double SECOND_HZ = 2400.0, SECOND_GAIN_DB = 4.0;
    using NDspAtoms::eBandShape;
    constexpr double SAMPLE_RATE_HZ = 48000.0;
    constexpr double OFFSET_DB = -9.0;
    constexpr std::uint32_t RESOLUTION = 1;
    constexpr std::uint32_t SAMPLE_COUNT = 16384;
    constexpr auto HOP_SIZE = CONFIG.mHopSamples;
    constexpr double IMPULSE_TOLERANCE = 1.0e-10;
    for (const auto shape :
         {eBandShape::BELL, eBandShape::LOW_SHELF, eBandShape::HIGH_SHELF, eBandShape::FLAT_TILT}) {
        SCOPED_TRACE(static_cast<int>(shape));
        CTestAtom dynamic;
        CTestAtom reference;
        dynamic.prepare(SAMPLE_RATE_HZ);
        reference.prepare(SAMPLE_RATE_HZ);
        tBands bands{makeBell(FIRST_HZ, FIRST_GAIN_DB, 2.0), makeBell(SECOND_HZ, SECOND_GAIN_DB)};
        bands[0].mShape = shape;
        dynamic.setKernel(bands, RESOLUTION);

        std::array<double, BAND_COUNT> offsets{};
        offsets[0] = OFFSET_DB;
        dynamic.setBandGainOffsets(offsets);
        bands[0].mGainDb += OFFSET_DB;
        reference.setKernel(bands, RESOLUTION);

        std::array<double, SAMPLE_COUNT> actual{};
        actual[HOP_SIZE] = 1.0; // Let the dynamics transition finish before the impulse.
        auto expected = actual;
        dynamic.process(std::array{actual.data()}, SAMPLE_COUNT);
        reference.process(std::array{expected.data()}, SAMPLE_COUNT);
        for (std::size_t sample = 0; sample < actual.size(); ++sample)
            ASSERT_NEAR(actual[sample], expected[sample], IMPULSE_TOLERANCE) << sample;
    }
}

TEST(AtomLinearPhaseEq, RoutedDynamicOffsetsMatchTheOrderedStaticResponse) {
    using NDspAtoms::eBandPlacement;
    constexpr double GAIN_DB = 6.0206;
    constexpr double RESPONSE_TOLERANCE = 1.0e-10;
    CTestAtom atom;
    CTestAtom reference;
    atom.prepare(ROUTING_RATE_HZ);
    reference.prepare(ROUTING_RATE_HZ);
    tBands bands{makeBell(ROUTING_TONE_HZ, 0.0), makeBell(ROUTING_TONE_HZ, GAIN_DB)};
    bands[0].mPlacement = eBandPlacement::LEFT;
    bands[1].mPlacement = eBandPlacement::SIDE;
    atom.setKernel(bands, ROUTING_RESOLUTION);
    std::array<double, BAND_COUNT> offsets{};
    offsets[0] = GAIN_DB;
    atom.setBandGainOffsets(offsets);
    bands[0].mGainDb = GAIN_DB;
    reference.setKernel(bands, ROUTING_RESOLUTION);
    const auto expected = measureRoutedTone(reference, {0.0, 1.0});
    const auto output = measureRoutedTone(atom, {0.0, 1.0});
    // A Left offset cannot change the response to a Right-only input, even with a later Side
    // band.
    expectStereoNear(output, expected, RESPONSE_TOLERANCE);
    atom.reset();
    reference.reset();
    const auto expectedLeft = measureRoutedTone(reference, {1.0, 0.0});
    const auto outputLeft = measureRoutedTone(atom, {1.0, 0.0});
    expectStereoNear(outputLeft, expectedLeft, RESPONSE_TOLERANCE);
}

namespace {
/** Cuts the routing tone as soon as the detector hears it. */
NDspAtoms::sSpectralEqSettings<double> cutRoutingTone() {
    NDspAtoms::sSpectralEqSettings<double> settings;
    settings.mEnabled = true;
    settings.mTiltEnabled = false;
    settings.mFrequencyHz = ROUTING_TONE_HZ;
    settings.mRangeDb = -12.0;
    settings.mThresholdDb = -40.0;
    settings.mAttackMs = 0.1;
    settings.mReleaseMs = 5.0;
    return settings;
}
constexpr double CUT_GAIN = 0.2512; // -12 dB
} // namespace

TEST(AtomLinearPhaseEq, ExternalSpectralDetectionPreservesRoutedEQIsolation) {
    constexpr double GAIN_DB = 6.0206;
    constexpr double SIDECHAIN_LEVEL = 0.1;
    constexpr double RESPONSE_TOLERANCE = 0.04;
    using NDspAtoms::eBandPlacement;
    NDspAtoms::CSpectralDynamics<double> detector(BAND_COUNT);
    CTestAtom atom;
    atom.prepare(ROUTING_RATE_HZ);
    atom.prepareSpectralDynamics(detector);
    atom.attachSpectralDynamics(detector);
    auto band = makeBell(ROUTING_TONE_HZ, GAIN_DB);
    band.mPlacement = eBandPlacement::LEFT;
    atom.setKernel({band, makeBell(ROUTING_TONE_HZ, 0.0)}, ROUTING_RESOLUTION);
    auto settings = cutRoutingTone();
    settings.mExternalSidechain = true;
    detector.setBand(1, settings);

    const auto untriggered = measureRoutedTone(atom, {1.0, 1.0});
    EXPECT_NEAR(untriggered[1], 1.0, RESPONSE_TOLERANCE);
    const auto triggered = measureRoutedTone(atom, {1.0, 1.0}, SIDECHAIN_LEVEL);
    EXPECT_LT(triggered[1], untriggered[1] * 0.8);
    EXPECT_NEAR(triggered[0] / triggered[1], untriggered[0] / untriggered[1], RESPONSE_TOLERANCE);
}

TEST(AtomLinearPhaseEq, SpectralDynamicsHearOnlyWhatTheyChange) {
    using NDspAtoms::eBandPlacement;
    // One channel is just above the threshold, so the middle and the side are below it.
    constexpr double LEVEL = 0.015;
    constexpr double TOLERANCE = 1.0e-4;
    for (const auto placement :
         {eBandPlacement::RIGHT, eBandPlacement::MID, eBandPlacement::SIDE}) {
        SCOPED_TRACE(static_cast<int>(placement));
        NDspAtoms::CSpectralDynamics<double> detector(BAND_COUNT);
        CTestAtom atom;
        atom.prepare(ROUTING_RATE_HZ);
        atom.prepareSpectralDynamics(detector);
        atom.attachSpectralDynamics(detector);
        auto settings = cutRoutingTone();
        settings.mKneeDb = 0.0;
        detector.setBand(0, settings);
        auto band = makeBell(ROUTING_TONE_HZ, 0.0);
        band.mPlacement = placement;
        atom.setKernel({band}, ROUTING_RESOLUTION);
        expectStereoNear(measureRoutedTone(atom, {LEVEL, 0.0}), {LEVEL, 0.0}, TOLERANCE);
        EXPECT_DOUBLE_EQ(detector.gainDb(0), 0.0);
    }
}

TEST(AtomLinearPhaseEq, SpectralDynamicsOnlyChangeTheChannelsOfTheirPlacement) {
    using NDspAtoms::eBandPlacement;
    constexpr double TOLERANCE = 0.02;
    struct sCase {
        eBandPlacement mPlacement;
        std::array<double, 2> mInput;
        std::array<double, 2> mExpected;
    };
    const std::array cases{sCase{eBandPlacement::STEREO, {1.0, 1.0}, {CUT_GAIN, CUT_GAIN}},
                           sCase{eBandPlacement::LEFT, {1.0, 1.0}, {CUT_GAIN, 1.0}},
                           sCase{eBandPlacement::RIGHT, {1.0, 1.0}, {1.0, CUT_GAIN}},
                           sCase{eBandPlacement::MID, {1.0, 1.0}, {CUT_GAIN, CUT_GAIN}},
                           sCase{eBandPlacement::MID, {1.0, -1.0}, {1.0, -1.0}},
                           sCase{eBandPlacement::SIDE, {1.0, -1.0}, {CUT_GAIN, -CUT_GAIN}}};
    for (const auto& [placement, input, expected] : cases) {
        SCOPED_TRACE(static_cast<int>(placement));
        NDspAtoms::CSpectralDynamics<double> detector(BAND_COUNT);
        CTestAtom atom;
        atom.prepare(ROUTING_RATE_HZ);
        atom.prepareSpectralDynamics(detector);
        atom.attachSpectralDynamics(detector);
        detector.setBand(0, cutRoutingTone());
        auto band = makeBell(ROUTING_TONE_HZ, 0.0);
        band.mPlacement = placement;
        atom.setKernel({band}, ROUTING_RESOLUTION);
        expectStereoNear(measureRoutedTone(atom, input), expected, TOLERANCE);
    }
}

TEST(AtomLinearPhaseEq, EveryChannelGroupHasItsOwnBands) {
    constexpr std::array GROUP_SIZES{2u, 1u, 1u};
    constexpr std::array BANDS_OF_GROUPS{NDspAtoms::bandMaskBit(0), NDspAtoms::bandMaskBit(1),
                                         NDspAtoms::tBandMask{0}};
    constexpr std::uint32_t SAMPLE_COUNT = 16384;
    constexpr double GAIN_DB = 6.0206;
    constexpr double TOLERANCE = 1.0e-9;
    // An impulse shows the gain at zero hertz as the sum of the output.
    auto left = makeBell(ROUTING_TONE_HZ, GAIN_DB);
    left.mShape = NDspAtoms::eBandShape::LOW_SHELF;
    left.mPlacement = NDspAtoms::eBandPlacement::LEFT;
    auto single = left;
    single.mPlacement = NDspAtoms::eBandPlacement::STEREO;
    single.mGainDb = -GAIN_DB;
    NDspAtoms::CAtomLinearPhaseEq<double> atom(BAND_COUNT, {}, CONFIG, GROUP_SIZES);
    atom.prepare(ROUTING_RATE_HZ);
    atom.requestKernel(tBands{left, single}, BANDS_OF_GROUPS, 0);
    ASSERT_TRUE(atom.buildRequestedKernel());
    std::array<std::vector<double>, 4> samples;
    std::array<double*, 4> channels{};
    for (std::size_t channel = 0; channel < samples.size(); ++channel) {
        samples[channel].assign(SAMPLE_COUNT, 0.0);
        samples[channel][0] = 1.0;
        channels[channel] = samples[channel].data();
    }
    atom.process(channels, SAMPLE_COUNT);
    constexpr std::array EXPECTED_GAINS{2.0, 1.0, 0.5, 1.0};
    for (std::size_t channel = 0; channel < samples.size(); ++channel) {
        EXPECT_EQ(peakIndex(samples[channel]), atom.latencySamples()) << channel;
        EXPECT_NEAR(std::accumulate(samples[channel].begin(), samples[channel].end(), 0.0),
                    EXPECTED_GAINS[channel], 1.0e-3)
            << channel;
    }
    // A group without bands only delays its channel.
    EXPECT_NEAR(samples[3][atom.latencySamples()], 1.0, TOLERANCE);
}

TEST(AtomLinearPhaseEq, SpectralDynamicsHearOnlyTheGroupsOfTheBand) {
    constexpr std::array GROUP_SIZES{2u, 1u};
    constexpr std::array BANDS_OF_GROUPS{NDspAtoms::bandMaskBit(0), NDspAtoms::tBandMask{0}};
    constexpr double QUIET = 1.0e-3;
    constexpr double TOLERANCE = 0.02;
    constexpr std::uint32_t SAMPLE_COUNT = 65536;
    constexpr std::size_t MEASURED_SAMPLES = 4800;
    NDspAtoms::CSpectralDynamics<double> detector(BAND_COUNT);
    NDspAtoms::CAtomLinearPhaseEq<double> atom(BAND_COUNT, {}, CONFIG, GROUP_SIZES);
    atom.prepare(ROUTING_RATE_HZ);
    atom.prepareSpectralDynamics(detector);
    atom.attachSpectralDynamics(detector);
    detector.setBand(0, cutRoutingTone());
    atom.requestKernel(tBands{makeBell(ROUTING_TONE_HZ, 0.0)}, BANDS_OF_GROUPS, 0);
    ASSERT_TRUE(atom.buildRequestedKernel());
    // The band does not work on the only loud channel.
    constexpr std::array LEVELS{QUIET, QUIET, 1.0};
    std::array<std::vector<double>, 3> samples;
    std::array<double*, 3> channels{};
    for (std::size_t channel = 0; channel < samples.size(); ++channel) {
        samples[channel].resize(SAMPLE_COUNT);
        for (std::uint32_t sample = 0; sample < SAMPLE_COUNT; ++sample)
            samples[channel][sample] =
                LEVELS[channel] *
                std::sin(2.0 * std::numbers::pi * ROUTING_TONE_HZ * sample / ROUTING_RATE_HZ);
        channels[channel] = samples[channel].data();
    }
    atom.process(channels, SAMPLE_COUNT);
    for (std::size_t channel = 0; channel < samples.size(); ++channel) {
        const auto end = std::span<const double>{samples[channel]}.last(MEASURED_SAMPLES);
        EXPECT_NEAR(std::abs(end[static_cast<std::size_t>(peakIndex(end))]) / LEVELS[channel], 1.0,
                    TOLERANCE)
            << channel;
    }
    EXPECT_DOUBLE_EQ(detector.gainDb(0), 0.0);
}
