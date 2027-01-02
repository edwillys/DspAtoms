cmake_minimum_required(VERSION 3.22)
project(DspAtoms VERSION 0.1.0 LANGUAGES C CXX)

option(DSPATOMS_BUILD_TESTS "Build the DspAtoms tests" ${PROJECT_IS_TOP_LEVEL})

# A project that already provides PFFFT keeps its own version.
if(NOT TARGET PFFFT::PFFFT)
    add_subdirectory(deps/pffft EXCLUDE_FROM_ALL)
endif()

set(library_sources
    src/AtomCharacter.cpp
    src/AtomDiode.cpp
    src/AtomGain.cpp
    src/AtomJfet.cpp
    src/AtomNoiseGate.cpp
    src/AtomOpAmpStage.cpp
    src/Crossfade.cpp
    src/Crossfader.cpp
    src/DampingFilter.cpp
    src/DelayAllpass.cpp
    src/DspAtom.cpp
    src/DynamicEq.cpp
    src/FastMath.cpp
    src/FeedbackDelayNetwork.cpp
    src/Fft.cpp
    src/FractionalDelay.cpp
    src/LinearRamp.cpp
    src/MidSide.cpp
    src/MultiTapDelay.cpp
    src/Oversampler.cpp
    src/OversamplingCascade.cpp
    src/PartitionedConvolver.cpp
    src/RateBridge.cpp
    src/Resampler.cpp
    src/RingBuffer.cpp
    src/SlowModulator.cpp
    src/SpectralDynamics.cpp
    src/Utils.cpp
    src/WrightOmega.cpp
    src/filter/AtomAnalogPhaseEq.cpp
    src/filter/AtomEq.cpp
    src/filter/AtomLinearPhaseEq.cpp
    src/filter/EqSlope.cpp
    src/filter/LinearPhaseKernel.cpp
    src/filter/LinearPhaseKernelExchange.cpp
    src/filter/MatchedBiquad.cpp
    src/filter/PowerFit.cpp
    src/filter/SlopeDesign.cpp
    src/filter/StateVariable.cpp)
set(test_sources
    test/AtomAnalogPhaseEqTests.cpp
    test/AtomCharacterTests.cpp
    test/AtomDiodeTests.cpp
    test/AtomEqTests.cpp
    test/AtomGainTests.cpp
    test/AtomJfetTests.cpp
    test/AtomLinearPhaseEqTests.cpp
    test/AtomNoiseGateTests.cpp
    test/AtomOpAmpStageTests.cpp
    test/CrossfaderTests.cpp
    test/DelayLineTests.cpp
    test/DynamicEqTests.cpp
    test/EqSlopeTests.cpp
    test/FastMathTests.cpp
    test/FeedbackDelayNetworkTests.cpp
    test/FftTests.cpp
    test/FractionalDelayTests.cpp
    test/LatestValueTests.cpp
    test/MidSideTests.cpp
    test/OversamplingCascadeTests.cpp
    test/PartitionedConvolverTests.cpp
    test/RateBridgeTests.cpp
    test/ResamplerTests.cpp
    test/ReverbBlocksTests.cpp
    test/RingBufferTests.cpp
    test/SpectralDynamicsTests.cpp)

add_library(DspAtoms STATIC ${library_sources})
add_library(DspAtoms::DspAtoms ALIAS DspAtoms)
set_target_properties(DspAtoms PROPERTIES POSITION_INDEPENDENT_CODE ON)
target_include_directories(DspAtoms PUBLIC inc)
target_compile_features(DspAtoms PUBLIC cxx_std_20)
target_link_libraries(DspAtoms PUBLIC PFFFT::PFFFT)
# DspAtoms is built without -ffast-math, but a project may add it. Then the compiler would reduce
# (x + ROUNDING) - ROUNDING in FastMath.cpp to x, and the exponential would be up to 26% wrong. This
# keeps the order of the operations in that file. Without -ffast-math, it changes nothing.
# See "Fast math" in the README.
if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang" AND NOT MSVC)
    set_source_files_properties(src/FastMath.cpp PROPERTIES COMPILE_OPTIONS -fno-associative-math)
endif()

# Reads the reference signals of tests, also for projects that use the library. The tests define
# DSPATOMS_TEST_RESOURCES as the folder of their files.
add_library(DspAtomsReferenceFile INTERFACE)
add_library(DspAtoms::ReferenceFile ALIAS DspAtomsReferenceFile)
target_sources(DspAtomsReferenceFile INTERFACE "${CMAKE_CURRENT_SOURCE_DIR}/test/ReferenceFile.cpp")
target_include_directories(DspAtomsReferenceFile INTERFACE test)

if(DSPATOMS_BUILD_TESTS)
    include(cmake/ProvideGoogleTest.cmake)
    include(GoogleTest)
    enable_testing()

    add_executable(DspAtomsTests ${test_sources})
    target_link_libraries(DspAtomsTests PRIVATE
        DspAtoms::DspAtoms DspAtoms::ReferenceFile GTest::gtest_main)
    # Also in a project with -ffast-math, the checks must be exact.
    if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang" AND NOT MSVC)
        target_compile_options(DspAtomsTests PRIVATE -fno-fast-math)
    endif()
    # Some helpers are not public.
    target_include_directories(DspAtomsTests PRIVATE src)
    target_compile_definitions(DspAtomsTests PRIVATE
        DSPATOMS_TEST_RESOURCES="${CMAKE_CURRENT_SOURCE_DIR}/test/res")
    gtest_discover_tests(DspAtomsTests
        DISCOVERY_MODE POST_BUILD
        PROPERTIES LABELS dspatoms)
endif()

# Only needed to work on the library, so projects that use it do not need the guidelines.
set(analysis_module deps/DspGuidelines/cpp/ClangTidyChecks.cmake)
if(PROJECT_IS_TOP_LEVEL AND DSPATOMS_BUILD_TESTS AND EXISTS "${PROJECT_SOURCE_DIR}/${analysis_module}")
    include(${analysis_module})
    list(TRANSFORM library_sources PREPEND "${PROJECT_SOURCE_DIR}/")
    list(APPEND test_sources test/ReferenceFile.cpp)
    list(TRANSFORM test_sources PREPEND "${PROJECT_SOURCE_DIR}/")
    add_clang_tidy_target(check-analysis
        HEADER_FILTER "[/\\\\](inc[/\\\\]DspAtoms|src|test)[/\\\\]([^/\\\\]+[/\\\\])?[^/\\\\]+\\.h$"
        SOURCES ${library_sources} ${test_sources}
        ENFORCED ${library_sources})
endif()
