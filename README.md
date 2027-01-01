# DspAtoms

[![CI](https://github.com/edwillys/DspAtoms/actions/workflows/ci.yml/badge.svg)](https://github.com/edwillys/DspAtoms/actions/workflows/ci.yml)

Reusable real-time audio algorithms in C++20: equalizers, dynamics, saturation, and the building blocks behind them. It has no GUI, plugin, or framework code.

DspAtoms is the successor of [dsp_atoms](https://github.com/edwillys/dsp_atoms).

## Atoms

| Atom | Purpose |
| --- | --- |
| `CAtomEq` | Multiband EQ without latency |
| `CAtomAnalogPhaseEq` | The same bands with nearly analog phase |
| `CAtomLinearPhaseEq` | The same bands with linear phase, also with spectral dynamics |
| `CAtomCharacter` | Saturation with anti-aliasing |
| `CAtomDiode` | Diode clipper |
| `CAtomGain` | Gain that glides to new values |
| `CAtomJfet` | JFET amplifier stage |
| `CAtomNoiseGate` | Noise gate for linked channels |
| `CAtomOpAmpStage` | Op-amp gain stage and soft clipper |

- [Atoms and building blocks](docs/atoms.md): the interface, dynamics, saturation, FFT, convolution, oversampling, and more.
- [Filters](docs/filters.md): EQ filter types, parameters, and design references.

## Use it in a project

```sh
git submodule add https://github.com/edwillys/DspAtoms.git deps/DspAtoms
git -C deps/DspAtoms submodule update --init -- deps/pffft
```

```cmake
add_subdirectory(deps/DspAtoms EXCLUDE_FROM_ALL)
target_link_libraries(my_target PRIVATE DspAtoms::DspAtoms)
```

```cpp
#include "DspAtoms/filter/AtomEq.h"

NDspAtoms::CAtomEq<double> eq(1); // One band
eq.prepare(48000.0);
eq.setBand(0, {.mFrequencyHz = 1000.0, .mGainDb = 6.0, .mUsed = true});
eq.process(channels, sampleCount); // In the audio callback
```

- Your project's tests can use the same GoogleTest: initialize `deps/googletest` and include `deps/DspAtoms/cmake/ProvideGoogleTest.cmake`.
- `-DDSPATOMS_BUILD_TESTS=ON` also builds the tests of DspAtoms inside your project.
- If your project already has a `PFFFT::PFFFT` or `GTest::gtest_main` target, DspAtoms uses that.

## Build and test

Needs CMake 3.22 or later, Ninja, and a C99/C++20 compiler.

```sh
git submodule update --init
cmake -S . -B build/Release -G Ninja -DCMAKE_BUILD_TYPE=Release -DCMAKE_EXPORT_COMPILE_COMMANDS=ON
cmake --build build/Release --target DspAtomsTests
ctest --test-dir build/Release --output-on-failure
```

VS Code has the tasks **Run Tests**, **Format C++**, **Check C++ Quality**, **Format Python**, and **Check Python Quality**. They use Clang and a Python 3.12 environment in `.venv`. After you create it, run the task **Install Python Tools**.

CI builds and tests with MSVC on Windows, Clang on Linux, and Apple Clang on macOS. It also does so with GCC for 64-bit and 32-bit ARM, in an emulator.

### Fast math

DspAtoms and its CI do not use `-ffast-math`. If a project adds it:

- `FastMath.cpp` needs `-fno-associative-math`, because its rounding depends on the order of the operations. `CMakeLists.txt` sets this for GCC and Clang. Without `-ffast-math`, the compiled code is the same with and without this option. A build that does not use this `CMakeLists.txt` must set it itself.
- Add `-fno-finite-math-only` too. Otherwise the compiler may remove the checks for infinity and NaN, for example in the EQ.
- It is not covered for MSVC (`/fp:fast`).
- CI does not check it, so run the tests: `cmake -S . -B build/fast-math -DCMAKE_BUILD_TYPE=Release "-DCMAKE_CXX_FLAGS=-ffast-math -fno-finite-math-only"`. All passed on 2027-01-01 with GCC 13 and Clang, on x86-64 and ARM.

## Python scripts

They check the algorithms independently of the C++ code. Run them in the environment from above.

Circuits are simulated with [ngspice](https://ngspice.sourceforge.io) from the files in `scripts/circuits`. Only the scripts for circuits need it, not the C++ tests. Put it on the path, or set `NGSPICE` to its command (`ngspice_con.exe` on Windows).

| Script | Purpose |
| --- | --- |
| `scripts/diode.py` | Plots the diode clipper and its difference from the simulated circuit |
| `scripts/jfet.py` | Plots the simulated JFET amplifier |
| `scripts/resampler.py` | Plots the resampler filters |
| `scripts/measure.py` | Writes a sine sweep and plots the frequency response from its recording |
| `scripts/spice.py` | Runs a circuit file for several values of a parameter |
| `scripts/generate_references.py` | Writes the reference signals in `test/res` for the C++ tests |

## Dependencies

| Submodule | Purpose | Needed by |
| --- | --- | --- |
| [pffft](https://github.com/marton78/pffft) | FFT | the library |
| [GoogleTest](https://github.com/google/googletest) | Tests | the tests only |
| [DspGuidelines](https://github.com/edwillys/DspGuidelines) | Coding rules, Clang settings, scripts | development only |

The settings for clang-format and clang-tidy, and the version of clang-format, come from DspGuidelines. Change them there.

## License

[MIT](LICENSE). pffft has its own permissive license. The Wright omega function in [WrightOmega.cpp](src/WrightOmega.cpp) is based on code by Piers Lawrence under the BSD license in that file; include that notice with binaries too.
