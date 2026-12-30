# Atoms and building blocks

Headers are in [inc/DspAtoms](../inc/DspAtoms/). [Filters](filters.md) describes the EQ in detail.

## The base class

Every atom implements `CDspAtom<Scalar>`:

- `prepare(sampleRateHz)` sets the sample rate and updates everything that depends on it. The default is 48 kHz.
- `process(channels, sampleCount)` changes planar audio in place. Blocks can have any length.
- `Scalar` is `float` or `double`. It is also used for coefficient design.
- Processing does not allocate, lock, or access files. Memory is reserved when an atom is created or prepared.
- EQ atoms process one or two channels. Create one instance per stereo pair. `CAtomLinearPhaseEq` can also take several groups of one or two channels and share its work between them.

## Building blocks

| Header | Purpose | Notes |
| --- | --- | --- |
| `filter/AtomEq.h` | Multiband EQ | See [Filters](filters.md) |
| `filter/AtomLinearPhaseEq.h` | The same bands with linear phase | See [Phase modes](filters.md#phase-modes) |
| `filter/AtomAnalogPhaseEq.h` | The same bands with nearly analog phase | See [Phase modes](filters.md#phase-modes) |
| `DynamicEq.h` | Level detector and gain for one dynamic band | See below |
| `AtomCharacter.h` | Saturation: clean, subtle, or warm | Adds shaped harmonics to the clean signal. See below. 1x, 2x, or 4x oversampling and first-order antiderivative anti-aliasing. Adds 0, 16, or 24 samples in every mode, so changing the mode does not change the latency |
| `SpectralDynamics.h` | Dynamic EQ for each frequency bin | Works on spectra from the caller and returns a gain per bin and band. Each band can hear its own channels. The band count is set at construction |
| `Oversampler.h` | Doubles and halves the sample rate | Linear-phase equiripple half-band filters. The latency equals the chosen half length: 8, 16, or 48 samples |
| `FractionalDelay.h` | Delay between whole samples | Six-point Lagrange interpolation, 2–120 samples. Use it on oversampled audio |
| `Fft.h` | Complex and real FFT | Wraps [PFFFT](https://github.com/marton78/pffft). Create plans outside the audio callback |
| `PartitionedConvolver.h` | Long FIR filters | Splits the filter into blocks, so the work per block stays small. Each block can use another filter. The latency is one block |
| `MidSide.h` | Left/right to mid/side and back | Mid is `(L + R) / 2`, side is `(L - R) / 2` |
| `Crossfade.h` | Blends two signals | Per-sample blend values |

## Dynamics

`CDynamicDetector` turns a detector signal into a gain in dB:

1. **Filter:** a band-pass at the band centre, everything below or above it, or a free band between two cutoffs.
2. **Level:** the peak of the loudest channel. A full-scale sine reads 0 dB.
3. **Gain curve:** 1 dB of gain per dB above the threshold, up to the range, with a quadratic soft knee. A negative range cuts and a positive range boosts.
4. **Attack and release:** smooth the gain in dB, so the release time does not depend on how far the level was above the threshold.

The threshold can also be relative to the loudest recent level. That level rises at once and then fades slowly.

The curve and the position of the smoothing follow [Giannoulis, Massberg, and Reiss](https://web.archive.org/web/20210817215022/https://www.eecs.qmul.ac.uk/~josh/documents/2012/GiannoulisMassbergReiss-dynamicrangecompression-JAES2012.pdf).

## Character

`CAtomCharacter` adds only the difference between the shaped and the clean signal:

1. **Boost the bass** with a shelf, so it saturates first.
2. **Shape** with a curve that is straight up to a knee and then bends with `tanh`, an exponential, or a mix of both. Positive and negative peaks have their own knees, which adds even harmonics.
3. **Undo the bass boost** and remove any offset. The warm mode also filters the offset out of the clean signal.
4. **Add** the result to the clean signal, which keeps its treble at every oversampling rate.

The anti-aliasing averages the curve between two samples with its antiderivative, as in [Parker, Zavalishin, and Le Bivic](https://dafx.de/paper-archive/2016/dafxpapers/20-DAFx-16_paper_41-PN.pdf). The curve is built only from terms that have an exact one.
