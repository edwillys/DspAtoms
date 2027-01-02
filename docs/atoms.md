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
| `AtomDiode.h` | Diode clipper | A resistor and two diodes. Any number of channels without latency, or a set number with anti-aliasing. Run it on oversampled audio. See below |
| `AtomJfet.h` | JFET amplifier | A common-source stage with its capacitors. No latency. The channel count is set at construction. No anti-aliasing, so run it on oversampled audio. See below |
| `AtomOpAmpStage.h` | Op-amp gain stage | Linear, or a soft clipper with diodes in the feedback. The channel count is set at construction. Run it on oversampled audio. See below |
| `AtomNoiseGate.h` | Noise gate | A downward expander for any number of linked channels. No latency. See below |
| `SpectralDynamics.h` | Dynamic EQ for each frequency bin | Works on spectra from the caller and returns a gain per bin and band. Each band can hear its own channels. The band count is set at construction |
| `Oversampler.h` | Doubles and halves the sample rate | Linear-phase equiripple half-band filters. The latency equals the chosen half length: 8, 16, or 48 samples |
| `OversamplingCascade.h` | Raises the sample rate by 1, 2, 4, or 8, and lowers it again | Flat to 20 kHz from 44.1 kHz on. Latency: 0, 48, 52, or 54 samples. Holds the oversampled block, which is changed in place |
| `Resampler.h` | Changes the sample rate by a ratio | Factors from 1 to 4 up and down. See below |
| `RateBridge.h` | Runs a stereo process at another sample rate | Two `CResampler`, and a few waiting samples, so that blocks keep their length. `nearestRatio()` finds the ratio |
| `LinearRamp.h` | Moves a value to its target in equal steps | Ends exactly on the target |
| `AtomGain.h` | Gain that glides to each new value | Any number of channels. A steady gain of 1 costs nothing |
| `Crossfader.h` | Glides between two signals | Uses `LinearRamp.h` and `Crossfade.h` |
| `DelayLine.h` | Delay by whole samples | The longest delay and block are set at compile time |
| `FractionalDelay.h` | Delay between whole samples | Six-point Lagrange interpolation, 2–120 samples. Use it on oversampled audio |
| `MultiTapDelay.h` | Long delay with any number of taps | The length is set in `prepare()`. Taps can move, with cubic interpolation. See [Reverb](#reverb) |
| `DelayAllpass.h` | Allpass around a long delay | Plain, nested, or modulated, and with taps. See [Reverb](#reverb) |
| `DampingFilter.h` | One-pole lowpass for a loop | Its gain is 1 at 0 Hz |
| `SlowModulator.h` | Slow sine, or smooth random values | From -1 to 1 |
| `FeedbackDelayNetwork.h` | Stereo reverb with 2, 4, 8, or more delays | See [Reverb](#reverb) |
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

## Noise gate

`CAtomNoiseGate` lowers a signal the further its level is below a threshold:

1. **Level:** the peak of the loudest channel, with an attack and a release. It waits for the hold time before it falls, so the gate does not follow the wave of a low note.
2. **Gain:** below the threshold, each decibel less at the input gives as many decibels less at the output as the ratio.

- The threshold is an amplitude and glides to new values in 20 ms. The ratio and the times are set at construction.
- A threshold of zero turns the gate off. It then does nothing at all, and opens before it takes over again, so switching it on does not click.

## Character

`CAtomCharacter` adds only the difference between the shaped and the clean signal:

1. **Boost the bass** with a shelf, so it saturates first.
2. **Shape** with a curve that is straight up to a knee and then bends with `tanh`, an exponential, or a mix of both. Positive and negative peaks have their own knees, which adds even harmonics.
3. **Undo the bass boost** and remove any offset. The warm mode also filters the offset out of the clean signal.
4. **Add** the result to the clean signal, which keeps its treble at every oversampling rate.

The anti-aliasing averages the curve between two samples with its antiderivative, as in [Parker, Zavalishin, and Le Bivic](https://dafx.de/paper-archive/2016/dafxpapers/20-DAFx-16_paper_41-PN.pdf). The curve is built only from terms that have an exact one.

## Diode

`CAtomDiode` models this circuit: the input feeds a resistor, and one diode per polarity connects its other end to ground. The output is the voltage of the diodes.

- Samples are volts. A higher resistance clips earlier. Zero leaves only the resistance of the diode itself.
- The diode model has a saturation current, an emission coefficient, and a series resistance, at 20 °C. `DIODE_1N4148` is the default.
- Normalization scales the output so that an input of 1 gives 1.
- New settings ramp in 20 ms by default. The resistance ramps on a logarithmic scale.
- That series resistance counts as part of the resistor, so the output does not include the voltage across it.
- The formula solves the circuit with the conducting diode and then adds the other one with one step of Newton's method. `scripts/diode.py` compares it with a SPICE simulation. The difference is below 0.4 mV at 10 MΩ, and below 0.01 mV up to 1 MΩ.
- The solution uses the Wright omega function, computed as in [Lawrence, Corless, and Jeffrey](https://doi.org/10.1145/2168773.2168779).
- It has no branches and no calls of the standard library, so the compiler solves several samples at once, on any processor. Its exponential function and logarithm are in `src/FastMath.cpp`. This takes less than half the time.
- Anti-aliasing averages the curve between two samples with its antiderivative, as in [Parker, Zavalishin, and Le Bivic](https://dafx.de/paper-archive/2016/dafxpapers/20-DAFx-16_paper_41-PN.pdf). A 5 kHz sine with 60 dB of gain has aliases 25 dB lower with it at 192 kHz. It adds half a sample of delay, and takes 0.5 dB away at a tenth of the sample rate.

## Op-amp stage

`CAtomOpAmpStage` models a non-inverting amplifier: a resistor in the feedback, and a resistor in series with a capacitor from the inverting input to ground. The capacitor keeps the gain of low frequencies at 1. Two diodes across the feedback resistor are optional.

- Samples are volts. The op-amp is ideal, without a limit from its supply.
- An ideal op-amp sends the current of the leg through the feedback, whatever is there. So the diodes see the same as in the diode clipper with the feedback resistor in front of it, and `CAtomDiode` solves them, with anti-aliasing. The input is then added.
- With diodes, the stage has half a sample of delay.
- A new feedback resistance glides in 20 ms on a logarithmic scale, for the gain and the diodes together. With diodes, it is limited to 10 MΩ, as in the diode clipper.
- `test/AtomOpAmpStageTests.cpp` compares it with a SPICE simulation. At 1 kHz and a sample rate of 3.2 MHz, the difference is below 1 mV.

## JFET

`CAtomJfet` models a common-source amplifier: the input goes through a resistor and a capacitor to the gate, which has a resistor to ground. The source has a resistor, optionally with a bypass capacitor. The drain has a resistor to the supply, and a capacitor in front of the load. The output is the voltage at the load.

- Samples are volts. The stage inverts the signal.
- The transistor follows Shichman and Hodges, as the level 1 JFET of SPICE does: cutoff, triode region, and saturation, with channel-length modulation. Two diodes conduct when the gate is above the source or the drain. The capacitances and resistances inside the transistor are left out.
- `prepare()` starts at the operating point, so there is no thump. `operatingPoint()` tells whether the transistor is in saturation there. A stage at rest in the triode region has little gain.
- `setSourceResistance()` is the gain control. It glides in 20 ms on a logarithmic scale. The output leaves out the slow shift of the operating point, and the bypass capacitor is charged along with it, so there is no thump.
- The capacitors use the trapezoidal rule. The two junction voltages come from Newton's method, starting at the last sample, with the step limit of SPICE. The number of steps is bounded.
- `test/AtomJfetTests.cpp` compares it with a SPICE simulation, from a quiet signal to one that cuts the channel off and makes the gate conduct. At 1 kHz and a sample rate of 400 kHz, the difference is below 1 mV.

## Resampler

`CResampler` streams blocks of any length and keeps the state of each channel, so splitting the input into other blocks gives the same output. It is not an atom, because the output has another length than the input.

- **Output length:** `outputCount()` tells how many samples the next block gives, and `maximumOutputCount()` the most that it can give.
- **Response:** flat within 0.001 dB up to 0.4535 of the lower sample rate, which is 20 kHz at 44.1 kHz. Images and aliases are at least 100 dB down.
- **Latency:** 72 samples at the lower of the two rates. For example, 2x delays by 72 input or 144 output samples, and 3/2 by 72 input or 108 output samples. Equal rates pass through without delay. Use `latencyInputSamples()` or `latencyOutputSamples()`; both are whole numbers.
- **Filter:** a windowed sinc with a Kaiser window, designed in the constructor. Its length has a closed formula, so any ratio works without stored tables. Only the taps that an output sample needs are computed.
- For 2x to 8x around a nonlinear effect, `OversamplingCascade.h` is cheaper and has less latency. With its standard filter, `Oversampler.h` has even less, but it needs a sample rate of 48 kHz or more to keep 20 kHz.

## Reverb

These blocks build loops of delays. In a loop, a block cannot be longer than the shortest delay, so a delay is always read first and written afterwards, and all work is done in blocks of up to 64 samples.

- **`CMultiTapDelay`:** the cubic interpolation of moving taps takes away some treble, 0.03 dB at a tenth of the sample rate in the worst place between two samples. In a loop, this adds up with each round.
- **`CDelayAllpass`:** the lattice with two multipliers from [Dattorro](https://ccrma.stanford.edu/~dattorro/EffectDesignPart1.pdf). The nested form, with another allpass behind the delay, follows [Gardner](https://doi.org/10.1121/1.402268).
- **`CSineModulator`:** turns a point on a circle, so it needs no sine function while it runs. It also gives the sine a quarter of a period ahead, for a second tap.
- **`CRandomModulator`:** the values come from a seed, so a test gets the same ones each time.
- **`CFeedbackDelayNetwork`:** every line feeds all lines alike through a [Hadamard matrix](https://ccrma.stanford.edu/~jos/pasp/Hadamard_Matrix.html), so the number of lines is a power of two. A Householder reflection would cost less, but with more than four lines each one mostly feeds itself. After [Jot and Chaigne](https://www.aes.org/e-lib/browse.cfm?elib=5663), each line has the gain and the lowpass that give all frequencies their decay time, whatever its delay is. Even lines belong to the left side and odd lines to the right.
