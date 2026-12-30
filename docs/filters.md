# Filters

Parametric EQ filters for any number of bands. Public headers are in [inc/DspAtoms/filter](../inc/DspAtoms/filter/).

## Filter types

| Type (`eBandShape`) | Frequency is the | Gain | Q | Slope, dB/octave | Implementation reference |
| --- | --- | --- | --- | --- | --- |
| `BELL` | centre | yes | yes | 12–96 | [RBJ peaking filter][rbj] at Q / √2; steeper slopes use a [Butterworth][butter] shelf transformed to a band |
| `LOW_SHELF` | middle of the transition | yes | above 6 dB/octave | 6–96 | High shelf with opposite gain, raised by its gain |
| `HIGH_SHELF` | middle of the transition | yes | above 6 dB/octave | 6–96 | Butterworth poles that share the gain |
| `LOW_CUT` | -3 dB point at Q = 1 | no | yes | 0–96, brickwall | Butterworth high-pass; brickwall is [elliptic][ellip] |
| `HIGH_CUT` | -3 dB point at Q = 1 | no | yes | 0–96, brickwall | Butterworth low-pass; brickwall is [elliptic][ellip] |
| `NOTCH` | centre | no | yes | 12–96 | Butterworth band-stop with exact zeros at the centre |
| `BAND_PASS` | centre | no | yes | 0–96 | Butterworth band-pass; one gentler section below 12 dB/octave |
| `TILT_SHELF` | pivot | yes | yes | 6–96 | High shelf with twice the gain, centred on unity |
| `FLAT_TILT` | pivot | yes | sets the shelf spacing | – | Bank of first-order shelves with a nearly constant gain change per octave |
| `ALL_PASS` | phase centre | no | yes | 6–96 | Zeros mirrored from Butterworth poles |

Every band also has:

- **Placement:** stereo, left, right, mid, or side.
- **Order:** left, right, and stereo bands run before mid and side bands.
- **Bypass:** a 10 ms fade to or from the dry signal.

## Slopes and Q

- One pole adds 6 dB/octave, so 96 dB/octave uses 16 poles in eight second-order sections.
- Slopes can be fractional. The pole layout moves smoothly between whole orders.
- Q changes only the most resonant section. At Q = 1, cuts are Butterworth.
- `BRICKWALL_SLOPE_DB` selects a 12-pole elliptic cut with 0.025 dB passband ripple and a 90 dB stopband. It has no Q. Other types treat this value as their steepest slope.

## Matching the analog response

A plain bilinear transform squeezes the response near Nyquist. Cuts, shelves, bells, and notches are therefore fitted to the squared magnitude of their analog version, as in [Vicanek's matched second-order filters][vicanek]:

1. The gain at DC is always exact.
2. Four more conditions set the gain at points such as the knee, the cutoff, the skirt, or Nyquist.
3. This small linear system gives a stable, minimum-phase section at a fixed cost.
4. If there is no stable solution, or the result strays from the analog gain, a simpler fit or the bilinear section is used.

Filters set above Nyquist keep the part of their analog curve that is still audible.

Only the magnitude is matched. For the analog phase as well, run the atom at a higher sample rate.

The brickwall uses the bilinear transform directly, because its ripple does not survive a five-point fit. Its transition gets narrower close to Nyquist.

## Structure

Every section is a [trapezoidal state-variable filter][simper]. It keeps its state while its settings change and stays accurate at low frequencies. A band whose shape, placement, or number of sections changes fades through dry, because the old state does not fit the new filter.

## Processing cost

- Sections whose settings are steady run together: left and right side by side, and up to four sections in one pass. Sections that are still moving run one by one.
- The linear-phase filter keeps real and imaginary parts apart and adds four blocks in one pass. This suits vector instructions and needs fewer memory accesses.
- [pffft](https://github.com/marton78/pffft) handles the FFTs. They are a small part of the load, so another FFT library would gain little.

## Limits and tuning

`CAtomEq` takes an `sEqLimits` when it is created:

| Setting | Default |
| --- | --- |
| Frequency range | 10 Hz–30 kHz, and below Nyquist |
| Q range | 0.1–20 |
| Flat tilt | Six shelves, 0.2 dB per octave for each dB of gain |
| Shelf Q scaling, wide band-pass fit | Off or neutral |
| Tilt shelf fit | Overshoot first |

Tuning for a specific product belongs in the code that creates the atom, not here.

## Phase modes

`CAtomEq` adds no latency. Two more atoms take the same band settings:

| Atom | Method | Latency |
| --- | --- | --- |
| `CAtomAnalogPhaseEq` | Runs the matched filters at four times the sample rate, where their phase is close to analog | 54 samples |
| `CAtomLinearPhaseEq` | One symmetric FIR filter for all bands, designed from their magnitude and run in blocks | Half the filter plus one block |

`sLinearPhaseConfig` sets the filter lengths, the block size, and how many of the lengths can follow dynamics. The filters grow at high sample rates to keep their resolution in hertz. `buildRequestedKernel()` allocates and can run on a worker thread; the audio thread then fades to the new filter.

## Files

| File | Content |
| --- | --- |
| `AtomEq` | Bands, placement, fades, processing, and response calculation |
| `EqSlope` | Turns the settings of a band into filter sections |
| `SlopeDesign` | Analog prototypes for every slope |
| `PowerFit` | Squared-magnitude fit |
| `MatchedBiquad` | Band-pass sections matched to their analog version |
| `StateVariable` | Second-order section and its response |
| `SectionRun` | Runs several steady sections in one pass |
| `AtomLinearPhaseEq` | Filter switching, dynamics, and block processing for linear phase |
| `LinearPhaseKernel` | Turns band responses into symmetric FIR filters |
| `LinearPhaseKernelExchange` | Passes filters between the audio thread and the worker |
| `AtomAnalogPhaseEq` | Oversampled processing with nearly analog phase |

[rbj]: https://webaudio.github.io/Audio-EQ-Cookbook/audio-eq-cookbook.html
[butter]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.signal.butter.html
[ellip]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.signal.ellipap.html
[vicanek]: https://www.vicanek.de/articles/BiquadFits.pdf
[simper]: https://cytomic.com/files/dsp/SvfLinearTrapOptimised2.pdf
