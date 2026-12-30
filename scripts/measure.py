"""Measure the frequency response of an effect with a sine sweep.

Write a sweep, run it through the effect, and plot the recording:

    python scripts/measure.py sweep sweep.wav
    python scripts/measure.py plot recording.wav

The method is from A. Farina, "Simultaneous measurement of impulse response and distortion with a
swept-sine technique", 2000.
"""

import argparse

import matplotlib.pyplot as plt
import numpy as np
from scipy import fft
from scipy.io import wavfile

SAMPLE_RATE_HZ = 48000
START_HZ = 10.0
DURATION_SECONDS = 4.0
TAIL_SECONDS = 1.0
LEVEL_DB = -12.0
SILENCE = 1e-15
REGULARIZATION = 1e-9  # Relative to the loudest frequency of the sweep.


def spectrum_db(samples, sample_rate_hz, window=None):
    """Return the frequencies and the levels in dB. A full-scale sine reads 0 dB."""
    window = np.ones(len(samples)) if window is None else np.asarray(window)
    if len(samples) != len(window):
        raise ValueError("The signal and the window must have the same length.")
    amplitudes = np.abs(np.fft.rfft(samples * window)) * 2.0 / window.sum()
    frequencies = np.fft.rfftfreq(len(samples), 1.0 / sample_rate_hz)
    return frequencies, 20.0 * np.log10(amplitudes + SILENCE)


class SweepMeasurement:
    """An exponential sine sweep that turns its recording into an impulse response."""

    def __init__(self, sample_rate_hz=SAMPLE_RATE_HZ, level_db=LEVEL_DB):
        self.sample_rate_hz = sample_rate_hz
        self.start_hz = START_HZ
        self.stop_hz = sample_rate_hz / 2.0
        ratio_log = np.log(self.stop_hz / self.start_hz)
        # A whole number of periods, so the sweep ends at zero.
        periods = np.ceil(DURATION_SECONDS * (self.stop_hz - self.start_hz) / ratio_log)
        duration = periods * ratio_log / (self.stop_hz - self.start_hz)
        times = np.arange(int(sample_rate_hz * duration)) / sample_rate_hz
        growth = np.exp(times * ratio_log / duration)
        phase = 2.0 * np.pi * self.start_hz * duration / ratio_log * (growth - 1.0)
        self._sweep = 10.0 ** (level_db / 20.0) * np.sin(phase)

    def signal(self):
        """Return the sweep, followed by silence for the tail of the effect."""
        return np.pad(self._sweep, (0, int(TAIL_SECONDS * self.sample_rate_hz)))

    def impulse_response(self, recording):
        """Return the linear response of the effect."""
        size = fft.next_fast_len(2 * len(recording), real=True)
        sweep = fft.rfft(self._sweep, size)
        power = np.abs(sweep) ** 2
        # Keeps noise out of the frequencies that the sweep does not contain.
        inverse = sweep.conj() / (power + REGULARIZATION * power.max())
        # Harmonics land at negative times, which are in the second half.
        return fft.irfft(fft.rfft(recording, size) * inverse, size)[: size // 2]


def read_mono(path):
    """Return the sample rate and the first channel, with full scale at 1."""
    sample_rate_hz, samples = wavfile.read(path)
    first = samples if samples.ndim == 1 else samples[:, 0]
    if first.dtype.kind == "f":
        return sample_rate_hz, first.astype(float)
    if first.dtype == np.uint8:
        return sample_rate_hz, (first.astype(float) - 128.0) / 128.0
    return sample_rate_hz, first / -float(np.iinfo(first.dtype).min)


def plot(path):
    sample_rate_hz, recording = read_mono(path)
    measurement = SweepMeasurement(sample_rate_hz)
    response = np.abs(np.fft.rfft(measurement.impulse_response(recording)))
    frequencies = np.fft.rfftfreq(2 * len(response) - 2, 1.0 / sample_rate_hz)
    _, axes = plt.subplots(layout="constrained")
    axes.semilogx(frequencies[1:], 20.0 * np.log10(response[1:] + SILENCE))
    axes.set(
        title="Frequency response",
        xlabel="Frequency [Hz]",
        ylabel="Gain [dB]",
        xlim=(2.0 * measurement.start_hz, measurement.stop_hz),
    )
    axes.grid(which="both")
    plt.show()


def main():
    parser = argparse.ArgumentParser(description="Measure a frequency response with a sine sweep.")
    commands = parser.add_subparsers(dest="command", required=True)
    sweep = commands.add_parser("sweep", help="write the sweep to a WAV file")
    sweep.add_argument("path")
    sweep.add_argument("--sample-rate", type=int, default=SAMPLE_RATE_HZ, help="in Hz")
    commands.add_parser("plot", help="plot the response from a recording").add_argument("path")
    arguments = parser.parse_args()
    if arguments.command == "plot":
        plot(arguments.path)
        return
    samples = SweepMeasurement(arguments.sample_rate).signal()
    wavfile.write(arguments.path, arguments.sample_rate, samples.astype(np.float32))


if __name__ == "__main__":
    main()
