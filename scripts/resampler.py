"""Design the filters of CResampler with SciPy and plot their responses."""

import matplotlib.pyplot as plt
import numpy as np
from scipy import signal

# The specification in Resampler.cpp. Band edges are fractions of the lower sample rate.
PASSBAND_EDGE = 0.4535
STOPBAND_EDGE = 0.5
STOPBAND_DB = 104.0
RATIOS = ((2, 1), (3, 1), (4, 1), (3, 2), (4, 3), (1, 2), (1, 3), (1, 4), (2, 3), (3, 4))


def design_filter(up, down):
    """Return the filter for a reduced ratio, at the common multiple of both sample rates."""
    factor = max(up, down)
    width = (STOPBAND_EDGE - PASSBAND_EDGE) / factor
    needed = (STOPBAND_DB - 8.0) / (2.285 * 2.0 * np.pi) / width / 2.0
    # Makes the latency a whole number of samples at both rates.
    half_length = up * down * int(np.ceil(needed / (up * down)))
    window = ("kaiser", signal.kaiser_beta(STOPBAND_DB))
    cutoff = (PASSBAND_EDGE + STOPBAND_EDGE) / 2.0 / factor
    return up * signal.firwin(2 * half_length + 1, cutoff, window=window, fs=1.0)


def resample(samples, up, down):
    """Return the output of CResampler, including its latency."""
    count = -(-len(samples) * up // down)
    return signal.upfirdn(design_filter(up, down), samples, up, down)[:count]


def main():
    _, axes = plt.subplots(layout="constrained")
    for up, down in RATIOS:
        factor = max(up, down)
        frequencies, response = signal.freqz(design_filter(up, down) / up, worN=1 << 15, fs=factor)
        level = 20.0 * np.log10(np.abs(response) + 1e-10)
        ripple = np.abs(level[frequencies <= PASSBAND_EDGE]).max()
        stopband = level[frequencies >= STOPBAND_EDGE].max()
        print(f"{up}/{down}: passband ripple {ripple:.6f} dB, stopband {stopband:.1f} dB")
        axes.plot(frequencies, level, label=f"{up}/{down}")
    axes.set(
        title="Resampler filters",
        xlabel="Frequency / lower sample rate",
        ylabel="Level [dB]",
        xlim=(0.4, 0.6),
    )
    axes.grid()
    axes.legend()
    plt.show()


if __name__ == "__main__":
    main()
