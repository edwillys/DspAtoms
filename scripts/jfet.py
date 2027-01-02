"""Simulate the JFET amplifier of CAtomJfet with SPICE, and plot its output."""

import matplotlib.pyplot as plt
import spice

# Peak of the 1 kHz input. The highest ones cut the channel off and make the gate conduct.
AMPLITUDES_VOLT = (0.1, 1.0, 3.0, 10.0)
BYPASS_FARAD = 1e-6


def simulate():
    """Return the times and the simulated output for each amplitude and with a bypass capacitor."""
    times, outputs = spice.sweep("jfet.cir", "amplitude", AMPLITUDES_VOLT)
    _, bypassed = spice.sweep("jfet.cir", "bypass", [BYPASS_FARAD])
    signals = {f"{amplitude} V": output for amplitude, output in zip(AMPLITUDES_VOLT, outputs)}
    return times, signals | {"bypassed": bypassed[0]}


def main():
    times, signals = simulate()
    _, axes = plt.subplots(layout="constrained")
    for name, output in signals.items():
        axes.plot(times * 1e3, output, label=name)
    axes.set(title="JFET amplifier", xlabel="Time [ms]", ylabel="Output [V]")
    axes.legend()
    axes.grid()
    plt.show()


if __name__ == "__main__":
    main()
