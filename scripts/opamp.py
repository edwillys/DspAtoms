"""Simulate the op-amp stage of CAtomOpAmpStage with SPICE, and plot its output."""

import matplotlib.pyplot as plt
import spice

RESISTANCES_OHM = (1000, 47000, 500000)
NO_DIODES = 1e6  # An emission coefficient this high leaves the diodes out.


def simulate():
    """Return the times and the output for each feedback resistor, and one without diodes."""
    times, outputs = spice.sweep("opamp.cir", "feedback", RESISTANCES_OHM)
    _, linear = spice.sweep("opamp.cir", "emission", [NO_DIODES])
    signals = {f"{ohm} ohm": output for ohm, output in zip(RESISTANCES_OHM, outputs, strict=True)}
    return times, signals | {"linear": linear[0]}


def main():
    times, signals = simulate()
    _, axes = plt.subplots(layout="constrained")
    for name, output in signals.items():
        axes.plot(times * 1e3, output, label=name)
    axes.set(title="Op-amp stage", xlabel="Time [ms]", ylabel="Output [V]")
    axes.legend()
    axes.grid()
    plt.show()


if __name__ == "__main__":
    main()
