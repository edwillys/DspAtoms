"""Compare the diode clipper formula of CAtomDiode with a SPICE simulation of its circuit."""

import matplotlib.pyplot as plt
import numpy as np
import spice
from scipy.special import wrightomega

BOLTZMANN_J_PER_K = 1.380649e-23
ELECTRON_CHARGE_C = 1.602176634e-19
TEMPERATURE_K = 293.15
# The same values as in circuits/diode.cir.
SATURATION_CURRENT_A = 4.352e-9
EMISSION_COEFFICIENT = 1.906
SERIES_RESISTANCE_OHM = 0.6458
EXPONENT_VOLT = EMISSION_COEFFICIENT * BOLTZMANN_J_PER_K * TEMPERATURE_K / ELECTRON_CHARGE_C

RESISTANCES_OHM = (0, 1, 10, 1000, 10000, 100000, 1000000, 10000000)


def maximum_error(resistance_ohm):
    """Return how far clip() can be above the circuit, in volts.

    The formula leaves out the diode that does not conduct. Its current is at most the saturation
    current.
    """
    return SATURATION_CURRENT_A * (resistance_ohm + SERIES_RESISTANCE_OHM)


def clip(voltage, resistance_ohm):
    """Return the output of the atom."""
    offset = SATURATION_CURRENT_A * (resistance_ohm + SERIES_RESISTANCE_OHM)
    driven = np.abs(voltage) + offset
    omega = wrightomega(driven / EXPONENT_VOLT + np.log(offset / EXPONENT_VOLT))
    return np.sign(voltage) * (driven - EXPONENT_VOLT * omega)


def simulate():
    """Return the input voltages and the simulated output for each resistance."""
    return spice.sweep("diode.cir", "resistance", RESISTANCES_OHM)


def main():
    voltage, outputs = simulate()
    _, (curves, errors) = plt.subplots(2, sharex=True, layout="constrained")
    print("Resistance [ohm]  Largest error [mV]")
    for resistance, simulated in zip(RESISTANCES_OHM, outputs, strict=True):
        output = clip(voltage, resistance)
        difference = np.abs(output - simulated) * 1e3
        print(f"{resistance:16}{difference.max():20.4f}")
        curves.plot(voltage, output, label=f"{resistance} ohm")
        errors.plot(voltage, difference)
    curves.set(title="Diode clipper", ylabel="Output [V]")
    curves.legend()
    errors.set(xlabel="Input [V]", ylabel="Error [mV]")
    for axes in (curves, errors):
        axes.grid()
    plt.show()


if __name__ == "__main__":
    main()
