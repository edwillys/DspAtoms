"""Write the reference signals in test/res that the C++ tests compare with.

All but the resampler reference need ngspice.
"""

from pathlib import Path

import jfet
import numpy as np
import opamp
from diode import RESISTANCES_OHM, simulate
from reference_file import write_reference
from resampler import resample

REFERENCE_DIRECTORY = Path(__file__).resolve().parents[1] / "test" / "res"
RESAMPLER_RATIOS = ((2, 1), (2, 3), (4, 3))
SQUARE_PERIOD_SAMPLES = 48  # 1 kHz at 48 kHz.
SQUARE_COUNT = 240


def diode_reference():
    voltage, outputs = simulate()
    names = [f"{resistance} ohm" for resistance in RESISTANCES_OHM]
    return {"input": voltage} | dict(zip(names, outputs, strict=True))


def jfet_reference():
    times, outputs = jfet.simulate()
    return {"time": times} | outputs


def opamp_reference():
    times, outputs = opamp.simulate()
    return {"time": times} | outputs


def resampler_reference():
    is_high = np.arange(SQUARE_COUNT) % SQUARE_PERIOD_SAMPLES < SQUARE_PERIOD_SAMPLES // 2
    square = np.where(is_high, 0.5, -0.5)
    outputs = {f"{up}/{down}": resample(square, up, down) for up, down in RESAMPLER_RATIOS}
    return {"input": square} | outputs


REFERENCES = {
    "Diode.csv": diode_reference,
    "Jfet.csv": jfet_reference,
    "OpAmpStage.csv": opamp_reference,
    "Resampler.csv": resampler_reference,
}


def main():
    REFERENCE_DIRECTORY.mkdir(exist_ok=True)
    for name, make_reference in REFERENCES.items():
        write_reference(REFERENCE_DIRECTORY / name, make_reference())
        print(f"Wrote {REFERENCE_DIRECTORY / name}")


if __name__ == "__main__":
    main()
