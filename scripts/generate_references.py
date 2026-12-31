"""Write the reference signals in test/res that the C++ tests compare with.

The diode and JFET references need ngspice.
"""

import csv
from itertools import zip_longest
from pathlib import Path

import jfet
import numpy as np
from diode import RESISTANCES_OHM, simulate
from resampler import resample

REFERENCE_DIRECTORY = Path(__file__).resolve().parents[1] / "test" / "res"
DECIMALS = 9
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


def resampler_reference():
    is_high = np.arange(SQUARE_COUNT) % SQUARE_PERIOD_SAMPLES < SQUARE_PERIOD_SAMPLES // 2
    square = np.where(is_high, 0.5, -0.5)
    outputs = {f"{up}/{down}": resample(square, up, down) for up, down in RESAMPLER_RATIOS}
    return {"input": square} | outputs


def write_reference(path, signals):
    """Write one column per signal. Shorter signals end with empty cells."""
    # Adding zero turns -0 into 0.
    columns = [
        [f"{sample:.9g}" for sample in np.round(samples, DECIMALS) + 0.0]
        for samples in signals.values()
    ]
    with path.open("w", encoding="utf-8", newline="") as file:
        writer = csv.writer(file, lineterminator="\n")
        writer.writerow(signals)
        writer.writerows(zip_longest(*columns, fillvalue=""))


def read_reference(path):
    with path.open(encoding="utf-8", newline="") as file:
        names, *rows = csv.reader(file)
    columns = zip(*rows, strict=True)
    return {
        name: np.array([float(cell) for cell in column if cell])
        for name, column in zip(names, columns, strict=True)
    }


REFERENCES = {
    "Diode.csv": diode_reference,
    "Jfet.csv": jfet_reference,
    "Resampler.csv": resampler_reference,
}


def main():
    REFERENCE_DIRECTORY.mkdir(exist_ok=True)
    for name, make_reference in REFERENCES.items():
        write_reference(REFERENCE_DIRECTORY / name, make_reference())
        print(f"Wrote {REFERENCE_DIRECTORY / name}")


if __name__ == "__main__":
    main()
