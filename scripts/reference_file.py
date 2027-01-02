"""Files with one column per signal, which the C++ tests read with test/ReferenceFile.h."""

import csv
from itertools import zip_longest

import numpy as np

DECIMALS = 9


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
