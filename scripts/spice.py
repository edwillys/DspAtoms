"""Run circuit files with ngspice."""

import os
import shutil
import subprocess
import tempfile
from pathlib import Path

import numpy as np

CIRCUIT_DIRECTORY = Path(__file__).resolve().parent / "circuits"
TIMEOUT_SECONDS = 60


def find_ngspice():
    """Return the command from NGSPICE or from the path, or None."""
    # On Windows, ngspice.exe opens a window, and ngspice_con.exe is the one for the command line.
    names = (os.environ.get("NGSPICE"), "ngspice_con", "ngspice")
    return next((tool for name in names if name and (tool := shutil.which(name))), None)


def run_deck(name, text, commands, count):
    """Run the commands on a circuit. Return the tables that they write as 0.txt, 1.txt, ..."""
    ngspice = find_ngspice()
    if ngspice is None:
        raise RuntimeError("ngspice was not found. Add it to the path or set NGSPICE.")
    settings = ["set wr_singlescale", "set numdgt=12"]
    control = "\n".join([".control", *settings, *commands, "quit", ".endc", ".end", ""])
    with tempfile.TemporaryDirectory() as directory:
        deck = Path(directory) / name
        deck.write_text(text.removesuffix(".end\n") + control, encoding="utf-8")
        result = subprocess.run(
            [ngspice, "-b", deck.name],
            cwd=directory,
            capture_output=True,
            text=True,
            timeout=TIMEOUT_SECONDS,
        )
        files = [Path(directory) / f"{index}.txt" for index in range(count)]
        log = result.stdout + result.stderr
        failed = any(word in log.lower() for word in ("error", "aborted"))
        if failed or not all(file.exists() for file in files):
            raise RuntimeError(f"ngspice failed for {name}:\n{log}")
        return [np.loadtxt(file, unpack=True) for file in files]


def sweep(circuit, parameter, values, output="v(out)"):
    """Run the analysis of a circuit file for each value of a parameter.

    Return the swept input and one array of outputs per value.
    """
    text = (CIRCUIT_DIRECTORY / circuit).read_text(encoding="utf-8")
    commands = []
    for index, value in enumerate(values):
        commands += [f"alterparam {parameter}={value}", "reset", "run"]
        # Without old results, a failed run cannot write them again.
        commands += [f"wrdata {index}.txt {output}", "destroy all"]
    tables = run_deck(circuit, text, commands, len(values))
    return tables[0][0], [table[1] for table in tables]
