import measure
import numpy as np
import pytest
import spice
from diode import RESISTANCES_OHM, clip
from generate_references import REFERENCE_DIRECTORY, REFERENCES
from reference_file import read_reference
from resampler import PASSBAND_EDGE, RATIOS, STOPBAND_EDGE, design_filter
from scipy import signal
from scipy.io import wavfile

needs_ngspice = pytest.mark.skipif(spice.find_ngspice() is None, reason="needs ngspice")


@pytest.mark.parametrize(
    ("name", "tolerance"),
    [
        # Versions of ngspice use slightly different physical constants.
        pytest.param("Diode.csv", 5e-6, marks=needs_ngspice),
        pytest.param("Jfet.csv", 1e-3, marks=needs_ngspice),
        pytest.param("OpAmpStage.csv", 1e-3, marks=needs_ngspice),
        ("Resampler.csv", 1e-9),
    ],
)
def test_reference_files_are_up_to_date(name, tolerance):
    stored = read_reference(REFERENCE_DIRECTORY / name)
    expected = REFERENCES[name]()
    assert stored.keys() == expected.keys()
    for signal_name, samples in expected.items():
        np.testing.assert_allclose(stored[signal_name], samples, rtol=0, atol=tolerance)


@needs_ngspice
def test_failed_simulations_are_reported():
    with pytest.raises(RuntimeError, match="ngspice failed"):
        spice.sweep("diode.cir", "unknown", [1.0])
    with pytest.raises(RuntimeError, match="ngspice failed"):
        spice.sweep("diode.cir", "resistance", [1.0], output="v(unknown)")


@needs_ngspice
def test_simulations_that_stop_early_are_reported(monkeypatch, tmp_path):
    text = (spice.CIRCUIT_DIRECTORY / "opamp.cir").read_text(encoding="utf-8")
    assert "inverting 1e6" in text
    (tmp_path / "opamp.cir").write_text(text.replace("inverting 1e6", "inverting 1e9"))
    monkeypatch.setattr(spice, "CIRCUIT_DIRECTORY", tmp_path)
    with pytest.raises(RuntimeError, match="ngspice failed"):
        spice.sweep("opamp.cir", "feedback", [47000])


def test_diode_formula_stays_near_the_circuit():
    stored = read_reference(REFERENCE_DIRECTORY / "Diode.csv")
    voltage = stored.pop("input")
    for resistance, simulated in zip(RESISTANCES_OHM, stored.values(), strict=True):
        np.testing.assert_allclose(clip(voltage, resistance), simulated, rtol=0, atol=4e-4)


@pytest.mark.parametrize(("up", "down"), RATIOS)
def test_resampler_filter_meets_its_specification(up, down):
    factor = max(up, down)
    frequencies, response = signal.freqz(design_filter(up, down) / up, worN=1 << 14, fs=factor)
    level = 20.0 * np.log10(np.abs(response) + 1e-15)
    assert np.abs(level[frequencies <= PASSBAND_EDGE]).max() < 0.001
    assert level[frequencies >= STOPBAND_EDGE].max() < -100.0


def test_spectrum_reads_the_level_of_a_sine():
    sine = 0.5 * np.sin(2.0 * np.pi * 1000.0 * np.arange(4800) / 48000.0)
    frequencies, levels = measure.spectrum_db(sine, 48000.0, np.hanning(4800))
    assert frequencies[levels.argmax()] == 1000.0
    assert levels.max() == pytest.approx(-6.02, abs=0.01)
    with pytest.raises(ValueError):
        measure.spectrum_db(sine, 48000.0, np.ones(10))


@pytest.mark.parametrize("sample_rate", [44100, 96000])
def test_sweep_measures_a_filter(sample_rate):
    sections = signal.butter(4, 500.0, "highpass", fs=sample_rate, output="sos")
    measurement = measure.SweepMeasurement(sample_rate)
    impulse = measurement.impulse_response(signal.sosfilt(sections, measurement.signal()))
    frequencies = np.array([100.0, 300.0, 500.0, 1000.0, 5000.0, 15000.0])
    _, expected = signal.sosfreqz(sections, frequencies, fs=sample_rate)
    _, measured = signal.freqz(impulse, worN=frequencies, fs=sample_rate)
    np.testing.assert_allclose(
        20.0 * np.log10(np.abs(measured)), 20.0 * np.log10(np.abs(expected)), atol=0.01
    )


def test_sweep_ignores_harmonics():
    measurement = measure.SweepMeasurement()
    sweep = measurement.signal()
    impulse = measurement.impulse_response(sweep + 0.1 * sweep**2)
    _, measured = signal.freqz(impulse, worN=[100.0, 1000.0, 5000.0], fs=48000)
    np.testing.assert_allclose(np.abs(measured), 1.0, atol=0.003)


@pytest.mark.parametrize("dtype", [np.int16, np.int32, np.float32])
def test_recordings_are_read_at_full_scale(tmp_path, dtype):
    scale = 1.0 if dtype is np.float32 else -float(np.iinfo(dtype).min)
    path = tmp_path / "recording.wav"
    left = np.array([0.0, 0.5, -1.0])
    wavfile.write(path, 48000, (np.stack([left, -0.5 * left], axis=1) * scale).astype(dtype))
    sample_rate, samples = measure.read_mono(path)
    assert sample_rate == 48000
    np.testing.assert_allclose(samples, left)
