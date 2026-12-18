import json
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from colorlab.analysis import (Uncertainty, _draw, compute, cycle_variation, hysteresis_pairs,
                               uncertainty, uncertainty_summary)
from colorlab.cli import main
from colorlab.core import Settings, tables
from colorlab.export import settings_record
from colorlab.importer import read_series
from colorlab.report import build_report
from colorlab.synthetic import GRID_1NM, hysteresis_scan, same_at_550

ROOT = Path(__file__).resolve().parent.parent
SETTINGS = Settings()


def analysed(frame: pd.DataFrame):
    series = read_series(frame)
    return series, compute(series)


def test_uncertainty_values_are_checked():
    with pytest.raises(ValueError):
        Uncertainty(noise_percent=-0.1)
    with pytest.raises(ValueError):
        Uncertainty(wavelength_nm=float("nan"))
    with pytest.raises(ValueError):
        Uncertainty(noise_percent=0.1, trials=10)
    assert not Uncertainty().active and Uncertainty(scale_percent=0.1).active


def test_nothing_is_computed_without_a_stated_uncertainty():
    series, results = analysed(same_at_550())
    table = uncertainty(series, results, SETTINGS, Uncertainty())
    assert table.empty and uncertainty_summary(table, Uncertainty()) is None


@pytest.mark.parametrize("wavelengths", [None, GRID_1NM])
def test_unperturbed_draw_reproduces_the_resampled_spectra(wavelengths):
    frame = hysteresis_scan() if wavelengths is None else hysteresis_scan(wavelengths=wavelengths)
    series, results = analysed(frame)
    ids = series.computable
    measured = [(series.measured[s]["wavelength_nm"].to_numpy(float),
                 series.measured[s]["T"].to_numpy(float)) for s in ids]
    drawn = _draw(measured, SETTINGS.profile.wavelengths, np.zeros(3), Uncertainty(),
                  np.random.default_rng(0))
    assert np.allclose(drawn, np.stack([series.spectra[s] for s in ids]), atol=1e-12, rtol=0)


def _weights() -> np.ndarray:
    """Y/100 = sum(w * T) on the 5 nm grid; the weights sum to 1."""
    cmfs, illuminant = tables(SETTINGS)
    w = illuminant * cmfs[:, 1]
    return w / w.sum()


def test_luminous_transmittance_uncertainty_matches_the_analytic_value():
    # Y is linear in T, so u(Y/100) is known exactly for each component on its own.
    series, results = analysed(same_at_550())
    tau = results["luminous_T"].to_numpy()
    w = _weights()
    for u, expected in (
            (Uncertainty(offset_percent=0.5, trials=4000), np.full(len(tau), 0.005)),
            (Uncertainty(scale_percent=1.0, trials=4000), 0.01 * tau),
            (Uncertainty(noise_percent=0.5, trials=4000),
             np.full(len(tau), 0.005 * np.sqrt((w ** 2).sum())))):
        table = uncertainty(series, results, SETTINGS, u)
        assert np.allclose(table["u_luminous_T"], expected, rtol=0.05), u


def test_independent_noise_averages_out_but_an_offset_does_not():
    series, results = analysed(same_at_550())
    noise = uncertainty(series, results, SETTINGS, Uncertainty(noise_percent=0.5, trials=2000))
    offset = uncertainty(series, results, SETTINGS, Uncertainty(offset_percent=0.5, trials=2000))
    assert (noise["u_L*"] < offset["u_L*"] / 4).all()


def test_results_are_reproducible_and_stable_across_seeds():
    series, results = analysed(hysteresis_scan())
    u = Uncertainty(noise_percent=0.2, offset_percent=0.1, scale_percent=0.3,
                    wavelength_nm=0.2, trials=4000)
    first = uncertainty(series, results, SETTINGS, u)
    again = uncertainty(series, results, SETTINGS, u)
    pd.testing.assert_frame_equal(first, again)
    other = uncertainty(series, results, SETTINGS, Uncertainty(**{**u.__dict__, "seed": 7}))
    for column in ("u_L*", "u_a*", "u_b*", "same_state_dE00_95"):
        assert np.allclose(first[column], other[column], rtol=0.08), column
    assert not np.array_equal(first["u_L*"], other["u_L*"])


def test_table_contents():
    series, results = analysed(hysteresis_scan())
    u = Uncertainty(noise_percent=0.2, offset_percent=0.1, trials=2000)
    table = uncertainty(series, results, SETTINGS, u)
    assert len(table) == len(series.computable)
    pd.testing.assert_series_equal(table["L*"], results["L*"].reset_index(drop=True))
    reference = table["note"] == "reference state"
    assert reference.sum() == 1 and table.loc[reference, "u_dE00"].isna().all()
    far = table[~reference & (table["dE00"] > 1)]
    assert len(far) and ((far["dE00_low"] <= far["dE00"]) & (far["dE00"] <= far["dE00_high"])).all()
    assert (table["same_state_dE00_95"] > 0).all()


def test_a_shared_wavelength_shift_does_not_separate_two_measurements_of_one_state():
    series, results = analysed(hysteresis_scan())
    table = uncertainty(series, results, SETTINGS, Uncertainty(wavelength_nm=0.5, trials=500))
    assert np.allclose(table["same_state_dE00_95"], 0)
    assert (table["u_L*"] > 0).any()


def test_summary_counts_differences_within_the_uncertainty():
    series, results = analysed(hysteresis_scan(cycles=3, noise_T=0.001))
    pairs, repeat = hysteresis_pairs(results), cycle_variation(results)
    u = Uncertainty(noise_percent=0.3, offset_percent=0.2, trials=1000)
    table = uncertainty(series, results, SETTINGS, u)
    summary = uncertainty_summary(table, u, pairs, repeat)
    limit = table.set_index("state_id")["same_state_dE00_95"]
    expected = sum(d <= max(limit[f], limit[r]) for f, r, d in
                   zip(pairs["forward_state"], pairs["reverse_state"], pairs["dE00"]))
    assert summary["pairs_judged"] == len(pairs) and summary["pairs_within"] == expected
    expected = sum(d <= max(limit[s] for s in states.split(";")) for states, d in
                   zip(repeat["states"], repeat["max_dE00"]))
    assert summary["repeat_groups"] == len(repeat) and summary["repeat_within"] == expected
    assert summary["same_state_dE00_95_max"] == pytest.approx(limit.max())
    assert summary["trials"] == 1000 and summary == uncertainty_summary(table, u.to_dict(), pairs,
                                                                        repeat)


def test_cli_writes_uncertainty(tmp_path, capsys):
    path = ROOT / "examples" / "hysteresis_scan_3cycles.csv"
    out = tmp_path / "out"
    assert main(["analyze", str(path), "--u-noise", "0.2", "--u-offset", "0.1",
                 "--mc-trials", "500", "--out", str(out), "--report"]) == 0
    text = capsys.readouterr().out
    assert "measurement uncertainty (Monte Carlo, 500 trials, seed 0" in text
    assert "forward/reverse differences are within that" in text
    table = pd.read_csv(out / "uncertainty.csv")
    assert {"u_L*", "dE00_low", "same_state_dE00_95"} <= set(table.columns)
    record = json.loads((out / "settings.json").read_text(encoding="utf-8"))
    assert record["uncertainty"]["noise_percent"] == 0.2 and record["uncertainty"]["trials"] == 500
    report = (out / "report.html").read_text(encoding="utf-8")
    assert "3.2 Measurement uncertainty" in report and "JCGM 101:2008 [10]" in report
    assert "doi:10.25039/TR.198SP2.2018" in report
    assert "(Section 3.3)" in report  # cycle-to-cycle variation moved down by one


def test_cli_without_uncertainty_writes_no_table(tmp_path):
    out = tmp_path / "out"
    assert main(["analyze", str(ROOT / "examples" / "hysteresis_scan.csv"), "--out",
                 str(out), "--report"]) == 0
    assert not (out / "uncertainty.csv").exists()
    report = (out / "report.html").read_text(encoding="utf-8")
    assert "Measurement uncertainty" not in report and "JCGM 101" not in report
    assert "uncertainty" not in json.loads((out / "settings.json").read_text(encoding="utf-8"))


def test_cli_rejects_a_negative_uncertainty(capsys):
    assert main(["analyze", str(ROOT / "examples" / "hysteresis_scan.csv"),
                 "--u-noise", "-1"]) == 2
    assert "zero or positive" in capsys.readouterr().err


def test_report_needs_the_settings_of_the_uncertainty():
    series, results = analysed(hysteresis_scan())
    u = Uncertainty(noise_percent=0.2, trials=200)
    table = uncertainty(series, results, SETTINGS, u)
    with pytest.raises(ValueError, match="uncertainty settings"):
        build_report(series, SETTINGS, results, record=settings_record(series, SETTINGS, results),
                     uncertainty=table, figures=False)
    html = build_report(series, SETTINGS, results, figures=False, uncertainty=table,
                        record=settings_record(series, SETTINGS, results,
                                               uncertainty=u.to_dict()))
    assert "0.2 percentage points of random noise" in html and "200 trials" in html


def test_hysteresis_figure_shows_the_uncertainty():
    pytest.importorskip("matplotlib")
    from colorlab.figures import hysteresis, render
    series, results = analysed(hysteresis_scan())
    table = uncertainty(series, results, SETTINGS, Uncertainty(noise_percent=0.2, trials=200))
    svg = render(hysteresis(hysteresis_pairs(results), table)).decode("utf-8")
    assert "measurement uncertainty (95 %)" in svg


def test_app_computes_the_uncertainty():
    testing = pytest.importorskip("streamlit.testing.v1")
    app = testing.AppTest.from_file(str(ROOT / "app" / "streamlit_app.py"), default_timeout=90)
    app.run()
    assert not app.exception
    assert not any("Two measurements of the same state" in m.value for m in app.markdown)
    app.number_input(key="u_noise").set_value(0.2).run()
    app.select_slider(key="u_trials").set_value(1_000).run()
    assert not app.exception
    assert any("Two measurements of the same state would differ by up to" in m.value
               for m in app.markdown)
