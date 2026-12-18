from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from colorlab.analysis import (compute, contrast_wavelength, same_transmittance_pairs,
                               single_wavelength, single_wavelength_summary)
from colorlab.cli import main
from colorlab.core import Settings
from colorlab.export import settings_record
from colorlab.importer import read_series
from colorlab.report import build_report
from colorlab.synthetic import hysteresis_scan, same_at_550

ROOT = Path(__file__).resolve().parent.parent


def analysed(frame: pd.DataFrame):
    series = read_series(frame)
    return series, compute(series)


def test_same_at_550nm_has_no_contrast_but_a_colour_change():
    series, results = analysed(same_at_550())
    table = single_wavelength(series, results, 550)
    assert np.allclose(table["T_percent"], 50) and np.allclose(table["dT_percent"], 0)
    assert np.allclose(table["dA"], 0) and not (np.signbit(table["dA"])).any()  # no "-0"
    summary = single_wavelength_summary(table, results)
    assert summary["same_T_pairs"] == 36  # every pair of the nine states
    last = results.loc[results["state_id"] == "s09", "dE00"].iloc[0]
    assert summary["same_T_max_dE00"] == pytest.approx(last)  # first vs last state
    assert {summary["same_T_state_a"], summary["same_T_state_b"]} == {"s01", "s09"}
    assert round(summary["same_T_max_dE00"], 1) == 18.8  # the number in the README
    assert summary["order_pairs"] == 0  # |dT| is the same for all, nothing to order


def test_automatic_wavelength_is_the_largest_change_from_the_reference():
    series, results = analysed(same_at_550())
    wl = series.profile.wavelengths
    T = np.stack([series.spectra[s] for s in results["state_id"]])
    expected = wl[np.argmax(np.abs(T - T[0]).max(axis=0))]
    assert contrast_wavelength(series, results) == expected == 780
    table = single_wavelength(series, results)
    assert (table["wavelength_nm"] == 780).all()
    summary = single_wavelength_summary(table, results)
    assert summary["same_T_pairs"] == 0
    assert summary["ordered_differently"] == 0  # monotonic series: both orders agree


def test_values_come_from_the_measured_spectrum():
    series, results = analysed(same_at_550())
    table = single_wavelength(series, results, 552)
    m = series.measured["s09"].sort_values("wavelength_nm")
    expected = np.interp(552, m["wavelength_nm"], m["T"])
    row = table[table["state_id"] == "s09"].iloc[0]
    assert row["T_percent"] == pytest.approx(100 * expected)
    assert row["note"] == "interpolated between 550 and 555 nm"
    ref = table[table["state_id"] == "s01"].iloc[0]
    assert row["dT_percent"] == pytest.approx(row["T_percent"] - ref["T_percent"])
    assert row["dA"] == pytest.approx(-np.log10(row["T_percent"] / ref["T_percent"]))
    assert (single_wavelength(series, results, 550)["note"] == "").all()


def test_wavelength_outside_the_measurement_gives_no_values():
    series, results = analysed(same_at_550())
    table = single_wavelength(series, results, 800)
    assert table["T_percent"].isna().all()
    assert table["note"].str.contains("outside the measured range").all()
    assert single_wavelength_summary(table, results) is None


def test_order_disagreement_matches_a_direct_count():
    series, results = analysed(hysteresis_scan())
    table = single_wavelength(series, results, 600)
    summary = single_wavelength_summary(table, results, 1.0)
    size, de = table["dT_percent"].abs().to_numpy(), table["dE00"].to_numpy()
    compared = opposite = 0
    for a in range(len(table)):
        for b in range(a + 1, len(table)):
            if abs(size[a] - size[b]) > 1.0:
                compared += 1
                opposite += (size[a] - size[b]) * (de[a] - de[b]) < 0
    assert summary["order_pairs"] == compared and summary["ordered_differently"] == opposite
    assert opposite > 0  # the intermediate species changes colour, not T at 600 nm


def test_same_transmittance_pairs_respect_the_threshold():
    series, results = analysed(hysteresis_scan(cycles=2, noise_T=0.002, seed=1))
    table = single_wavelength(series, results, 600)
    for threshold in (0.5, 1.0, 3.0):
        pairs = same_transmittance_pairs(table, results, threshold)
        assert (np.abs(pairs["T_a_percent"] - pairs["T_b_percent"]) <= threshold).all()
        assert pairs["dE00"].is_monotonic_decreasing
    assert (len(same_transmittance_pairs(table, results, 0.5))
            < len(same_transmittance_pairs(table, results, 3.0)))


def test_states_not_compared_with_the_reference_are_left_out():
    frame = same_at_550()
    frame.loc[frame["state_id"] == "s05", "optical_reference"] = "bare ITO"
    series, results = analysed(frame)
    table = single_wavelength(series, results, 550)
    assert "s05" not in set(table["state_id"]) and len(table) == 8


def test_cli_writes_single_wavelength(tmp_path, capsys):
    path = tmp_path / "scan.csv"
    same_at_550().to_csv(path, index=False)
    out = tmp_path / "out"
    assert main(["analyze", str(path), "--wavelength", "550", "--out", str(out)]) == 0
    printed = capsys.readouterr().out
    assert "single wavelength vs colour at 550 nm (given; eye sensitivity 99 % of its peak)" in printed
    assert "36 pairs of states have the same T within 1 %T" in printed
    table = pd.read_csv(out / "single_wavelength.csv")
    assert len(table) == 9 and (table["wavelength_nm"] == 550).all()
    assert main(["analyze", str(path), "--wavelength", "900"]) == 0
    assert "no transmittance at 900 nm" in capsys.readouterr().out


def test_report_has_a_single_wavelength_section():
    series, results = analysed(same_at_550())
    record = settings_record(series, Settings(), results)
    html = build_report(series, Settings(), results, record=record,
                        contrast=single_wavelength(series, results, 550), wavelength_given=True,
                        figures=False)
    assert "Single wavelength and colour" in html and "chosen for this analysis" in html
    assert "36 pairs of states had the same transmittance at 550 nm" in html
    assert "differ in colour by up to Δ<i>E</i><sub>00</sub> = 18.82" in html  # summary
    plain = build_report(series, Settings(), results, record=record, figures=False)
    assert "Single wavelength" not in plain


def test_figure_labels_each_potential_once():
    pytest.importorskip("matplotlib")
    from colorlab import figures
    series, results = analysed(hysteresis_scan(cycles=3))
    fig = figures.single_wavelength(single_wavelength(series, results, 600), results)
    labels = [t.get_text() for t in fig.axes[0].texts if t.get_text()]
    assert sorted(labels) == ["0", "0.2", "0.4", "0.6", "0.8"]
    figures.render(fig, "svg")


def test_streamlit_app_shows_single_wavelength():
    testing = pytest.importorskip("streamlit.testing.v1")
    pytest.importorskip("plotly")
    app = testing.AppTest.from_file(str(ROOT / "app" / "streamlit_app.py"), default_timeout=60)
    app.run()
    app.sidebar.selectbox[0].select("same_at_550nm.csv").run()
    assert not app.exception
    assert any("where the transmittance changes most" in m.value for m in app.markdown)
    app.number_input[0].set_value(550.0).run()
    assert not app.exception
    assert any("36 pairs of states have the same transmittance within 1 %T" in m.value
               for m in app.markdown)


def test_eye_sensitivity_follows_ybar():
    import colour
    from colorlab.analysis import percent_of_peak
    from colorlab.core import OBSERVER, OBSERVER_10, eye_sensitivity
    assert eye_sensitivity(555) == pytest.approx(1.0)
    assert eye_sensitivity(557, OBSERVER_10) == pytest.approx(1.0)
    ybar = colour.MSDS_CMFS[OBSERVER]
    assert eye_sensitivity(395) == pytest.approx(ybar[395][1] / ybar[555][1])
    assert eye_sensitivity(395.5) == pytest.approx((ybar[395][1] + ybar[396][1]) / 2)
    assert eye_sensitivity(900) == 0.0
    assert percent_of_peak(0.5678) == "57 %" and percent_of_peak(0.000222) == "0.022 %"


def _violet_band_table(path):
    """A film whose strongest change is a narrow band at 395 nm, with a weaker visible band."""
    wl = np.arange(380, 781, 5)
    band = lambda centre, width: np.exp(-0.5 * ((wl - centre) / width) ** 2)
    coloured = 0.8 * 10 ** -(1.6 * band(395, 8) + 0.5 * band(605, 50))
    pd.DataFrame({"Wavelength (nm)": wl, "0 V": np.full(wl.size, 80.0),
                  "-2 V": 100 * coloured}).to_csv(path, index=False)
    return path


def test_note_when_the_automatic_wavelength_is_almost_invisible(tmp_path, capsys):
    path = _violet_band_table(tmp_path / "violet.csv")
    args = ["analyze", str(path), "--layout", "shared", "--unit", "percent",
            "--optical-reference", "air"]
    assert main(args + ["--out", str(tmp_path / "out"), "--report"]) == 0
    out = capsys.readouterr().out
    assert "at 395 nm (largest transmittance change from the reference; eye sensitivity" in out
    assert "note: the eye is almost blind at 395 nm" in out
    report = (tmp_path / "out" / "report.html").read_text(encoding="utf-8")
    assert "The eye is almost blind there" in report
    assert main(args + ["--wavelength", "395"]) == 0
    out = capsys.readouterr().out
    assert "(given; eye sensitivity" in out and "almost blind" not in out
    assert main(args + ["--wavelength", "605"]) == 0
    assert "almost blind" not in capsys.readouterr().out


def test_summary_gives_eye_sensitivity_for_the_observer():
    from colorlab.core import OBSERVER_10, eye_sensitivity
    series, results = analysed(same_at_550())
    table = single_wavelength(series, results, 550)
    assert single_wavelength_summary(table, results)["eye_sensitivity"] == pytest.approx(
        eye_sensitivity(550))
    ten = single_wavelength_summary(table, results, observer=OBSERVER_10)
    assert ten["eye_sensitivity"] == pytest.approx(eye_sensitivity(550, OBSERVER_10))
