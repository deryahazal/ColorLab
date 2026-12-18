from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from colorlab.analysis import (_first_crossing, _settled, compute, cycle_variation,
                               experiment_axis, switching, switching_progress, switching_summary)
from colorlab.cli import main
from colorlab.importer import read_series
from colorlab.synthetic import hysteresis_scan, same_at_550, switching_steps

ROOT = Path(__file__).resolve().parent.parent


def analysed(frame: pd.DataFrame):
    series = read_series(frame)
    return series, compute(series)


@pytest.fixture(scope="module")
def example():
    series, results = analysed(switching_steps())
    return series, results, switching(series, results)


def test_crossing_and_settling_are_interpolated():
    t = np.array([0.0, 1.0, 2.0, 3.0])
    assert _first_crossing(t, np.array([0.0, 0.5, 1.0, 1.0]), 0.9) == pytest.approx(1.8)
    assert _first_crossing(t, np.array([0.95, 1.0, 1.0, 1.0]), 0.9) == 0.0
    assert np.isnan(_first_crossing(t, np.array([0.0, 0.2, 0.4, 0.5]), 0.9))
    assert _settled(t, np.array([5.0, 3.0, 0.5, 0.0]), 1.0) == pytest.approx(1.8)
    assert _settled(t, np.array([0.5, 2.0, 0.5, 0.0]), 1.0) == pytest.approx(1 + 1 / 1.5)
    assert _settled(t, np.array([0.5, 0.2, 0.1, 0.0]), 1.0) == 0.0


def test_steps_of_the_example(example):
    series, results, table = example
    # Two cycles of 0 -> 0.8 -> 0 V; the 0 V holds at the start of each cycle are not steps.
    assert len(table) == 4
    assert list(table["direction"]) == ["colouring", "bleaching"] * 2
    assert list(zip(table["from_potential_V"], table["potential_V"])) == [(0, 0.8), (0.8, 0)] * 2
    assert (table["states"] == 20).all() and (table["note"] == "").all()
    assert list(table["t_start_s"]) == [4.0, 44.0, 88.0, 128.0]
    assert table["wavelength_nm"].iloc[0] == 645  # where the transmittance changes most


def test_colour_switches_more_slowly_than_the_single_wavelength(example):
    _, _, table = example
    assert (table["t_dE00_s"] > 2 * table["t_T_s"]).all()
    assert ((table["t_T_s"] < table["t_luminous_s"])
            & (table["t_luminous_s"] < table["t_dE00_s"])
            & (table["t_dE00_s"] <= table["t_settled_s"])).all()
    summary = switching_summary(table)
    assert summary["colouring"]["steps"] == 2 and summary["bleaching"]["steps"] == 2
    assert summary["colouring"]["max_colour_lag_s"] > 10


def test_single_wavelength_t90_matches_the_analytic_value():
    # At 645 nm only the fast species absorbs (A = 0.35 exp(-(5/60)^2)); with first-order
    # growth x = 1 - exp(-t / 2 s), T / T0 = 10**(-A x).
    series, results = analysed(switching_steps(cycles=1, hold_s=20.0, interval_s=0.05))
    table = switching(series, results, wavelength_nm=645)
    A = 0.35 * np.exp(-((5 / 60) ** 2))
    x90 = -np.log10(1 - 0.9 * (1 - 10 ** -A)) / A
    expected = -2.0 * np.log(1 - x90)
    colouring = table[table["direction"] == "colouring"].iloc[0]
    assert colouring["t_T_s"] == pytest.approx(expected, abs=0.02)


def test_fraction_and_settled_limit():
    series, results = analysed(switching_steps(cycles=1))
    t90 = switching(series, results)
    t50 = switching(series, results, fraction=0.5)
    for column in ("t_T_s", "t_luminous_s", "t_dE00_s"):
        assert (t50[column] < t90[column]).all()
    loose = switching(series, results, settled_dE00=100)
    assert (loose["t_settled_s"] == 0).all()
    with pytest.raises(ValueError):
        switching(series, results, fraction=1.0)
    with pytest.raises(ValueError):
        switching(series, results, settled_dE00=0)


def test_progress_runs_from_zero_to_one(example):
    series, results, _ = example
    progress = switching_progress(series, results)
    assert progress["step"].nunique() == 4 and len(progress) == 80
    for _, step in progress.groupby("step"):
        for column in ("progress_T", "progress_luminous", "progress_dE00"):
            assert step[column].iloc[0] == pytest.approx(0, abs=0.01)  # recorded at the switch
            assert step[column].iloc[-1] == pytest.approx(1)
        assert step["dE00_to_end"].iloc[-1] == 0 and (step["t_s"].diff().dropna() > 0).all()


def test_series_without_steps_have_no_switching_time():
    for frame, axis in ((hysteresis_scan(), "potential_V"), (same_at_550(), "time_s")):
        series, results = analysed(frame)
        assert switching(series, results).empty
        assert switching_summary(switching(series, results)) is None
        assert experiment_axis(results) == axis


def test_step_experiments_are_plotted_against_time_and_not_used_as_repeats(example):
    _, results, _ = example
    assert experiment_axis(results) == "time_s"
    assert cycle_variation(results).empty


def test_cli_writes_switching(tmp_path, capsys):
    out = tmp_path / "out"
    assert main(["analyze", str(ROOT / "examples" / "switching_steps.csv"), "--out", str(out),
                 "--report", "--u-noise", "0.2", "--mc-trials", "200"]) == 0
    text = capsys.readouterr().out
    assert "switching time (t90: 90 % of the change" in text
    assert "colouring (median of 2): 3.93 s at 645 nm" in text
    table = pd.read_csv(out / "switching.csv")
    assert len(table) == 4 and {"t_T_s", "t_dE00_s", "t_settled_s"} <= set(table.columns)
    assert len(pd.read_csv(out / "switching_progress.csv")) == 80
    assert not (out / "cycle_variation.csv").exists()
    report = (out / "report.html").read_text(encoding="utf-8")
    assert "Switching time</h3>" in report and "doi:10.1016/j.solmat.2018.04.031" in report
    # References are numbered in the order of the list: uncertainty [10, 11], then this one.
    assert "these end points [12]" in report and "JCGM 101:2008 [10]" in report
    assert "<i>t</i> (s)</th>" in report and "<i>E</i> (V)</th>" in report


def test_cli_switching_options(tmp_path, capsys):
    path = str(ROOT / "examples" / "switching_steps.csv")
    assert main(["analyze", path, "--switch-fraction", "0.5", "--settled-de", "2"]) == 0
    assert "switching time (t50: 50 % of the change" in capsys.readouterr().out
    assert main(["analyze", path, "--switch-fraction", "1.5"]) == 2
    assert "--switch-fraction" in capsys.readouterr().err


def test_switching_figure_renders(example):
    pytest.importorskip("matplotlib")
    from colorlab.core import Settings
    from colorlab.figures import render, switching as figure
    series, results, _ = example
    svg = render(figure(switching_progress(series, results), Settings(), 645.0)).decode()
    assert "T at 645 nm" in svg and "Colouring progress" in svg and "Bleaching progress" in svg


def test_app_shows_switching_time():
    testing = pytest.importorskip("streamlit.testing.v1")
    app = testing.AppTest.from_file(str(ROOT / "app" / "streamlit_app.py"), default_timeout=90)
    app.run()
    assert not any("Switching time" in h.value for h in app.header)
    app.sidebar.selectbox[0].select("switching_steps.csv").run()
    assert not app.exception
    assert any(h.value == "Switching time" for h in app.header)
    assert any("Colouring (median of 2): 3.9 s at 645 nm" in m.value for m in app.markdown)
