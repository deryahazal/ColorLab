import numpy as np
import pandas as pd
import pytest

from colorlab.analysis import (compute, hysteresis_pairs, hysteresis_summary, cycle_variation,
                               cycle_variation_summary)
from colorlab.cli import main
from colorlab.export import settings_record
from colorlab.importer import read_series
from colorlab.report import build_report
from colorlab.synthetic import hysteresis_scan


def results_of(frame: pd.DataFrame) -> pd.DataFrame:
    return compute(read_series(frame))


@pytest.fixture(scope="module")
def three_cycles():
    return results_of(hysteresis_scan(cycles=3, noise_T=0.002, seed=1))


def test_single_scan_has_no_repeats():
    results = results_of(hysteresis_scan())
    repeat = cycle_variation(results)
    assert repeat.empty and cycle_variation_summary(repeat) is None
    pairs = hysteresis_pairs(results)
    assert pairs["cycle_variation_dE00"].isna().all()
    summary = hysteresis_summary(pairs)
    assert summary["judged"] == 0 and summary["exceeding"] == 0


def test_cycles_of_one_film_are_repeats(three_cycles):
    repeat = cycle_variation(three_cycles)
    # 0, 0.2, 0.4, 0.6 V on both branches, 0.8 V (turning point) only forward
    assert len(repeat) == 9
    assert (repeat["runs"] == 3).all() and (repeat["comparisons"] == 3).all()
    assert (repeat["max_dE00"] >= repeat["mean_dE00"]).all()
    assert (repeat["max_dE00"] < 1).all()  # 0.2 %T noise
    row = repeat[(repeat["branch"] == "forward") & (repeat["potential_V"] == 0.4)].iloc[0]
    assert row["states"] == "c1_f03;c2_f12;c3_f21"
    summary = cycle_variation_summary(repeat)
    assert summary["groups"] == 9 and summary["comparisons"] == 27
    assert summary["max_dE00"] == pytest.approx(repeat["max_dE00"].max())


def test_repeat_limit_is_the_largest_difference_at_that_potential(three_cycles):
    repeat = cycle_variation(three_cycles)
    pairs = hysteresis_pairs(three_cycles)
    for _, pair in pairs.iterrows():
        here = repeat[repeat["potential_V"] == pair["potential_V"]]
        assert set(here["branch"]) == {"forward", "reverse"}
        assert pair["cycle_variation_dE00"] == pytest.approx(here["max_dE00"].max())
        assert pair["ratio_to_cycle_variation"] == pytest.approx(pair["dE00"] / pair["cycle_variation_dE00"])
        assert pair["exceeds_cycle_variation"] == (pair["dE00"] > pair["cycle_variation_dE00"])
    summary = hysteresis_summary(pairs)
    assert summary["pairs"] == summary["judged"] == summary["exceeding"] == 12


def test_identical_cycles_differ_by_nothing():
    repeat = cycle_variation(results_of(hysteresis_scan(cycles=2)))
    assert np.allclose(repeat["max_dE00"], 0, atol=1e-9)


def test_no_hysteresis_is_not_mistaken_for_one():
    results = results_of(hysteresis_scan(cycles=3, noise_T=0.005, seed=3, lag_V=0,
                                         intermediate=0))
    summary = hysteresis_summary(hysteresis_pairs(results))
    assert summary["judged"] == 12
    assert summary["exceeding"] < summary["judged"]  # differences are only noise
    assert summary["max_dE00"] < 2


def test_replicates_within_one_cycle_are_repeats():
    a = hysteresis_scan(noise_T=0.002, seed=1).assign(replicate_id="r1")
    b = hysteresis_scan(noise_T=0.002, seed=2).assign(replicate_id="r2")
    b["state_id"] = "r2_" + b["state_id"]
    b["sequence"] += a["sequence"].max()
    results = results_of(pd.concat([a, b], ignore_index=True))
    repeat = cycle_variation(results)
    assert len(repeat) == 9 and (repeat["runs"] == 2).all()
    pairs = hysteresis_pairs(results)
    assert len(pairs) == 8  # 4 per replicate, never across replicates
    assert all(f[:3] == r[:3] for f, r in zip(pairs["forward_state"], pairs["reverse_state"]))


def two_specimens() -> pd.DataFrame:
    a = hysteresis_scan().assign(specimen_id="A")
    b = hysteresis_scan(lag_V=0, intermediate=0).assign(specimen_id="B")
    b["state_id"] = "B_" + b["state_id"]
    b["sequence"] += a["sequence"].max()
    return pd.concat([a, b], ignore_index=True)


def test_different_specimens_are_not_repeats():
    assert cycle_variation(results_of(two_specimens())).empty


def test_pairs_stay_within_one_specimen():
    pairs = hysteresis_pairs(results_of(two_specimens()))
    assert len(pairs) == 8
    for f, r in zip(pairs["forward_state"], pairs["reverse_state"]):
        assert f.startswith("B_") == r.startswith("B_")
    specimen_b = pairs[pairs["forward_state"].str.startswith("B_")]
    assert np.allclose(specimen_b["dE00"], 0, atol=1e-9)  # B has no hysteresis


def test_different_optical_reference_is_not_a_repeat():
    df = hysteresis_scan(cycles=2)
    df.loc[df["cycle"] == 2, "optical_reference"] = "bare ITO"
    assert cycle_variation(results_of(df)).empty


def test_potentials_within_tolerance_are_grouped():
    df = hysteresis_scan(cycles=2)
    df.loc[df["state_id"] == "c2_f12", "potential_V"] = 0.4005
    repeat = cycle_variation(results_of(df), tolerance_V=1e-3)
    assert len(repeat) == 9
    assert len(cycle_variation(results_of(df), tolerance_V=1e-4)) == 8


def test_without_branches_forward_and_reverse_are_not_called_repeats():
    df = hysteresis_scan(cycles=2)
    df["branch"] = ""
    repeat = cycle_variation(results_of(df))
    turning = repeat[repeat["potential_V"] == 0.8].iloc[0]
    assert turning["runs"] == 2 and turning["max_dE00"] == pytest.approx(0, abs=1e-9)
    others = repeat[repeat["potential_V"] != 0.8]
    assert others["max_dE00"].isna().all()
    assert others["note"].str.contains("cannot be told apart").all()


def test_cli_writes_cycle_variation(tmp_path, capsys):
    path = tmp_path / "scan.csv"
    hysteresis_scan(cycles=2, noise_T=0.002, seed=1).to_csv(path, index=False)
    out = tmp_path / "out"
    assert main(["analyze", str(path), "--out", str(out)]) == 0
    printed = capsys.readouterr().out
    assert "cycle-to-cycle variation (" in printed and "8 of 8 pairs differ" in printed
    repeat = pd.read_csv(out / "cycle_variation.csv")
    assert len(repeat) == 9
    pairs = pd.read_csv(out / "hysteresis.csv")
    assert pairs["exceeds_cycle_variation"].all()


def test_cli_single_scan_says_cycle_variation_not_assessed(tmp_path, capsys):
    path = tmp_path / "scan.csv"
    hysteresis_scan().to_csv(path, index=False)
    assert main(["analyze", str(path), "--out", str(tmp_path / "out")]) == 0
    assert "cycle-to-cycle variation not assessed" in capsys.readouterr().out
    assert not (tmp_path / "out" / "cycle_variation.csv").exists()


def report_for(frame: pd.DataFrame) -> str:
    series = read_series(frame)
    results = compute(series)
    from colorlab.core import Settings
    record = settings_record(series, Settings(), results)
    return build_report(series, Settings(), results, record=record,
                        pairs=hysteresis_pairs(results), repeat=cycle_variation(results),
                        figures=False)


def test_report_with_repeats():
    html = report_for(hysteresis_scan(cycles=3, noise_T=0.002, seed=1))
    assert "3.2 Cycle-to-cycle variation" in html and "3.3 Forward and reverse scans" in html
    assert "Cycle-to-cycle variation was estimated from repeated scans" in html
    assert "not a repeatability in the sense of the VIM" in html
    assert "12 of the 12 differences exceed" in html
    assert "cannot be judged" not in html


def test_report_without_repeats_keeps_its_caveat():
    html = report_for(hysteresis_scan())
    assert "Cycle-to-cycle variation" not in html and "3.2 Forward and reverse scans" in html
    assert "cannot be judged from a single scan" in html
    assert "was not assessed here" in html
