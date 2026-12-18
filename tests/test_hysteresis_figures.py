import numpy as np
import pandas as pd
import pytest

from colorlab.analysis import (compare, compute, hysteresis_pairs, hysteresis_summary,
                               single_wavelength)
from colorlab.cli import main
from colorlab.core import Settings
from colorlab.importer import read_series
from colorlab.layouts import WideOptions, load_series
from colorlab.synthetic import hysteresis_scan, same_at_550, wide_shared_text


@pytest.fixture
def results():
    return compute(read_series(hysteresis_scan()))


def test_pairs_match_potentials_within_a_cycle(results):
    pairs = hysteresis_pairs(results)
    assert list(pairs["potential_V"]) == [0.0, 0.2, 0.4, 0.6]  # 0.8 V is a turning point
    assert (pairs["dE00"] > 1).all()
    row = pairs[pairs["potential_V"] == 0.4].iloc[0]
    direct = compare(results, row["forward_state"], row["reverse_state"])
    assert row["dE00"] == pytest.approx(direct["dE00"])
    assert row["dL*"] == pytest.approx(direct["dL*"])  # reverse minus forward
    summary = hysteresis_summary(pairs)
    assert summary["pairs"] == 4
    assert summary["max_dE00"] == pytest.approx(pairs["dE00"].max())


def test_no_intermediate_scan_means_no_pairs():
    pairs = hysteresis_pairs(compute(read_series(hysteresis_scan(intermediate=0, lag_V=0))))
    assert np.allclose(pairs["dE00"], 0, atol=1e-9)  # same path both ways


def test_unreported_branches_give_no_pairs():
    df = hysteresis_scan()
    df["branch"] = ""
    pairs = hysteresis_pairs(compute(read_series(df)))
    assert pairs.empty and hysteresis_summary(pairs) is None


def test_missing_reverse_state_drops_only_its_pair():
    df = hysteresis_scan()
    df.loc[df["state_id"] == "c1_r07", "unit"] = "?"
    pairs = hysteresis_pairs(compute(read_series(df)))
    assert 0.4 not in list(pairs["potential_V"]) and len(pairs) == 3


def test_incomparable_pair_is_reported_not_computed():
    df = hysteresis_scan()
    df.loc[df["state_id"] == "c1_r08", "optical_reference"] = "bare ITO"
    pairs = hysteresis_pairs(compute(read_series(df)))
    row = pairs[pairs["potential_V"] == 0.2].iloc[0]
    assert np.isnan(row["dE00"]) and "optical_reference" in row["note"]


def test_tolerance_is_respected():
    df = hysteresis_scan()
    df.loc[df["state_id"] == "c1_r07", "potential_V"] = 0.4005
    r = compute(read_series(df))
    assert 0.4 in list(hysteresis_pairs(r, tolerance_V=1e-3)["potential_V"])
    assert 0.4 not in list(hysteresis_pairs(r, tolerance_V=1e-4)["potential_V"])


def test_two_cycles_are_paired_separately():
    one = wide_shared_text(hysteresis_scan()).splitlines()
    # a second cycle continues from the final 0 V state: 0.2 ... 0.8 ... 0 V
    two = [",".join(line.split(",") + line.split(",")[2:]) for line in one]
    options = WideOptions(layout="shared", unit="percent", infer_branches=True,
                          metadata={"optical_reference": "air"})
    series = load_series(("\n".join(two) + "\n").encode(), name="w.csv", options=options)
    pairs = hysteresis_pairs(compute(series))
    sizes = pairs.groupby("cycle").size().to_dict()
    # cycle 1 pairs 0, 0.2, 0.4, 0.6 V; cycle 2 starts at 0.2 V, so 0 V has no forward partner
    assert sizes == {"1": 4, "2": 3}


# --- figures --------------------------------------------------------------------------


@pytest.fixture
def figures():
    pytest.importorskip("matplotlib")
    from colorlab import figures
    return figures


def test_all_figures_render(figures, results):
    series = read_series(hysteresis_scan())
    built = figures.build_all(series, results, Settings(), hysteresis_pairs(results),
                              single_wavelength(series, results, 600))
    assert set(built) == set(figures.FIGURES) - {"switching"}  # needs potential steps
    svg = figures.render(built.pop("ab_path"), "svg").decode()
    assert svg.lstrip().startswith("<?xml") and "<text" in svg  # text stays editable
    assert figures.render(built.pop("xy_path"), "pdf").startswith(b"%PDF")
    png = figures.render(built.pop("spectra"), "png")
    assert png.startswith(b"\x89PNG")
    width_px = int.from_bytes(png[16:20], "big")
    assert width_px > 3.35 * 600 * 0.9  # about a single column at 600 dpi
    for fig in built.values():
        figures.render(fig, "svg")


def test_figures_for_time_series_and_missing_states(figures):
    df = same_at_550()
    df.loc[df["state_id"] == "s05", "unit"] = "?"
    series = read_series(df)
    results = compute(series)
    built = figures.build_all(series, results, Settings("A"), hysteresis_pairs(results))
    assert "hysteresis" not in built
    for fig in built.values():
        figures.render(fig, "png")


def test_cli_writes_hysteresis_and_figures(figures, tmp_path, capsys):
    csv = tmp_path / "scan.csv"
    hysteresis_scan().to_csv(csv, index=False)
    assert main(["analyze", str(csv), "--figures", "svg"]) == 2  # needs --out
    assert main(["analyze", str(csv), "--out", str(tmp_path / "o"), "--figures", "svg,pdf"]) == 0
    assert "largest dE00" in capsys.readouterr().out
    assert len(pd.read_csv(tmp_path / "o" / "hysteresis.csv")) == 4
    assert (tmp_path / "o" / "figures" / "hysteresis.pdf").exists()
    assert len(list((tmp_path / "o" / "figures").glob("*.svg"))) == 6
