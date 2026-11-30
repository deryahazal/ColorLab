from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from colorlab.analysis import compute
from colorlab.cli import main
from colorlab.importer import DataContractError
from colorlab.layouts import (WideOptions, infer_branches, load_series, parse_axis, read_table,
                              wide_to_long)
from colorlab.synthetic import hysteresis_scan, same_at_550, wide_pairs_text, wide_shared_text

AIR = {"optical_reference": "air", "geometry": "direct"}
LAB = ["L*", "a*", "b*", "x", "y", "luminous_T"]


@pytest.fixture
def reference():
    return compute(load_series(hysteresis_scan()))


def _load(text: str, layout: str, name="file.csv", **kw):
    options = WideOptions(layout=layout, unit="percent", infer_branches=True, metadata=AIR, **kw)
    return load_series(text.encode("utf-8"), name=name, options=options)


@pytest.mark.parametrize("layout, writer", [("shared", wide_shared_text), ("pairs", wide_pairs_text)])
def test_wide_layouts_match_long_format(reference, layout, writer):
    series = _load(writer(hysteresis_scan()), layout)
    results = compute(series)
    assert not series.issues
    assert np.allclose(results[LAB].to_numpy(float), reference[LAB].to_numpy(float))
    assert list(results["branch"]) == list(reference["branch"])
    assert list(results["potential_V"]) == list(reference["potential_V"])


def test_branches_are_not_inferred_unless_asked():
    options = WideOptions(layout="shared", unit="percent")
    series = load_series(wide_shared_text(hysteresis_scan()).encode(), name="w.csv", options=options)
    assert set(series.states["branch"]) == {"unreported"}


def test_infer_branches_over_two_cycles():
    branches, cycles = infer_branches([0, .4, .8, .4, 0, .4, .8, .4, 0])
    assert branches == ["forward"] * 3 + ["reverse"] * 2 + ["forward"] * 2 + ["reverse"] * 2
    assert cycles == [1, 1, 1, 1, 1, 2, 2, 2, 2]
    assert infer_branches([0.5, 0.2, 0.5])[0] == ["forward", "forward", "reverse"]


@pytest.mark.parametrize("header, axis, value", [
    ("0.4", "potential_V", 0.4), ("+0,4 V", "potential_V", 0.4), ("400 mV", "potential_V", 0.4),
    ("Sample1 0.4V", "potential_V", 0.4), ("-0.2 V vs Ag/AgCl", "potential_V", -0.2),
    ("30 s", "time_s", 30), ("1.5 min", "time_s", 90),
])
def test_parse_axis(header, axis, value):
    assert parse_axis(header, axis) == pytest.approx(value)


@pytest.mark.parametrize("header", ["film A", "c1 0.4", "0.4 parsecs"])
def test_parse_axis_refuses_ambiguous_headers(header):
    with pytest.raises(DataContractError):
        parse_axis(header, "potential_V")


@pytest.mark.parametrize("layout, writer, skip", [("shared", wide_shared_text, 1),
                                                  ("pairs", wide_pairs_text, 2)])
def test_table_without_header_row_is_refused(layout, writer, skip):
    """Instrument exports without a header must not have their first spectrum read as one."""
    lines = writer(hysteresis_scan()).splitlines()[skip:]
    with pytest.raises(DataContractError, match="no header row"):
        _load("\n".join(lines) + "\n", layout)
    # tab-separated, descending wavelengths, as in many UV-Vis exports
    table = "\n".join(f"{1100 - i}\t0.1{i}\t0.2{i}" for i in range(5)) + "\n"
    with pytest.raises(DataContractError, match="line 1"):
        _load(table, "shared")


def test_plain_number_headers_for_states_are_still_accepted():
    lines = wide_shared_text(hysteresis_scan()).splitlines()
    lines[0] = lines[0].replace(" V", "")  # '0,0.2,...' as state headers is fine
    assert len(_load("\n".join(lines) + "\n", "shared").computable) == 9


def test_wide_needs_a_declared_unit():
    raw = read_table(wide_shared_text(hysteresis_scan()).encode(), name="w.csv")
    with pytest.raises(DataContractError, match="unit"):
        wide_to_long(raw, WideOptions(layout="shared"))


def test_missing_cell_in_wide_table_blocks_only_that_state():
    lines = wide_shared_text(hysteresis_scan()).splitlines()
    cells = lines[40].split(",")
    cells[3] = ""  # state 3 at 575 nm
    lines[40] = ",".join(cells)
    series = _load("\n".join(lines) + "\n", "shared")
    assert "w003" not in series.computable and len(series.computable) == 8
    assert {"non_numeric", "coverage"} <= {i.code for i in series.issues_for("w003")}


def test_windows_code_page_csv_with_semicolons_and_decimal_commas():
    text = same_at_550().to_csv(index=False, sep=";").replace(".", ",").replace(
        "synthetic", "film Ä at 25 °C")
    series = load_series(text.encode("cp1254"), name="measurement.csv")
    assert len(series.computable) == 9
    assert series.states["sample_id"].iloc[0] == "film Ä at 25 °C"
    ref = compute(load_series(same_at_550()))
    assert np.allclose(compute(series)["L*"], ref["L*"])


def test_excel_wide_and_long(tmp_path, reference):
    pytest.importorskip("openpyxl")
    wide = tmp_path / "wide.xlsx"
    read_table(wide_shared_text(hysteresis_scan()).encode(), name="w.csv").to_excel(
        wide, header=False, index=False)
    options = WideOptions(layout="shared", unit="percent", infer_branches=True, metadata=AIR)
    results = compute(load_series(wide, options=options))
    assert np.allclose(results[LAB].to_numpy(float), reference[LAB].to_numpy(float))

    long = tmp_path / "long.xlsx"
    hysteresis_scan().to_excel(long, index=False)
    assert len(load_series(long).computable) == 9


def test_cli_convert_and_analyze_wide(tmp_path, capsys):
    src = tmp_path / "pairs.csv"
    src.write_text(wide_pairs_text(hysteresis_scan()), encoding="utf-8")
    out = tmp_path / "long.csv"
    assert main(["convert", str(src), "--layout", "pairs", "--unit", "percent",
                 "--infer-branches", "--optical-reference", "air", "--output", str(out)]) == 0
    converted = pd.read_csv(out)
    assert set(converted["branch"]) == {"forward", "reverse"}
    assert len(load_series(out).computable) == 9
    assert main(["analyze", str(src), "--layout", "pairs"]) == 2  # unit missing
    assert "unit" in capsys.readouterr().err
