import io

import numpy as np
import pandas as pd
import pytest

from colorlab.analysis import compare, compute
from colorlab.importer import DataContractError, read_series
from colorlab.synthetic import hysteresis_scan, same_at_550, truncated


def codes(series, state_id=None):
    return {i.code for i in series.issues if state_id is None or i.state_id == state_id}


def test_valid_series_in_measurement_order():
    series = read_series(hysteresis_scan())
    assert series.computable == list(series.states["state_id"])
    assert list(series.states["sequence"]) == sorted(series.states["sequence"])
    assert not [i for i in series.issues if i.level == "error"]


def test_csv_round_trip():
    text = same_at_550().to_csv(index=False)
    series = read_series(io.StringIO(text))
    assert len(series.computable) == 9


def test_forward_and_reverse_at_same_potential_stay_separate():
    results = compute(read_series(hysteresis_scan()))
    at_04 = results[np.isclose(results["potential_V"], 0.4)]
    assert set(at_04["branch"]) == {"forward", "reverse"}
    pair = compare(results, *at_04["state_id"])
    assert pair["dE00"] > 1  # same potential, different colour
    assert pair["a"]["branch"] != pair["b"]["branch"]


def test_percent_and_fraction_give_the_same_colour():
    pct = same_at_550()
    frac = pct.copy()
    frac["transmittance"] = frac["transmittance"] / 100
    frac["unit"] = "fraction"
    a, b = compute(read_series(pct)), compute(read_series(frac))
    assert np.allclose(a[["L*", "a*", "b*"]], b[["L*", "a*", "b*"]])


def test_missing_unit_is_not_guessed():
    df = same_at_550()
    df.loc[df["state_id"] == "s03", "unit"] = ""
    series = read_series(df)
    assert "s03" not in series.computable
    assert "unit" in codes(series, "s03")
    assert len(series.computable) == 8


def test_small_percent_values_are_not_read_as_fractions():
    df = same_at_550()
    df["unit"] = "fraction"  # values are really percent (35-65)
    series = read_series(df)
    assert series.computable == []
    assert "T_above_one" in codes(series)


def test_truncated_coverage_is_not_extrapolated():
    series = read_series(truncated(hysteresis_scan(), 400, 750))
    assert series.computable == []
    assert all("does not cover" in i.message for i in series.issues if i.code == "coverage")


def test_interior_gap_is_rejected_but_5nm_spacing_is_fine():
    df = same_at_550()
    gap = (df["state_id"] == "s02") & df["wavelength_nm"].between(601, 609)  # 600 -> 610 nm
    series = read_series(df[~gap])
    assert "s02" not in series.computable and "coverage" in codes(series, "s02")
    assert "s01" in series.computable


def test_unsorted_wavelengths_and_identical_duplicates():
    df = same_at_550().sample(frac=1, random_state=3)
    df = pd.concat([df, df[df["state_id"] == "s01"].head(2)])
    series = read_series(df)
    assert len(series.computable) == 9
    assert "identical_duplicate" in codes(series, "s01")


def test_conflicting_duplicate_blocks_state():
    df = same_at_550()
    extra = df[(df["state_id"] == "s04") & (df["wavelength_nm"] == 500)].copy()
    extra["transmittance"] += 5
    series = read_series(pd.concat([df, extra]))
    assert "s04" not in series.computable
    assert "conflicting_duplicate" in codes(series, "s04")


def test_shared_sequence_is_an_error():
    df = same_at_550()
    df.loc[df["state_id"] == "s05", "sequence"] = 4
    series = read_series(df)
    assert {"s04", "s05"}.isdisjoint(series.computable)
    assert "shared_sequence" in codes(series, "s05")


def test_missing_state_breaks_the_path():
    df = same_at_550()
    df.loc[df["state_id"] == "s05", "unit"] = "?"
    results = compute(read_series(df))
    s05 = results[results["state_id"] == "s05"].iloc[0]
    assert s05["status"] == "not computed" and np.isnan(s05["L*"])
    assert s05["note"]


def test_absorbance_is_converted_only_when_declared_decadic():
    df = same_at_550()
    df["absorbance"] = -np.log10(df["transmittance"] / 100)
    df = df.drop(columns="transmittance")
    df["unit"] = "decadic"
    a = compute(read_series(df))
    b = compute(read_series(same_at_550()))
    assert np.allclose(a["L*"], b["L*"], atol=1e-4)
    df["unit"] = "percent"
    assert read_series(df).computable == []


def test_relative_reference_and_mismatch():
    df = same_at_550()
    df.loc[df["state_id"] == "s09", "optical_reference"] = "bare ITO"
    df.loc[df["state_id"] == "s09", "transmittance"] *= 1.6  # ratio above 1 vs substrate
    series = read_series(df)
    assert "relative_above_one" in codes(series, "s09")
    results = compute(series)
    s09 = results[results["state_id"] == "s09"].iloc[0]
    assert np.isnan(s09["dE00"]) and "optical_reference" in s09["note"]
    with pytest.raises(ValueError):
        compare(results, "s01", "s09")


def test_contract_errors():
    df = same_at_550()
    with pytest.raises(DataContractError):
        read_series(df.drop(columns="unit"))
    with pytest.raises(DataContractError):
        read_series(df.drop(columns="time_s"))
    both = df.copy()
    both["absorbance"] = 0.3
    with pytest.raises(DataContractError):
        read_series(both)


def test_non_numeric_rows_are_reported():
    df = same_at_550()
    df["transmittance"] = df["transmittance"].astype(object)
    df.loc[(df["state_id"] == "s02") & (df["wavelength_nm"] == 550), "transmittance"] = "n/a"
    series = read_series(df)
    assert "non_numeric" in codes(series, "s02")
    # dropping one point of a 5 nm grid leaves a 10 nm gap, so the state has no colour
    assert "s02" not in series.computable and "coverage" in codes(series, "s02")


def test_issue_rows_are_real_file_lines_despite_comments_and_blank_lines():
    lines = same_at_550().to_csv(index=False).splitlines()
    lines[1:1] = ["# measured on 26 November", "", "# operator: test"]
    bad = next(i for i, line in enumerate(lines) if ",s02," in line)
    lines[bad] = lines[bad].replace(",percent,", ",?,")
    series = read_series(io.StringIO("\n".join(lines) + "\n"))
    reported = next(i for i in series.issues if i.code == "unit").rows
    s02_lines = [i + 1 for i, line in enumerate(lines) if ",s02," in line]
    assert list(reported) == s02_lines


def test_issue_rows_point_into_the_wide_table():
    from colorlab.layouts import WideOptions, load_series
    from colorlab.synthetic import hysteresis_scan, wide_shared_text
    lines = wide_shared_text(hysteresis_scan()).splitlines()
    lines.insert(0, "")  # instrument exports often start with a blank line
    target = next(i for i, line in enumerate(lines) if line.startswith("575,"))
    cells = lines[target].split(",")
    cells[3] = "n/a"
    lines[target] = ",".join(cells)
    options = WideOptions(layout="shared", unit="percent")
    series = load_series(("\n".join(lines) + "\n").encode(), name="w.csv", options=options)
    issue = next(i for i in series.issues if i.code == "non_numeric")
    assert issue.state_id == "w003" and issue.rows == (target + 1,)


def test_line_numbers_survive_ragged_rows_and_quoted_line_breaks():
    """These files cannot be split one row per line by the fast parser, so the csv-module
    fallback is used; line numbers must still be exact."""
    lines = same_at_550().to_csv(index=False).splitlines()
    lines[1:1] = ["# comment, with, more, separators, than, the, header, has, a, b, c, d, e, f"]
    lines[2:2] = ['"# quoted', 'note"']  # one quoted comment field spanning two lines
    bad = next(i for i, line in enumerate(lines) if ",s07," in line)
    lines[bad] = lines[bad].replace(",percent,", ",?,")
    series = read_series(io.StringIO("\n".join(lines) + "\n"))
    reported = next(i for i in series.issues if i.code == "unit").rows
    assert list(reported) == [i + 1 for i, line in enumerate(lines) if ",s07," in line]
    assert len(series.computable) == 8


def _bleached_baseline_table(path):
    """Absorbance against the bleached film, as instruments export it: the bleached state
    is a flat line slightly below zero (T just above 1), the coloured states absorb."""
    wl = np.arange(380, 781, 5)
    band = np.exp(-0.5 * ((wl - 535) / 40) ** 2)
    columns = {"Wavelength (nm)": wl, "0 V": np.full(wl.size, -0.009),
               "-1.5 V": 0.7 * band + 0.1, "-2 V": 1.0 * band + 0.15}
    pd.DataFrame(columns).to_csv(path, index=False)
    return path


def test_above_one_without_optical_reference_points_to_it(tmp_path):
    from colorlab.layouts import WideOptions, load_series
    path = _bleached_baseline_table(tmp_path / "relative.csv")
    options = WideOptions(layout="shared", unit="decadic", quantity="absorbance")
    series = load_series(path, options=options)
    message = next(i.message for i in series.issues if i.code == "T_above_one")
    assert "give that optical reference" in message
    assert "w001" not in series.computable
    declared = WideOptions(layout="shared", unit="decadic", quantity="absorbance",
                           metadata={"optical_reference": "film at 0 V"})
    series = load_series(path, options=declared)
    assert "w001" in series.computable
    assert "relative_above_one" in codes(series, "w001")
    air = WideOptions(layout="shared", unit="decadic", quantity="absorbance",
                      metadata={"optical_reference": "air"})
    message = next(i.message for i in load_series(path, options=air).issues
                   if i.code == "T_above_one")
    assert "give that optical reference" not in message


def test_cli_notes_when_the_reference_is_not_the_first_state(tmp_path, capsys):
    from colorlab.cli import main
    path = _bleached_baseline_table(tmp_path / "relative.csv")
    args = ["analyze", str(path), "--layout", "shared", "--unit", "decadic",
            "--quantity", "absorbance"]
    assert main(args) == 0
    out = capsys.readouterr().out
    assert "note: the reference is w002, the first computed state; w001 was not computed" in out
    assert main(args + ["--optical-reference", "film at 0 V"]) == 0
    assert "note: the reference" not in capsys.readouterr().out
    assert main(args + ["--reference", "w003"]) == 0
    assert "note: the reference" not in capsys.readouterr().out
