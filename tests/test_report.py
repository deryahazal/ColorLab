import re
from datetime import datetime, timezone

import pytest

from colorlab.analysis import compute, hysteresis_pairs, profile_check
from colorlab.cli import main
from colorlab.core import Settings
from colorlab.export import settings_record
from colorlab.importer import read_series
from colorlab.report import build_report
from colorlab.synthetic import GRID_1NM, hysteresis_scan, same_at_550, truncated, write_examples

STAMP = datetime(2026, 11, 30, 12, 0, tzinfo=timezone.utc)


def report_for(frame, settings=Settings(), **kwargs):
    series = read_series(frame, profile=settings.profile)
    results = compute(series, settings)
    pairs = hysteresis_pairs(results)
    record = settings_record(series, settings, results, input_bytes=b"x")
    record["input"]["file"] = "series.csv"
    kwargs.setdefault("figures", False)
    return build_report(series, settings, results, record=record, pairs=pairs,
                        generated=STAMP, **kwargs), results, pairs


def test_report_has_the_sections_of_a_methods_and_results_text():
    html, results, pairs = report_for(hysteresis_scan())
    for heading in ("1. Data", "2. Colorimetric method", "3. Results", "4. Data quality",
                    "5. Reproducibility", "6. Limitations", "References"):
        assert f"{heading}</h2>" in html
    assert "3.2 Forward and reverse scans" in html
    assert "weighted-ordinate summation" in html and "CIE 015:2018" in html
    assert "doi:10.1002/col.20070" in html  # Sharma et al. 2005
    # every state appears in Table 1, and the largest hysteresis value is quoted
    assert all(f"<td class=\"text\">{s}</td>" in html for s in results["state_id"])
    assert f"{pairs['dE00'].max():.2f}" in html
    assert html.count('<span class="label">Table') == 2


def test_report_is_self_contained_and_reproducible():
    first, _, _ = report_for(same_at_550())
    second, _, _ = report_for(same_at_550())
    assert first == second
    assert "<script" not in first and "<link" not in first
    assert not re.search(r'src="(?!data:)', first)  # nothing is loaded from elsewhere
    assert "2026-11-30 12:00 UTC" in first


def test_text_from_the_file_is_escaped():
    df = same_at_550()
    df["state_id"] = df["state_id"].str.replace("s0", "<b>s0", regex=False)
    html, _, _ = report_for(df)
    assert "<b>s0" not in html and "&lt;b&gt;s0" in html


def test_tau_v_is_named_only_for_d65_and_the_2_degree_observer():
    d65, _, _ = report_for(same_at_550())
    a, _, _ = report_for(same_at_550(), Settings("A"))
    assert "is the luminous transmittance <i>τ</i><sub>v</sub> defined in ISO 9050" in d65
    assert "not the <i>τ</i><sub>v</sub> of ISO 9050" in a


def test_excluded_states_and_issues_are_reported():
    html, results, _ = report_for(truncated(same_at_550()))
    assert (results["status"] != "ok").all()
    assert "None of the" in html and "Data-quality decisions" in html
    assert "coverage" in html


def test_profile_check_is_reported():
    frame = hysteresis_scan(wavelengths=GRID_1NM, uv_edge_nm=370)
    check = profile_check(read_series(frame))
    html, _, _ = report_for(frame, check=check)
    assert "3.3 Influence of the wavelength range" in html
    assert f"{check['dE00_full_vs_visible'].max():.4f}" in html


def test_figures_are_embedded_as_svg():
    pytest.importorskip("matplotlib")
    html, _, _ = report_for(hysteresis_scan(), figures=True)
    assert html.count('src="data:image/svg+xml;base64,') == 5
    assert html.count('<span class="label">Figure') == 5


def test_no_empty_figures_without_colour():
    pytest.importorskip("matplotlib")
    html, _, _ = report_for(truncated(same_at_550()), figures=True)
    assert "data:image/svg+xml" not in html and "matplotlib is not installed" not in html


def test_cli_writes_the_report(tmp_path, capsys):
    write_examples(tmp_path)
    source = str(tmp_path / "hysteresis_scan.csv")
    assert main(["analyze", source, "--report"]) == 2
    assert "--report needs --out" in capsys.readouterr().err
    assert main(["analyze", source, "--out", str(tmp_path / "o"), "--report"]) == 0
    html = (tmp_path / "o" / "report.html").read_text(encoding="utf-8")
    assert "Colorimetric analysis of hysteresis_scan.csv" in html
