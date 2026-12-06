import colour
import numpy as np
import pandas as pd
import pytest

from colorlab.analysis import compute, profile_check
from colorlab.cli import main
from colorlab.core import (FULL, ILLUMINANTS, OBSERVER, OBSERVER_10, VISIBLE, Settings,
                           XYZ_to_Lab, illuminant_values, spectra_to_XYZ, white_xy)
from colorlab.importer import read_series, spectra_on
from colorlab.synthetic import GRID_1NM, hysteresis_scan

ALL = [Settings(i, o, p) for i in ILLUMINANTS for o in (OBSERVER, OBSERVER_10)
       for p in (VISIBLE, FULL)]


@pytest.mark.parametrize("settings", ALL, ids=lambda s: s.label())
def test_neutral_triple_everywhere(settings):
    n = settings.profile.wavelengths.size
    for level, L in ((0.0, 0.0), (0.5, 76.0693), (1.0, 100.0)):
        lab = XYZ_to_Lab(spectra_to_XYZ(np.full(n, level), settings), settings)
        assert lab[0] == pytest.approx(L, abs=1e-3)
        assert abs(lab[1]) < 1e-3 and abs(lab[2]) < 1e-3


@pytest.mark.parametrize("observer, expected", [
    (OBSERVER, (0.31271, 0.32902)), (OBSERVER_10, (0.31382, 0.33100))])
@pytest.mark.parametrize("profile", [VISIBLE, FULL])
def test_d65_white_point_matches_cie(observer, expected, profile):
    """The computed D65 white agrees with the CIE chromaticities of D65 (to their rounding
    and the effect of the shorter grid); for FULL this also checks the 785-830 nm extension."""
    xy = white_xy(Settings("D65", observer, profile))
    assert xy == pytest.approx(expected, abs=2e-4)


@pytest.mark.parametrize("observer", [OBSERVER, OBSERVER_10])
def test_illuminant_a_white_point(observer):
    xy = white_xy(Settings("A", observer, FULL))
    assert xy == pytest.approx(colour.CCS_ILLUMINANTS[observer]["A"], abs=2e-4)


@pytest.mark.parametrize("illuminant", ILLUMINANTS)
@pytest.mark.parametrize("observer", [OBSERVER, OBSERVER_10])
def test_visible_profile_agrees_with_colour_science(illuminant, observer):
    s = Settings(illuminant, observer, VISIBLE)
    wl = VISIBLE.wavelengths
    T = 0.5 + 0.4 * np.sin(wl / 37.0)
    sd = colour.SpectralDistribution(T, wl)
    expected = colour.sd_to_XYZ(sd, colour.MSDS_CMFS[observer].copy().align(VISIBLE.shape),
                                colour.SDS_ILLUMINANTS[illuminant].copy().align(VISIBLE.shape),
                                method="Integration")
    assert np.allclose(spectra_to_XYZ(T, s), expected, atol=1e-6)


@pytest.mark.parametrize("observer", [OBSERVER, OBSERVER_10])
def test_full_profile_illuminant_a_agrees_with_colour_science(observer):
    s = Settings("A", observer, FULL)
    wl = FULL.wavelengths
    T = 0.5 + 0.4 * np.sin(wl / 37.0)
    illuminant = colour.colorimetry.sd_CIE_standard_illuminant_A(FULL.shape)
    expected = colour.sd_to_XYZ(colour.SpectralDistribution(T, wl), colour.MSDS_CMFS[observer],
                                illuminant, method="Integration")
    assert np.allclose(spectra_to_XYZ(T, s), expected, atol=1e-6)


def test_d65_values_follow_the_table_and_interpolate_linearly():
    table = colour.SDS_ILLUMINANTS["D65"]
    wl5 = np.arange(360.0, 781.0, 5.0)
    assert np.allclose(illuminant_values("D65", wl5), [table[w] for w in wl5])
    assert illuminant_values("D65", np.array([552.0]))[0] == pytest.approx(
        0.6 * table[550] + 0.4 * table[555])
    tail = illuminant_values("D65", np.array([780.0, 781.0, 785.0, 830.0]))
    assert tail[0] == pytest.approx(table[780]) and np.all(tail > 40) and np.all(tail < 80)


def test_d65_extension_above_780nm_does_not_matter(monkeypatch):
    """A ±5 % change of D65 over 781-830 nm moves L*a*b* by less than 1e-4."""
    import colorlab.core as core
    s = Settings("D65", OBSERVER, FULL)
    T = 0.3 + 0.5 * np.exp(-((FULL.wavelengths - 450) / 60) ** 2)
    base = XYZ_to_Lab(spectra_to_XYZ(T, s), s)
    original = core.illuminant_values
    for factor in (0.95, 1.05):
        def scaled(name, wavelengths, f=factor):
            v = original(name, wavelengths)
            return np.where(np.asarray(wavelengths) > 780, v * f, v)
        monkeypatch.setattr(core, "illuminant_values", scaled)
        core.clear_caches()
        assert np.abs(XYZ_to_Lab(spectra_to_XYZ(T, s), s) - base).max() < 1e-4
    monkeypatch.setattr(core, "illuminant_values", original)
    core.clear_caches()


def test_profile_check_on_a_1nm_series():
    series = read_series(hysteresis_scan(wavelengths=GRID_1NM, uv_edge_nm=370), profile=FULL)
    assert len(series.computable) == 9
    check = profile_check(series)
    assert check["note"].eq("").all()
    assert check["dE00_full_vs_visible"].max() < 0.01
    full = compute(series, Settings(profile=FULL))
    assert np.allclose(full["L*"], check["L*_full"])


def test_profile_check_explains_coarse_series():
    check = profile_check(read_series(hysteresis_scan()))
    assert check["dE00_full_vs_visible"].isna().all()
    assert check["note"].str.contains("full profile not possible").all()


def test_full_profile_rejects_5nm_data_and_spectra_on_skips_bad_states():
    df = hysteresis_scan(wavelengths=GRID_1NM)
    df.loc[df["state_id"] == "c1_f02", "unit"] = "?"
    series = read_series(df, profile=FULL)
    full, reasons = spectra_on(series, FULL)
    assert "c1_f02" not in full and "c1_f02" not in reasons and len(full) == 8
    # 360-830 nm but at 5 nm: the range is fine, the spacing is not
    coarse = read_series(hysteresis_scan(wavelengths=np.arange(360.0, 831.0, 5.0)), profile=FULL)
    assert coarse.computable == []
    assert all("gap of 5 nm" in i.message for i in coarse.issues if i.code == "coverage")
    assert len(read_series(hysteresis_scan(wavelengths=np.arange(360.0, 831.0, 5.0))).computable) == 9


def test_settings_validation_and_labels():
    with pytest.raises(ValueError):
        Settings(observer="CIE 2015 2 Degree Standard Observer")
    assert Settings().is_tau_v and not Settings("D65", OBSERVER_10).is_tau_v
    assert Settings("A", OBSERVER_10, FULL).label() == "A, 10°, 360-830 nm / 1 nm"
    assert "illuminant_source" in Settings().to_dict()


def test_cli_full_profile_10_degree(tmp_path, capsys):
    csv = tmp_path / "scan_1nm.csv"
    hysteresis_scan(wavelengths=GRID_1NM).to_csv(csv, index=False)
    out = tmp_path / "o"
    assert main(["analyze", str(csv), "--profile", "full", "--observer", "10",
                 "--profile-check", "--out", str(out)]) == 0
    text = capsys.readouterr().out
    assert "10°, 360-830 nm / 1 nm" in text and "largest dE00 between profiles" in text
    assert len(pd.read_csv(out / "profile_check.csv")) == 9
    import json
    settings = json.loads((out / "settings.json").read_text(encoding="utf-8"))["settings"]
    assert settings["observer"] == OBSERVER_10 and settings["wavelength_step_nm"] == 1


@pytest.fixture
def official_d65():
    """The CIE 1 nm D65 dataset (doi:10.25039/CIE.DS.hjfjmt59, CC BY-SA 4.0) is not bundled.
    Download CIE_std_illum_D65.csv from the CIE and set COLORLAB_CIE_D65 to its path."""
    import os
    path = os.environ.get("COLORLAB_CIE_D65")
    if not path:
        pytest.skip("set COLORLAB_CIE_D65 to the CIE 1 nm D65 CSV to run this check")
    data = np.loadtxt(path, delimiter=",")
    return data[:, 0], data[:, 1]


def test_d65_matches_the_official_cie_1nm_table(official_d65, monkeypatch):
    import colorlab.core as core
    wl, cie = official_d65
    mask = (wl >= 360) & (wl <= 830)
    ours = illuminant_values("D65", wl[mask])
    assert np.max(np.abs(ours - cie[mask]) / cie[mask]) < 1e-4  # measured: 2.8e-5 at 790 nm

    grid = FULL.wavelengths
    T = np.stack([0.5 + 0.001 * (grid - 550)] +
                 [0.1 + 0.85 * np.exp(-((grid - c) / 20) ** 2) for c in (400, 520, 600, 760)])
    for observer in (OBSERVER, OBSERVER_10):
        s = Settings("D65", observer, FULL)
        lab_ours = XYZ_to_Lab(spectra_to_XYZ(T, s), s)
        monkeypatch.setattr(core, "illuminant_values", lambda name, w: np.interp(w, wl, cie))
        core.clear_caches()
        lab_cie = XYZ_to_Lab(spectra_to_XYZ(T, s), s)
        monkeypatch.undo()
        core.clear_caches()
        assert np.abs(lab_ours - lab_cie).max() < 1e-4  # measured: 2.3e-5


def test_linear_and_sprague_interpolation_agree():
    """CIE 15 recommends higher-order interpolation (e.g. Sprague) for measured data;
    ColorLab interpolates linearly but never across more than one grid step. Even across a
    5 nm step (5 nm data to the 1 nm grid) the two differ by less than 0.02 ΔE00 here."""
    s = Settings(profile=FULL)
    series = read_series(hysteresis_scan(wavelengths=GRID_1NM, uv_edge_nm=370), FULL)
    coarse = np.arange(360.0, 831.0, 5.0)
    shape = colour.SpectralShape(360, 830, 1)
    worst = 0.0
    for T in series.spectra.values():
        T5 = np.interp(coarse, GRID_1NM, T)
        linear = np.interp(GRID_1NM, coarse, T5)
        sprague = colour.SpectralDistribution(T5, coarse).copy().interpolate(
            shape, interpolator=colour.SpragueInterpolator).values
        lab = [XYZ_to_Lab(spectra_to_XYZ(x, s), s) for x in (linear, sprague)]
        worst = max(worst, float(colour.delta_E(*lab, method="CIE 2000")))
    assert worst < 0.02
