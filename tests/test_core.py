from pathlib import Path

import colour
import numpy as np
import pandas as pd
import pytest

from colorlab.core import (ILLUMINANTS, OBSERVER, VISIBLE, Settings, XYZ_to_Lab, chromaticity,
                           delta_E, display_colour, dominant_wavelength, luminous_transmittance,
                           spectra_to_XYZ, white_xy)
from colorlab.synthetic import tilt

WL = VISIBLE.wavelengths


@pytest.mark.parametrize("illuminant", ILLUMINANTS)
@pytest.mark.parametrize("level, L", [(0.0, 0.0), (1.0, 100.0), (0.5, 76.0693)])
def test_neutral_triple(illuminant, level, L):
    settings = Settings(illuminant)
    lab = XYZ_to_Lab(spectra_to_XYZ(np.full(WL.size, level), settings), settings)
    assert lab[0] == pytest.approx(L, abs=1e-3)
    assert abs(lab[1]) < 1e-3 and abs(lab[2]) < 1e-3


def test_ciede2000_published_pairs():
    pairs = pd.read_csv(Path(__file__).parent / "data" / "ciede2000_sharma2005.csv", comment="#")
    assert len(pairs) == 34
    result = delta_E(pairs[["L1", "a1", "b1"]].to_numpy(), pairs[["L2", "a2", "b2"]].to_numpy())
    assert np.max(np.abs(result - pairs["dE00"].to_numpy())) <= 1e-4
    assert result[0] == pytest.approx(2.0425, abs=1e-4)


def independent_lab(T, illuminant):
    """Direct weighted sum from the tabulated CIE data, without colour's integration code."""
    cmfs = colour.MSDS_CMFS[OBSERVER]
    S_table = colour.SDS_ILLUMINANTS[illuminant]
    cmf_wl = np.asarray(cmfs.wavelengths)
    cmf = np.stack([np.asarray(cmfs.values)[np.where(np.isclose(cmf_wl, w))[0][0]] for w in WL])
    S = np.array([S_table[w] for w in WL])
    k = 100 / np.sum(S * cmf[:, 1])
    XYZ = k * (T * S) @ cmf
    Xn, Yn, Zn = k * S @ cmf

    def f(t):
        d = 6 / 29
        return np.where(t > d ** 3, np.cbrt(t), t / (3 * d ** 2) + 4 / 29)

    fx, fy, fz = f(XYZ[..., 0] / Xn), f(XYZ[..., 1] / Yn), f(XYZ[..., 2] / Zn)
    return np.stack([116 * fy - 16, 500 * (fx - fy), 200 * (fy - fz)], axis=-1)


@pytest.mark.parametrize("illuminant", ILLUMINANTS)
def test_against_independent_sum(illuminant):
    rng = np.random.default_rng(7)
    curves = [tilt(s) for s in np.linspace(-0.001, 0.001, 5)]
    curves += [0.5 + 0.4 * np.exp(-((WL - c) / 40) ** 2) - 0.2 for c in (450, 520, 600, 680)]
    curves += [np.clip(0.5 + 0.2 * np.sin(WL / 30 + p), 0, 1) for p in rng.uniform(0, 6, 3)]
    T = np.stack(curves)
    assert len(T) >= 12
    settings = Settings(illuminant)
    produced = XYZ_to_Lab(spectra_to_XYZ(T, settings), settings)
    assert np.max(np.abs(produced - independent_lab(T, illuminant))) <= 0.01


def test_same_at_550_counterexample():
    lo, hi = tilt(-0.001), tilt(0.001)
    assert lo[WL == 550] == hi[WL == 550]
    expected = {"D65": (18.82, 22.20), "A": (22.64, 26.64)}
    for illuminant, (de00, deab) in expected.items():
        s = Settings(illuminant)
        lab = XYZ_to_Lab(spectra_to_XYZ(np.stack([lo, hi]), s), s)
        assert float(delta_E(lab[0], lab[1])) == pytest.approx(de00, abs=0.01)
        assert float(delta_E(lab[0], lab[1], "dEab")) == pytest.approx(deab, abs=0.01)
        assert float(delta_E(lab[0], lab[0])) == 0


def test_display_colour_matches_document_and_flags_gamut():
    s = Settings("D65")
    assert display_colour(spectra_to_XYZ(tilt(-0.001), s), s).hex == "#abbdcd"
    assert display_colour(spectra_to_XYZ(tilt(0.001), s), s).hex == "#cabaa8"
    narrow = np.where(np.abs(WL - 520) <= 5, 1.0, 0.0)  # near-monochromatic green
    assert display_colour(spectra_to_XYZ(narrow, s), s).out_of_gamut


def test_settings_validation():
    with pytest.raises(ValueError):
        Settings("D50")
    with pytest.raises(ValueError):
        spectra_to_XYZ(np.ones(10))


@pytest.mark.parametrize("illuminant", ILLUMINANTS)
def test_neutral_chromaticity_and_luminous_transmittance(illuminant):
    s = Settings(illuminant)
    XYZ = spectra_to_XYZ(np.stack([np.full(WL.size, 0.5), np.zeros(WL.size)]), s)
    assert np.allclose(chromaticity(XYZ[0]), white_xy(s), atol=1e-12)
    assert np.all(np.isnan(chromaticity(XYZ[1])))
    assert luminous_transmittance(XYZ[0]) == pytest.approx(0.5, abs=1e-12)
    assert np.all(np.isnan(dominant_wavelength(chromaticity(XYZ[0]), white_xy(s))))


def test_luminous_transmittance_is_the_V_weighted_mean():
    """tau_v = sum(T S V) / sum(S V) with V = ybar (2 deg), computed directly."""
    s = Settings("D65")
    T = tilt(-0.001)
    cmfs = colour.MSDS_CMFS[OBSERVER]
    V = np.array([cmfs[w][1] for w in WL])
    S = np.array([colour.SDS_ILLUMINANTS["D65"][w] for w in WL])
    expected = np.sum(T * S * V) / np.sum(S * V)
    assert luminous_transmittance(spectra_to_XYZ(T, s)) == pytest.approx(expected, abs=1e-12)


def test_dominant_wavelength_of_a_narrow_band():
    s = Settings("D65")
    for centre in (470, 520, 580):
        band = np.where(np.abs(WL - centre) <= 5, 1.0, 0.0)
        wl, purity = dominant_wavelength(chromaticity(spectra_to_XYZ(band, s)), white_xy(s))
        assert wl == pytest.approx(centre, abs=2)
        assert 0.6 < purity <= 1.001  # the locus is nearly straight above 540 nm


def test_purple_gives_negative_complementary_wavelength():
    s = Settings("D65")
    magenta = np.where((WL < 450) | (WL > 630), 0.9, 0.1)
    wl, purity = dominant_wavelength(chromaticity(spectra_to_XYZ(magenta, s)), white_xy(s))
    assert -570 < wl < -490 and 0 < purity < 1


def test_dominant_wavelength_agrees_with_colour_science():
    pytest.importorskip("scipy")
    cmfs = colour.MSDS_CMFS[OBSERVER]
    white = white_xy(Settings("D65"))
    rng = np.random.default_rng(11)
    checked = 0
    for xy in white + rng.normal(0, 0.08, (200, 2)):
        if xy.min() < 0.02 or xy.sum() > 0.98:
            continue
        expected_wl = float(colour.dominant_wavelength(xy, white, cmfs)[0])
        if abs(expected_wl) > 690:  # the locus is degenerate above ~700 nm
            continue
        wl, purity = dominant_wavelength(xy, white)
        # colour returns the nearest tabulated wavelength; ColorLab interpolates
        assert wl == pytest.approx(expected_wl, abs=0.5)
        assert purity == pytest.approx(float(colour.excitation_purity(xy, white, cmfs)), abs=1e-9)
        checked += 1
    assert checked > 100


def test_tau_v_on_5nm_and_10nm_grids():
    """ISO 9050 sums D65 x V over a 10 nm table; ColorLab sums on its own grid. For every
    example the two differ by less than 0.001 percentage points."""
    from colorlab.importer import read_series
    from colorlab.synthetic import hysteresis_scan, same_at_550

    wl = np.arange(380.0, 781.0, 5.0)
    S = colour.SDS_ILLUMINANTS["D65"]
    V = colour.MSDS_CMFS[OBSERVER]
    weights = np.array([S[w] * V[w][1] for w in wl])
    every_10 = wl % 10 == 0
    for frame in (same_at_550(), hysteresis_scan(), hysteresis_scan(step_V=0.05)):
        for T in read_series(frame).spectra.values():
            tau_5 = np.sum(T * weights) / np.sum(weights)
            tau_10 = np.sum((T * weights)[every_10]) / np.sum(weights[every_10])
            assert abs(tau_5 - tau_10) * 100 < 1e-3
