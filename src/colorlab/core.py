"""Spectral colorimetry core: transmittance spectra -> XYZ -> CIELAB -> colour differences.

This module knows nothing about files or user interfaces. It accepts transmittance
fractions sampled on the grid of a :class:`Profile` and returns colour coordinates.

Computation (CIE 15 / ISO/CIE 11664-3 weighted-ordinate summation on an equally
spaced grid)::

    k = 100 / sum(S * ybar * dlambda)
    X = k * sum(T * S * xbar * dlambda)   (likewise Y, Z)

The reference white is the same sum with T = 1, so a perfect transmitter has Y = 100.
"""

from __future__ import annotations

import warnings
from dataclasses import dataclass
from functools import lru_cache

import numpy as np

with warnings.catch_warnings():
    # colour-science announces optional SciPy/Matplotlib features on import; ColorLab needs neither.
    warnings.filterwarnings("ignore", message=r'"(SciPy|Matplotlib)" related API features')
    import colour

OBSERVER = "CIE 1931 2 Degree Standard Observer"
OBSERVER_10 = "CIE 1964 10 Degree Standard Observer"
OBSERVERS = {"2": OBSERVER, "10": OBSERVER_10}  # short name -> colour-science table
ILLUMINANTS = ("D65", "A")
DELTA_E_METHODS = {"dE00": "CIE 2000", "dEab": "CIE 1976"}


@dataclass(frozen=True)
class Profile:
    """A wavelength grid on which colour is computed."""

    name: str
    start: float
    end: float
    step: float

    @property
    def shape(self) -> colour.SpectralShape:
        return colour.SpectralShape(self.start, self.end, self.step)

    @property
    def wavelengths(self) -> np.ndarray:
        return np.arange(self.start, self.end + self.step / 2, self.step)


VISIBLE = Profile("visible-380-780nm-5nm", 380.0, 780.0, 5.0)
FULL = Profile("full-360-830nm-1nm", 360.0, 830.0, 1.0)
PROFILES = {"visible": VISIBLE, "full": FULL}

ILLUMINANT_SOURCES = {
    "D65": "CIE D65 table (colour-science, 300-780 nm, 5 nm), linearly interpolated; 785-830 nm "
           "from the CIE daylight basis functions at xy = (0.31271, 0.32902), scaled to the "
           "table at 780 nm",
    "A": "CIE illuminant A formula (Planckian, 2848 K, c2 = 1.435e-2 m K), evaluated on the grid",
}


@dataclass(frozen=True)
class Settings:
    illuminant: str = "D65"
    observer: str = OBSERVER
    profile: Profile = VISIBLE

    def __post_init__(self) -> None:
        if self.illuminant not in ILLUMINANTS:
            raise ValueError(f"illuminant must be one of {ILLUMINANTS}, got {self.illuminant!r}")
        if self.observer not in OBSERVERS.values():
            raise ValueError(f"observer must be one of {tuple(OBSERVERS.values())}")
        if self.profile not in PROFILES.values():
            raise ValueError(f"profile must be one of {tuple(PROFILES)}")

    @property
    def observer_label(self) -> str:
        return "10°" if self.observer == OBSERVER_10 else "2°"

    @property
    def is_tau_v(self) -> bool:
        """Y/100 is the luminous transmittance tau_v of ISO 9050 only for D65 and V = 2° ybar."""
        return self.illuminant == "D65" and self.observer == OBSERVER

    def label(self) -> str:
        p = self.profile
        return f"{self.illuminant}, {self.observer_label}, {p.start:g}-{p.end:g} nm / {p.step:g} nm"

    def to_dict(self) -> dict:
        return {
            "illuminant": self.illuminant,
            "illuminant_source": ILLUMINANT_SOURCES[self.illuminant],
            "observer": self.observer,
            "profile": self.profile.name,
            "wavelength_start_nm": self.profile.start,
            "wavelength_end_nm": self.profile.end,
            "wavelength_step_nm": self.profile.step,
            "integration": "weighted-ordinate summation (colour sd_to_XYZ_integration)",
            "white": "perfect transmitter (T = 1) under the same illuminant, observer and grid",
            "luminous_T": "Y/100; equals tau_v (ISO 9050) only for D65 with the 2° observer",
            "ciede2000_kL_kC_kH": [1, 1, 1],
            "colour_science_version": colour.__version__,
            "numpy_version": np.__version__,
        }


def illuminant_values(name: str, wavelengths: np.ndarray) -> np.ndarray:
    """Relative spectral power of a CIE illuminant at ``wavelengths`` (nm); see
    ILLUMINANT_SOURCES. Linear interpolation, never extrapolation."""
    wavelengths = np.asarray(wavelengths, dtype=float)
    if name == "A":
        sd = colour.colorimetry.sd_CIE_standard_illuminant_A(
            colour.SpectralShape(float(wavelengths.min()), float(wavelengths.max()), 1))
        return np.interp(wavelengths, np.asarray(sd.wavelengths), np.asarray(sd.values))
    table = colour.SDS_ILLUMINANTS[name]
    wl, values = np.asarray(table.wavelengths, float), np.asarray(table.values, float)
    if wavelengths.max() > wl[-1]:
        daylight = colour.sd_CIE_illuminant_D_series(np.array([0.31271, 0.32902]))
        dwl, dval = np.asarray(daylight.wavelengths, float), np.asarray(daylight.values, float)
        tail = dwl > wl[-1]
        scale = values[-1] / np.interp(wl[-1], dwl, dval)
        wl, values = np.r_[wl, dwl[tail]], np.r_[values, dval[tail] * scale]
    if wavelengths.min() < wl[0] or wavelengths.max() > wl[-1]:
        raise ValueError(f"illuminant {name} is not defined over {wavelengths.min():g}-"
                         f"{wavelengths.max():g} nm")
    return np.interp(wavelengths, wl, values)


@lru_cache(maxsize=None)
def tables(settings: Settings) -> tuple[np.ndarray, np.ndarray]:
    """Return (cmfs[n, 3], illuminant[n]) on the profile grid.

    The observer tables are tabulated at 1 nm over 360-830 nm, so every profile grid point
    is a tabulated value (no interpolation of the observer)."""
    wavelengths = settings.profile.wavelengths
    cmfs = colour.MSDS_CMFS[settings.observer]
    cmf_wl = np.asarray(cmfs.wavelengths, float)
    index = np.searchsorted(cmf_wl, wavelengths)
    if index.max() >= cmf_wl.size or not np.allclose(cmf_wl[index], wavelengths):
        raise ValueError(f"observer table does not contain every point of {settings.profile.name}")
    return np.asarray(cmfs.values, float)[index], illuminant_values(settings.illuminant, wavelengths)


def spectra_to_XYZ(transmittance: np.ndarray, settings: Settings = Settings()) -> np.ndarray:
    """XYZ (0-100 scale) for one spectrum [n_wl] or a stack of spectra [n_states, n_wl]."""
    T = np.asarray(transmittance, dtype=float)
    n_wl = settings.profile.wavelengths.size
    if T.shape[-1] != n_wl:
        raise ValueError(f"expected {n_wl} samples on {settings.profile.name}, got {T.shape[-1]}")
    cmfs, illuminant = tables(settings)
    shape = settings.profile.shape
    cmfs_sd = colour.MultiSpectralDistributions(cmfs, shape.wavelengths)
    illuminant_sd = colour.SpectralDistribution(illuminant, shape.wavelengths)
    return colour.colorimetry.sd_to_XYZ_integration(
        T, cmfs=cmfs_sd, illuminant=illuminant_sd, shape=shape
    )


def clear_caches() -> None:
    """Forget cached observer/illuminant tables and white points (e.g. after patching data)."""
    tables.cache_clear()
    white_XYZ.cache_clear()


@lru_cache(maxsize=None)
def white_XYZ(settings: Settings = Settings()) -> np.ndarray:
    """XYZ of the perfect transmitter; cached and read-only."""
    white = np.asarray(spectra_to_XYZ(np.ones(settings.profile.wavelengths.size), settings))
    white.setflags(write=False)
    return white


def XYZ_to_Lab(XYZ: np.ndarray, settings: Settings = Settings()) -> np.ndarray:
    """CIELAB relative to the perfect-transmitter white of the same settings."""
    return colour.XYZ_to_Lab(np.asarray(XYZ, dtype=float) / 100, white_xy(settings))


def white_xy(settings: Settings = Settings()) -> np.ndarray:
    return colour.XYZ_to_xy(white_XYZ(settings) / 100)


def chromaticity(XYZ: np.ndarray) -> np.ndarray:
    """CIE 1931 xy. NaN for black (X + Y + Z = 0), where chromaticity is undefined."""
    XYZ = np.asarray(XYZ, dtype=float)
    total = XYZ.sum(axis=-1, keepdims=True)
    with np.errstate(invalid="ignore", divide="ignore"):
        xy = XYZ[..., :2] / total
    return np.where(total > 0, xy, np.nan)


def luminous_transmittance(XYZ: np.ndarray) -> np.ndarray:
    """Y / 100: the illuminant-weighted luminous transmittance (0-1).

    With D65 and the 2° observer (ybar = V(lambda)) this is the luminous
    transmittance tau_v used for glazing (ISO 9050 / EN 410), here summed on the grid of
    the profile (5 nm or 1 nm) instead of the 10 nm table of ISO 9050.
    """
    return np.asarray(XYZ, dtype=float)[..., 1] / 100


def eye_sensitivity(wavelength_nm: float, observer: str = OBSERVER) -> float:
    """ybar(lambda) / max ybar of the observer: how sensitive the eye is to light of this
    wavelength, relative to its most sensitive wavelength. For the 2° observer ybar is the
    photopic luminous efficiency V(lambda). Linear between table points, 0 outside the table
    (360-830 nm)."""
    cmfs = colour.MSDS_CMFS[observer]
    ybar = np.asarray(cmfs.values, dtype=float)[:, 1]
    return float(np.interp(wavelength_nm, np.asarray(cmfs.wavelengths, dtype=float),
                           ybar / ybar.max(), left=0.0, right=0.0))


@lru_cache(maxsize=None)
def spectral_locus(observer: str = OBSERVER) -> tuple[np.ndarray, np.ndarray]:
    """(wavelengths, xy) of the spectral locus at the observer table's own spacing."""
    cmfs = colour.MSDS_CMFS[observer]
    values = np.asarray(cmfs.values, dtype=float)
    return np.asarray(cmfs.wavelengths, dtype=float), values[:, :2] / values.sum(axis=1, keepdims=True)


def _first_hit(origin, direction, starts, ends):
    """Nearest t > 0 at which origin + t*direction crosses a segment; (t, index, s) or None."""
    edge = ends - starts
    denom = direction[0] * edge[:, 1] - direction[1] * edge[:, 0]
    rel = starts - origin
    with np.errstate(invalid="ignore", divide="ignore"):
        t = (rel[:, 0] * edge[:, 1] - rel[:, 1] * edge[:, 0]) / denom
        s = (rel[:, 0] * direction[1] - rel[:, 1] * direction[0]) / denom
    ok = (np.abs(denom) > 1e-15) & (t > 0) & (s >= -1e-12) & (s <= 1 + 1e-12)
    if not ok.any():
        return None
    i = int(np.flatnonzero(ok)[np.argmin(t[ok])])
    return float(t[i]), i, float(np.clip(s[i], 0, 1))


def dominant_wavelength(xy: np.ndarray, white: np.ndarray,
                        observer: str = OBSERVER) -> tuple[float, float]:
    """(dominant wavelength in nm, excitation purity) of one chromaticity.

    The ray from the white point through ``xy`` is intersected with the spectral locus.
    If it meets the purple line instead, the complementary wavelength (CIE: λc) is
    returned with a negative sign, as colour-science does, and purity is measured to the
    purple line.
    Returns (nan, nan) for black or for colours within 1e-5 of the white point.
    Above about 700 nm the locus barely moves, so dominant wavelengths there are
    ill-conditioned.
    """
    xy, white = np.asarray(xy, float), np.asarray(white, float)
    direction = xy - white
    if not np.all(np.isfinite(xy)) or np.hypot(*direction) < 1e-5:
        return float("nan"), float("nan")
    wl, locus = spectral_locus(observer)
    hit = _first_hit(white, direction, locus[:-1], locus[1:])
    purple = _first_hit(white, direction, locus[[-1]], locus[[0]])
    if hit and (not purple or hit[0] <= purple[0]):
        t, i, s = hit
        return float(wl[i] + s * (wl[i + 1] - wl[i])), 1.0 / t
    t_purple = purple[0]
    back = _first_hit(white, -direction, locus[:-1], locus[1:])
    t, i, s = back
    return -float(wl[i] + s * (wl[i + 1] - wl[i])), 1.0 / t_purple


def delta_E(lab_1: np.ndarray, lab_2: np.ndarray, metric: str = "dE00") -> np.ndarray:
    """Colour difference between CIELAB values. ``metric`` is 'dE00' or 'dEab'."""
    if metric not in DELTA_E_METHODS:
        raise ValueError(f"metric must be one of {tuple(DELTA_E_METHODS)}")
    return colour.delta_E(np.asarray(lab_1, float), np.asarray(lab_2, float),
                          method=DELTA_E_METHODS[metric])


@dataclass(frozen=True)
class DisplayColour:
    hex: str
    out_of_gamut: bool


def display_colours(XYZ: np.ndarray, settings: Settings = Settings()) -> list[DisplayColour]:
    """Approximate sRGB swatches for a stack of XYZ values [n, 3]; screens only.

    The white point of the settings is adapted to D65 with Bradford. Out-of-gamut
    colours are clipped for display and flagged; reported XYZ/Lab are never changed.
    """
    linear = np.atleast_2d(colour.XYZ_to_sRGB(np.atleast_2d(np.asarray(XYZ, float)) / 100,
                                              illuminant=white_xy(settings),
                                              chromatic_adaptation_transform="Bradford",
                                              apply_cctf_encoding=False))
    tolerance = 1e-6
    out = np.any((linear < -tolerance) | (linear > 1 + tolerance), axis=1)
    rgb = np.round(colour.models.eotf_inverse_sRGB(np.clip(linear, 0, 1)) * 255).astype(int)
    return [DisplayColour("#{:02x}{:02x}{:02x}".format(*c), bool(o)) for c, o in zip(rgb, out)]


def display_colour(XYZ: np.ndarray, settings: Settings = Settings()) -> DisplayColour:
    """Approximate sRGB swatch of one XYZ value; see :func:`display_colours`."""
    return display_colours(XYZ, settings)[0]
