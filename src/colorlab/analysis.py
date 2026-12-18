"""Colour coordinates for every state of a series, and differences between states."""

from __future__ import annotations

from dataclasses import asdict, dataclass

import numpy as np
import pandas as pd

from .core import (FULL, OBSERVER, VISIBLE, Settings, XYZ_to_Lab, chromaticity, delta_E,
                   display_colours, dominant_wavelength, eye_sensitivity, luminous_transmittance,
                   spectra_to_XYZ, white_xy)
from .importer import UNREPORTED, Series, spectra_on

# States are only compared when these describe the same physical measurement.
COMPARABILITY = ("optical_reference", "geometry")
COLOUR_COLUMNS = ("X", "Y", "Z", "x", "y", "luminous_T", "L*", "a*", "b*",
                  "dominant_wavelength_nm", "excitation_purity", "dE00", "dEab", "d_luminous_T")


def compute(series: Series, settings: Settings = Settings(),
            reference: str | None = None) -> pd.DataFrame:
    """One row per state in measurement order.

    ``reference`` is a state_id; by default the first computable state. dE columns
    are NaN for states without colour or whose optical reference/geometry differ
    from the reference state ('note' says why).
    """
    if series.profile != settings.profile:
        raise ValueError("series was resampled for a different profile than the settings")
    out = series.states.copy()
    ids = series.computable
    for col in COLOUR_COLUMNS:
        out[col] = np.nan
    out["srgb_hex"] = ""
    out["out_of_srgb_gamut"] = False
    errors: dict[str, list[str]] = {}
    for issue in series.issues:
        if issue.level == "error" and issue.state_id is not None:
            errors.setdefault(issue.state_id, []).append(issue.message)
    out["note"] = [("; ".join(errors[s]) if s in errors else "") for s in out["state_id"]]

    if not ids:
        out["reference_state"] = ""
        return out
    if reference is None:
        reference = ids[0]
    if reference not in ids:
        raise ValueError(f"reference state {reference!r} has no computed colour")

    rows = np.flatnonzero(out["state_id"].isin(ids).to_numpy())  # same order as ids
    T = np.stack([series.spectra[s] for s in out["state_id"].iloc[rows]])
    XYZ = np.atleast_2d(spectra_to_XYZ(T, settings))
    lab = np.atleast_2d(XYZ_to_Lab(XYZ, settings))
    xy = np.atleast_2d(chromaticity(XYZ))
    white = white_xy(settings)
    dominant = np.array([dominant_wavelength(p, white, settings.observer) for p in xy])
    swatches = display_colours(XYZ, settings)

    col = out.columns.get_loc
    out.iloc[rows, [col("X"), col("Y"), col("Z")]] = XYZ
    out.iloc[rows, [col("L*"), col("a*"), col("b*")]] = lab
    out.iloc[rows, [col("x"), col("y")]] = xy
    out.iloc[rows, col("luminous_T")] = luminous_transmittance(XYZ)
    out.iloc[rows, [col("dominant_wavelength_nm"), col("excitation_purity")]] = dominant
    out.iloc[rows, col("srgb_hex")] = [s.hex for s in swatches]
    out.iloc[rows, col("out_of_srgb_gamut")] = [s.out_of_gamut for s in swatches]

    ref = out.loc[out["state_id"] == reference].iloc[0]
    differs = {c: (out[c].iloc[rows] != ref[c]).to_numpy() for c in COMPARABILITY}
    comparable = ~np.any(np.stack(list(differs.values())), axis=0)
    for i in np.flatnonzero(~comparable):
        names = [c for c in COMPARABILITY if differs[c][i]]
        out.iloc[rows[i], col("note")] = f"not compared with reference: different {', '.join(names)}"
    same = rows[comparable]
    if same.size:
        ref_lab = ref[["L*", "a*", "b*"]].to_numpy(float)
        lab_same = lab[comparable]
        out.iloc[same, col("dE00")] = np.atleast_1d(delta_E(ref_lab, lab_same, "dE00"))
        out.iloc[same, col("dEab")] = np.atleast_1d(delta_E(ref_lab, lab_same, "dEab"))
        out.iloc[same, col("d_luminous_T")] = (out["luminous_T"].iloc[same].to_numpy()
                                               - ref["luminous_T"])
    out["reference_state"] = reference
    return out


def compare(results: pd.DataFrame, state_a: str, state_b: str) -> dict:
    """Difference between two computed states, with what was compared."""
    a = results.loc[results["state_id"] == state_a].iloc[0]
    b = results.loc[results["state_id"] == state_b].iloc[0]
    if a["status"] != "ok" or b["status"] != "ok":
        raise ValueError("both states need a computed colour")
    mismatch = [c for c in COMPARABILITY if a[c] != b[c]]
    if mismatch:
        raise ValueError(f"states are not comparable: different {', '.join(mismatch)}")
    lab_a = a[["L*", "a*", "b*"]].to_numpy(float)
    lab_b = b[["L*", "a*", "b*"]].to_numpy(float)
    keys = ("sequence", "potential_V", "time_s", "cycle", "branch")
    return {
        "a": {"state_id": state_a, **{k: _plain(a[k]) for k in keys}},
        "b": {"state_id": state_b, **{k: _plain(b[k]) for k in keys}},
        "optical_reference": a["optical_reference"],
        "geometry": a["geometry"],
        "dE00": float(delta_E(lab_a, lab_b, "dE00")),
        "dEab": float(delta_E(lab_a, lab_b, "dEab")),
        "dL*": float(lab_b[0] - lab_a[0]),
        "da*": float(lab_b[1] - lab_a[1]),
        "db*": float(lab_b[2] - lab_a[2]),
        "d_luminous_T": float(b["luminous_T"] - a["luminous_T"]),
    }


def _plain(value):
    if isinstance(value, (np.floating, float)):
        return None if np.isnan(value) else float(value)
    if isinstance(value, np.integer):
        return int(value)
    return value


# One film measured in one way: states that differ only in cycle or replicate_id are
# repeated scans of the same film.
FILM = ("sample_id", "specimen_id", "optical_reference", "geometry")
# One scan of one film: forward and reverse states are paired within a run.
RUN = ("sample_id", "specimen_id", "replicate_id", "cycle")

CYCLE_VARIATION_COLUMNS = ["sample_id", "specimen_id", "branch", "potential_V", "runs",
                           "states", "comparisons", "max_dE00", "mean_dE00", "note"]


def _clusters(values: np.ndarray, tolerance: float) -> list[np.ndarray]:
    """Indices of ``values`` grouped so that each group lies within ``tolerance`` of its
    smallest value."""
    order = np.argsort(values, kind="stable")
    groups, start = [], 0
    for k in range(1, len(order) + 1):
        if k == len(order) or values[order[k]] - values[order[start]] > tolerance:
            groups.append(order[start:k])
            start = k
    return groups


def cycle_variation(results: pd.DataFrame, tolerance_V: float = 1e-3) -> pd.DataFrame:
    """Colour differences between repeated scans of the same state (cycle-to-cycle variation).

    States are repeats when they belong to the same film (sample, specimen, optical
    reference and geometry), the same branch and the same potential (within
    ``tolerance_V``), but to different runs: another cycle or another replicate_id.
    One row per such group with at least two runs: ``max_dE00`` and ``mean_dE00`` over all
    pairs of states from different runs. Different specimens are never compared here
    (that would be specimen-to-specimen reproducibility). The film may change between
    cycles, so the result combines measurement precision with any drift of the film: it
    is not a repeatability in the metrological sense (VIM 2.20). Without a declared branch, a
    group in which one run holds several states is left out, because its forward and
    reverse states cannot be told apart. States of potential-step experiments (see
    :func:`switching`) are left out: there the states at one potential follow the response
    of the film over time and are not repeats.
    """
    kinetic = {s for previous, step in _steps(results, tolerance_V)
               for s in (*previous["state_id"], *step["state_id"])}
    usable = results[(results["status"] == "ok") & results["potential_V"].notna()
                     & ~results["state_id"].isin(kinetic)]
    rows = []
    for key, group in usable.groupby([*FILM, "branch"], sort=False):
        film, branch = key[:-1], key[-1]
        potentials = group["potential_V"].to_numpy(float)
        for members in _clusters(potentials, tolerance_V):
            states = group.iloc[members].sort_values("sequence")
            runs = list(zip(states["replicate_id"], states["cycle"]))
            if len(set(runs)) < 2:
                continue
            row = {"sample_id": film[0], "specimen_id": film[1], "branch": branch,
                   "potential_V": float(states["potential_V"].iloc[0]),
                   "runs": len(set(runs)), "states": ";".join(states["state_id"]),
                   "comparisons": 0, "max_dE00": np.nan, "mean_dE00": np.nan, "note": ""}
            if branch == UNREPORTED and len(set(runs)) < len(runs):
                row["note"] = ("no branch given and one run has several states at this "
                               "potential: forward and reverse cannot be told apart")
                rows.append(row)
                continue
            lab = states[["L*", "a*", "b*"]].to_numpy(float)
            i, j = np.triu_indices(len(states), k=1)
            different = np.array([runs[a] != runs[b] for a, b in zip(i, j)], dtype=bool)
            de = np.atleast_1d(delta_E(lab[i[different]], lab[j[different]], "dE00"))
            row.update(comparisons=int(de.size), max_dE00=float(de.max()),
                       mean_dE00=float(de.mean()))
            rows.append(row)
    out = pd.DataFrame(rows, columns=CYCLE_VARIATION_COLUMNS)
    return out.sort_values(["sample_id", "specimen_id", "potential_V", "branch"],
                           kind="stable").reset_index(drop=True)


def cycle_variation_summary(repeat: pd.DataFrame) -> dict | None:
    """How large cycle-to-cycle differences are over the whole series, or None without
    repeated scans."""
    valid = repeat.dropna(subset=["max_dE00"])
    if valid.empty:
        return None
    worst = valid.loc[valid["max_dE00"].idxmax()]
    return {"groups": int(len(valid)), "comparisons": int(valid["comparisons"].sum()),
            "max_runs": int(valid["runs"].max()), "min_runs": int(valid["runs"].min()),
            "max_dE00": float(worst["max_dE00"]),
            "at_potential_V": float(worst["potential_V"]), "branch": worst["branch"],
            "median_dE00": float(valid["mean_dE00"].median())}


HYSTERESIS_COLUMNS = ["cycle", "potential_V", "forward_state", "reverse_state",
                      "forward_sequence", "reverse_sequence", "dE00", "dEab", "dL*", "da*",
                      "db*", "d_luminous_T", "cycle_variation_dE00", "cycle_variation_runs", "ratio_to_cycle_variation",
                      "exceeds_cycle_variation", "note"]


def hysteresis_pairs(results: pd.DataFrame, tolerance_V: float = 1e-3) -> pd.DataFrame:
    """Forward and reverse states measured at the same potential within one run.

    A run is one cycle of one replicate of one specimen. Potentials are matched within
    ``tolerance_V``; nothing is interpolated, so a potential measured on only one branch
    (e.g. the turning point) has no pair. Differences are reverse minus forward. Needs
    'branch' to be 'forward'/'reverse' (declared in the file or derived with
    ``infer_branches``).

    When the film was scanned more than once (see :func:`cycle_variation`), every pair also
    gets ``cycle_variation_dE00``: the largest ΔE00 between repeats of the same branch at this
    potential, forward or reverse. ``exceeds_cycle_variation`` says whether the forward/reverse
    difference is larger than that, and ``ratio_to_cycle_variation`` by how much. With no repeats
    at this potential these columns stay empty.
    """
    rows = []
    usable = results[(results["status"] == "ok") & results["potential_V"].notna()]
    repeat = cycle_variation(results, tolerance_V).dropna(subset=["max_dE00"])
    for run, group in usable.groupby(list(RUN), sort=False):
        cycle = run[-1]
        group = group.sort_values("sequence")
        forward = group[group["branch"] == "forward"]
        reverse = group[group["branch"] == "reverse"]
        for _, f in forward.iterrows():
            match = reverse[np.abs(reverse["potential_V"] - f["potential_V"]) <= tolerance_V]
            if match.empty:
                continue
            r = match.iloc[0]
            row = {"cycle": cycle, "potential_V": float(f["potential_V"]),
                   "forward_state": f["state_id"], "reverse_state": r["state_id"],
                   "forward_sequence": f["sequence"], "reverse_sequence": r["sequence"],
                   "note": "several reverse states at this potential; the first is used"
                   if len(match) > 1 else ""}
            try:
                diff = compare(results, f["state_id"], r["state_id"])
                row.update({k: diff[k] for k in ("dE00", "dEab", "dL*", "da*", "db*",
                                                 "d_luminous_T")})
            except ValueError as error:
                row["note"] = str(error)
            here = repeat[(repeat["sample_id"] == f["sample_id"])
                          & (repeat["specimen_id"] == f["specimen_id"])
                          & (np.abs(repeat["potential_V"] - f["potential_V"]) <= tolerance_V)]
            if len(here) and "dE00" in row:
                limit = float(here["max_dE00"].max())
                row.update(cycle_variation_dE00=limit, cycle_variation_runs=int(here["runs"].min()),
                           ratio_to_cycle_variation=row["dE00"] / limit if limit > 0 else np.inf,
                           exceeds_cycle_variation=bool(row["dE00"] > limit))
            rows.append(row)
    return pd.DataFrame(rows, columns=HYSTERESIS_COLUMNS)


def hysteresis_summary(pairs: pd.DataFrame) -> dict | None:
    """Largest and mean forward/reverse difference, or None without pairs.

    ``judged`` counts the pairs with a repeat difference at their potential and
    ``exceeding`` those whose forward/reverse difference is larger than it."""
    valid = pairs.dropna(subset=["dE00"])
    if valid.empty:
        return None
    worst = valid.loc[valid["dE00"].idxmax()]
    judged = valid.dropna(subset=["cycle_variation_dE00"])
    return {"pairs": int(len(valid)), "max_dE00": float(worst["dE00"]),
            "at_potential_V": float(worst["potential_V"]), "cycle": worst["cycle"],
            "mean_dE00": float(valid["dE00"].mean()), "judged": int(len(judged)),
            "exceeding": int(judged["exceeds_cycle_variation"].astype(bool).sum())}


PROFILE_CHECK_COLUMNS = ["state_id", "sequence", "L*_full", "a*_full", "b*_full",
                         "L*_visible", "a*_visible", "b*_visible", "dE00_full_vs_visible",
                         "note"]


def profile_check(series: Series, settings: Settings = Settings()) -> pd.DataFrame:
    """Colour on the full (360-830 nm, 1 nm) and the visible (380-780 nm, 5 nm) profile.

    Same illuminant and observer; only states measured densely enough for the full profile
    are compared. The ΔE00 shows how much the shorter, coarser profile changes the result
    for this measurement. States that cannot use the full profile are listed with the reason.
    """
    full_spectra, reasons = spectra_on(series, FULL)
    visible_spectra, _ = spectra_on(series, VISIBLE)
    rows = []
    both = [s for s in series.states["state_id"] if s in full_spectra and s in visible_spectra]
    if both:
        labs = {}
        for profile, spectra in ((FULL, full_spectra), (VISIBLE, visible_spectra)):
            s = Settings(settings.illuminant, settings.observer, profile)
            labs[profile.name] = np.atleast_2d(
                XYZ_to_Lab(spectra_to_XYZ(np.stack([spectra[i] for i in both]), s), s))
        full, visible = labs[FULL.name], labs[VISIBLE.name]
        de = np.atleast_1d(delta_E(full, visible, "dE00"))
        for i, sid in enumerate(both):
            rows.append({"state_id": sid, "L*_full": full[i, 0], "a*_full": full[i, 1],
                         "b*_full": full[i, 2], "L*_visible": visible[i, 0],
                         "a*_visible": visible[i, 1], "b*_visible": visible[i, 2],
                         "dE00_full_vs_visible": float(de[i]), "note": ""})
    for sid, reason in reasons.items():
        rows.append({"state_id": sid, "note": f"full profile not possible: {reason}"})
    out = pd.DataFrame(rows, columns=PROFILE_CHECK_COLUMNS)
    order = series.states.set_index("state_id")["sequence"]
    out["sequence"] = out["state_id"].map(order)
    return out.sort_values("sequence", kind="stable").reset_index(drop=True)


# Single-wavelength optical contrast next to the colour difference. Electrochromic switching
# is usually reported as the transmittance change at one wavelength; these functions show
# where that number and the colour of the film tell different stories.

VISIBLE_RANGE_NM = (380.0, 780.0)
SINGLE_WAVELENGTH_COLUMNS = ["state_id", "sequence", "potential_V", "time_s", "cycle", "branch",
                             "wavelength_nm", "T_percent", "dT_percent", "dA", "dE00", "note"]
SAME_T_COLUMNS = ["state_a", "state_b", "T_a_percent", "T_b_percent", "dE00"]


# Below this share of its peak sensitivity the eye is close to blind, and a contrast at that
# wavelength says little about the visible change. Only used to add a hint to the output.
LOW_EYE_SENSITIVITY = 0.01


def percent_of_peak(sensitivity: float) -> str:
    """Eye sensitivity as a percentage of its peak, e.g. '57 %' or '0.019 %'."""
    value = 100 * sensitivity
    return f"{value:.0f} %" if value >= 10 else f"{value:.2g} %"


def contrast_wavelength(series: Series, results: pd.DataFrame) -> float | None:
    """Grid wavelength within 380-780 nm where the transmittance of a state differs most
    from the reference state, or None when no compared state differs from it."""
    compared = results[results["dE00"].notna()]
    if len(compared) < 2:
        return None
    wl = series.profile.wavelengths
    keep = (wl >= VISIBLE_RANGE_NM[0]) & (wl <= VISIBLE_RANGE_NM[1])
    ref = series.spectra[results["reference_state"].iloc[0]][keep]
    T = np.stack([series.spectra[s][keep] for s in compared["state_id"]])
    change = np.abs(T - ref).max(axis=0)
    if not change.max() > 0:
        return None
    return float(wl[keep][int(np.argmax(change))])


def _measured_T(measured: pd.DataFrame, wavelength_nm: float) -> tuple[float, str]:
    """Measured transmittance at one wavelength; linear between the two neighbouring points
    when that wavelength itself was not measured. Never extrapolated."""
    m = measured.sort_values("wavelength_nm")
    wl, T = m["wavelength_nm"].to_numpy(float), m["T"].to_numpy(float)
    if wavelength_nm < wl[0] or wavelength_nm > wl[-1]:
        return np.nan, f"{wavelength_nm:g} nm is outside the measured range"
    exact = np.isclose(wl, wavelength_nm, rtol=0, atol=1e-9)
    if exact.any():
        return float(T[exact][0]), ""
    i = int(np.searchsorted(wl, wavelength_nm))
    return (float(np.interp(wavelength_nm, wl, T)),
            f"interpolated between {wl[i - 1]:g} and {wl[i]:g} nm")


def single_wavelength(series: Series, results: pd.DataFrame,
                      wavelength_nm: float | None = None) -> pd.DataFrame:
    """Transmittance at one wavelength for every state compared with the reference.

    ``wavelength_nm`` defaults to :func:`contrast_wavelength`. T comes from the measured
    spectrum, not the resampled grid. dT_percent is the change from the reference state in
    percentage points, dA = A - A_ref = -log10(T / T_ref) the change in decadic absorbance,
    and dE00 the colour difference from the same reference.
    """
    if wavelength_nm is None:
        wavelength_nm = contrast_wavelength(series, results)
    compared = results[results["dE00"].notna()]
    if wavelength_nm is None or compared.empty:
        return pd.DataFrame(columns=SINGLE_WAVELENGTH_COLUMNS)
    rows = []
    for _, r in compared.iterrows():
        T, note = _measured_T(series.measured[r["state_id"]], wavelength_nm)
        rows.append({**{c: r[c] for c in ("state_id", "sequence", "potential_V", "time_s",
                                          "cycle", "branch", "dE00")},
                     "wavelength_nm": float(wavelength_nm), "T": T, "note": note})
    out = pd.DataFrame(rows)
    ref_T = out.loc[out["state_id"] == results["reference_state"].iloc[0], "T"].iloc[0]
    out["T_percent"] = 100 * out["T"]
    out["dT_percent"] = 100 * (out["T"] - ref_T)
    with np.errstate(divide="ignore", invalid="ignore"):
        ratio = out["T"].to_numpy(float) / ref_T
        out["dA"] = np.where(ratio > 0, -np.log10(np.where(ratio > 0, ratio, 1)), np.nan) + 0.0
    return out[SINGLE_WAVELENGTH_COLUMNS].reset_index(drop=True)


def same_transmittance_pairs(table: pd.DataFrame, results: pd.DataFrame,
                             same_T_percent: float = 1.0) -> pd.DataFrame:
    """Pairs of states whose transmittance at the wavelength differs by at most
    ``same_T_percent`` percentage points, with the colour difference between them,
    largest first."""
    valid = table.dropna(subset=["T_percent"])
    if len(valid) < 2:
        return pd.DataFrame(columns=SAME_T_COLUMNS)
    T = valid["T_percent"].to_numpy(float)
    i, j = np.triu_indices(len(valid), 1)
    close = np.abs(T[i] - T[j]) <= same_T_percent
    i, j = i[close], j[close]
    if not i.size:
        return pd.DataFrame(columns=SAME_T_COLUMNS)
    lab = (results.set_index("state_id").loc[valid["state_id"], ["L*", "a*", "b*"]]
           .to_numpy(float))
    ids = valid["state_id"].to_numpy()
    out = pd.DataFrame({"state_a": ids[i], "state_b": ids[j], "T_a_percent": T[i],
                        "T_b_percent": T[j],
                        "dE00": np.atleast_1d(delta_E(lab[i], lab[j], "dE00"))})
    return out.sort_values("dE00", ascending=False, kind="stable").reset_index(drop=True)


def single_wavelength_summary(table: pd.DataFrame, results: pd.DataFrame,
                              same_T_percent: float = 1.0,
                              observer: str = OBSERVER) -> dict | None:
    """What the single wavelength misses, or None without two compared states.

    ``eye_sensitivity`` is ybar at the wavelength relative to its peak (:func:`eye_sensitivity`
    of the observer), so that a wavelength where the eye barely sees can be recognised.

    ``same_T_*`` describe the pairs of states with the same transmittance (within
    ``same_T_percent``) and the largest colour difference among them. ``ordered_differently``
    counts the pairs of states whose order by the size of the transmittance change from the
    reference, |dT|, is opposite to their order by dE00; pairs whose |dT| differ by no more
    than ``same_T_percent`` are not counted, and ``order_pairs`` is the number compared.
    """
    valid = table.dropna(subset=["T_percent"])
    if len(valid) < 2:
        return None
    same = same_transmittance_pairs(table, results, same_T_percent)
    size, de = valid["dT_percent"].abs().to_numpy(float), valid["dE00"].to_numpy(float)
    i, j = np.triu_indices(len(valid), 1)
    ordered = np.abs(size[i] - size[j]) > same_T_percent
    opposite = ordered & ((size[i] - size[j]) * (de[i] - de[j]) < 0)
    by_dT = valid.loc[valid["dT_percent"].abs().idxmax()]
    by_dE = valid.loc[valid["dE00"].idxmax()]
    summary = {
        "wavelength_nm": float(valid["wavelength_nm"].iloc[0]), "states": int(len(valid)),
        "eye_sensitivity": eye_sensitivity(float(valid["wavelength_nm"].iloc[0]), observer),
        "same_T_percent": float(same_T_percent),
        "max_abs_dT_percent": float(abs(by_dT["dT_percent"])), "max_dT_state": by_dT["state_id"],
        "dE00_at_max_dT": float(by_dT["dE00"]),
        "max_dE00": float(by_dE["dE00"]), "max_dE00_state": by_dE["state_id"],
        "dT_at_max_dE00": float(by_dE["dT_percent"]),
        "same_T_pairs": int(len(same)), "order_pairs": int(ordered.sum()),
        "ordered_differently": int(opposite.sum()),
    }
    if len(same):
        top = same.iloc[0]
        summary.update({"same_T_max_dE00": float(top["dE00"]), "same_T_state_a": top["state_a"],
                        "same_T_state_b": top["state_b"]})
    return summary


# Measurement uncertainty. The stated uncertainty of the measured transmittance is
# propagated through the whole colour calculation by a Monte Carlo method (JCGM 101:2008,
# GUM Supplement 1). Correlations between wavelengths matter (CIE 198-SP2:2018): noise that
# is independent at every point largely averages out in the colour sums, whereas an offset
# or a scale error that moves the whole spectrum does not, so the components are kept apart.

@dataclass(frozen=True)
class Uncertainty:
    """Standard uncertainties of the measured transmittance, each with a normal distribution.

    ``noise_percent``: independent at every measured point, in percentage points of T.
    ``offset_percent``: one additive offset per spectrum, in percentage points (e.g. zero
    level or stray light). ``scale_percent``: one relative factor per spectrum, in percent of
    T (e.g. drift of the 100 % line between the baseline and the scan). ``wavelength_nm``: one
    shift of the wavelength axis shared by every spectrum of the series (calibration of the
    instrument). Offset and scale are drawn independently for every spectrum, as for drift
    between scans; an error that is the same in every spectrum would cancel in differences.
    """

    noise_percent: float = 0.0
    offset_percent: float = 0.0
    scale_percent: float = 0.0
    wavelength_nm: float = 0.0
    trials: int = 10_000
    seed: int = 0

    def __post_init__(self) -> None:
        for name in ("noise_percent", "offset_percent", "scale_percent", "wavelength_nm"):
            value = getattr(self, name)
            if not np.isfinite(value) or value < 0:
                raise ValueError(f"{name} must be zero or positive, got {value!r}")
        if self.trials < 100:
            raise ValueError("trials must be at least 100")

    @property
    def active(self) -> bool:
        return any(v > 0 for v in (self.noise_percent, self.offset_percent, self.scale_percent,
                                   self.wavelength_nm))

    def to_dict(self) -> dict:
        return {**asdict(self), "distribution": "normal (standard uncertainties)",
                "method": "Monte Carlo propagation of distributions (JCGM 101:2008)",
                "coverage_interval": "probabilistically symmetric 95 % (2.5th to 97.5th "
                                     "percentile)"}


UNCERTAINTY_COLUMNS = ["state_id", "sequence", "potential_V", "time_s", "cycle", "branch",
                       "L*", "u_L*", "a*", "u_a*", "b*", "u_b*", "luminous_T", "u_luminous_T",
                       "dE00", "u_dE00", "dE00_low", "dE00_high", "same_state_dE00_95", "note"]
_ELEMENTS_PER_CHUNK = 4_000_000


def _draw(measured: list[tuple[np.ndarray, np.ndarray]], grid: np.ndarray, shift: np.ndarray,
          u: Uncertainty, rng: np.random.Generator) -> np.ndarray:
    """One simulated measurement of every state for each shift: T on the grid [n, states, wl].

    The value recorded at w was taken at w + shift, so the spectrum at a grid point is the
    recorded one at (grid - shift), interpolated linearly as in the importer."""
    n = shift.size
    out = np.empty((n, len(measured), grid.size))
    # Without a wavelength shift every trial reads the spectrum at the same positions.
    position = grid[None, :] - shift[:, None] if shift.any() else grid[None, :]
    weights = {}  # states measured on the same wavelengths share the interpolation weights
    for k, (wl, T) in enumerate(measured):
        key = wl.tobytes()
        if key not in weights:
            p = np.clip(position, wl[0], wl[-1])
            i = np.clip(np.searchsorted(wl, p, side="right") - 1, 0, wl.size - 2)
            width = wl[i + 1] - wl[i]
            frac = np.divide(p - wl[i], width, out=np.zeros_like(p), where=width > 0)
            # Only the measured points next to a grid position enter the result.
            first, last = int(i.min()), int(i.max()) + 2
            weights[key] = (np.broadcast_to(i - first, (n, grid.size)), frac, first, last)
        j, frac, first, last = weights[key]
        sim = np.broadcast_to(T[first:last], (n, last - first)).copy()
        if u.scale_percent:
            sim *= 1 + rng.normal(0, u.scale_percent / 100, (n, 1))
        if u.offset_percent:
            sim += rng.normal(0, u.offset_percent / 100, (n, 1))
        if u.noise_percent:
            sim += rng.normal(0, u.noise_percent / 100, sim.shape)
        lo = np.take_along_axis(sim, j, axis=1)
        hi = np.take_along_axis(sim, j + 1, axis=1)
        out[:, k] = lo + frac * (hi - lo)
    return out


def uncertainty(series: Series, results: pd.DataFrame, settings: Settings,
                u: Uncertainty) -> pd.DataFrame:
    """Standard uncertainty of the colour of every computed state, by Monte Carlo.

    Each trial simulates a measurement of every state from its measured spectrum and ``u``,
    resamples it onto the grid and computes colour exactly as :func:`compute` does.
    ``u_*`` are the standard deviations of the trial values. For states compared with the
    reference, ``u_dE00`` and the 95 % coverage interval ``dE00_low``-``dE00_high`` describe
    the colour difference from the reference in the same trials (so the shared wavelength
    shift acts on both). ΔE00 cannot be negative, so near zero its interval is not centred
    on the value. ``same_state_dE00_95`` is the 95th percentile of ΔE00 between two
    simulated measurements of the same state in one session: differences up to this size
    are expected from the stated uncertainty alone.
    """
    ok = results[results["status"] == "ok"]
    if ok.empty or not u.active:
        return pd.DataFrame(columns=UNCERTAINTY_COLUMNS)
    ids = list(ok["state_id"])
    measured = []
    for sid in ids:
        m = series.measured[sid].sort_values("wavelength_nm", kind="stable")
        measured.append((m["wavelength_nm"].to_numpy(float), m["T"].to_numpy(float)))
    grid = settings.profile.wavelengths
    rng = np.random.default_rng(u.seed)
    chunk = max(1, _ELEMENTS_PER_CHUNK // (len(ids) * grid.size))
    lab, Y, same = [], [], []
    for start in range(0, u.trials, chunk):
        n = min(chunk, u.trials - start)
        shift = rng.normal(0, u.wavelength_nm, n) if u.wavelength_nm else np.zeros(n)
        pair = []
        for _ in range(2):
            XYZ = spectra_to_XYZ(_draw(measured, grid, shift, u, rng), settings)
            pair.append((XYZ_to_Lab(XYZ, settings), luminous_transmittance(XYZ)))
        lab.append(pair[0][0])
        Y.append(pair[0][1])
        same.append(delta_E(pair[0][0], pair[1][0], "dE00"))
    lab, Y, same = np.concatenate(lab), np.concatenate(Y), np.concatenate(same)

    out = ok[["state_id", "sequence", "potential_V", "time_s", "cycle", "branch", "L*", "a*",
              "b*", "luminous_T", "dE00"]].reset_index(drop=True)
    for k, name in enumerate(("L*", "a*", "b*")):
        out[f"u_{name}"] = lab[..., k].std(axis=0, ddof=1)
    out["u_luminous_T"] = Y.std(axis=0, ddof=1)
    out["same_state_dE00_95"] = np.percentile(same, 95, axis=0)
    out["u_dE00"] = out["dE00_low"] = out["dE00_high"] = np.nan
    reference = results["reference_state"].iloc[0]
    notes = dict(zip(ok["state_id"], ok["note"]))
    out["note"] = [notes.get(s, "") for s in out["state_id"]]
    out.loc[out["state_id"] == reference, "note"] = "reference state"
    compared = (out["dE00"].notna() & (out["state_id"] != reference)).to_numpy()
    if compared.any():
        r = ids.index(reference)
        de = delta_E(lab[:, [r]], lab[:, compared], "dE00")
        out.loc[compared, "u_dE00"] = de.std(axis=0, ddof=1)
        out.loc[compared, "dE00_low"] = np.percentile(de, 2.5, axis=0)
        out.loc[compared, "dE00_high"] = np.percentile(de, 97.5, axis=0)
    return out[UNCERTAINTY_COLUMNS]


def _state_limit(table: pd.DataFrame, states) -> float:
    limit = table.set_index("state_id")["same_state_dE00_95"]
    return float(max(limit.get(s, np.nan) for s in states))


def uncertainty_summary(table: pd.DataFrame, u: Uncertainty | dict,
                        pairs: pd.DataFrame | None = None,
                        repeat: pd.DataFrame | None = None) -> dict | None:
    """The size of the uncertainty over the series and which differences it could explain,
    or None without an uncertainty table.

    A forward/reverse pair, or a group of repeated scans, is ``within`` the measurement
    uncertainty when its ΔE00 is no larger than the larger ``same_state_dE00_95`` of its
    states, i.e. when two measurements of one unchanged state could differ as much. ``u`` is
    the :class:`Uncertainty` used, or its ``to_dict()``.
    """
    if table.empty:
        return None
    worst = table.loc[table["same_state_dE00_95"].idxmax()]
    summary = {**(u.to_dict() if isinstance(u, Uncertainty) else u), "states": int(len(table)),
               "max_u_L*": float(table["u_L*"].max()),
               "max_u_luminous_T": float(table["u_luminous_T"].max()),
               "same_state_dE00_95_max": float(worst["same_state_dE00_95"]),
               "same_state_dE00_95_state": worst["state_id"],
               "same_state_dE00_95_median": float(table["same_state_dE00_95"].median())}
    compared = table.dropna(subset=["u_dE00"])
    if len(compared):
        top = compared.loc[compared["u_dE00"].idxmax()]
        summary.update({"max_u_dE00": float(top["u_dE00"]), "max_u_dE00_state": top["state_id"],
                        "max_u_dE00_value": float(top["dE00"])})
    if pairs is not None and pairs["dE00"].notna().any():
        valid = pairs.dropna(subset=["dE00"])
        limits = [_state_limit(table, (f, r)) for f, r in
                  zip(valid["forward_state"], valid["reverse_state"])]
        summary.update(pairs_judged=int(len(valid)),
                       pairs_within=int((valid["dE00"].to_numpy() <= np.array(limits)).sum()))
    if repeat is not None and repeat["max_dE00"].notna().any():
        valid = repeat.dropna(subset=["max_dE00"])
        limits = [_state_limit(table, s.split(";")) for s in valid["states"]]
        summary.update(repeat_groups=int(len(valid)),
                       repeat_within=int((valid["max_dE00"].to_numpy() <= np.array(limits)).sum()))
    return summary


# Switching time. Electrochromic switching speed is usually reported as t90, the time to
# reach 90 % of the full optical change at one wavelength after a potential step, but no
# standard fixes the threshold, the wavelength or the end points (Hassab et al. 2018). The
# same time is given here for the transmittance at one wavelength, for the luminous
# transmittance and for the colour, with the end points stated.

SWITCHING_COLUMNS = ["sample_id", "specimen_id", "replicate_id", "cycle", "step",
                     "from_potential_V", "potential_V", "direction", "t_start_s", "states",
                     "from_state", "to_state", "dE00_step", "d_luminous_T", "wavelength_nm",
                     "dT_percent", "t_T_s", "t_luminous_s", "t_dE00_s", "t_settled_s",
                     "dE00_last_interval", "note"]
STEP_RUN = ("sample_id", "specimen_id", "optical_reference", "geometry", "replicate_id")


def _first_crossing(t: np.ndarray, f: np.ndarray, level: float) -> float:
    """First time at which ``f`` reaches ``level``, linear between samples; NaN if never."""
    above = np.flatnonzero(f >= level)
    if not above.size:
        return np.nan
    i = int(above[0])
    if i == 0:
        return float(t[0])
    return float(t[i - 1] + (level - f[i - 1]) / (f[i] - f[i - 1]) * (t[i] - t[i - 1]))


def _settled(t: np.ndarray, d: np.ndarray, limit: float) -> float:
    """Time after which ``d`` stays at or below ``limit``, linear between samples."""
    above = np.flatnonzero(d > limit)
    if not above.size:
        return float(t[0])
    j = int(above[-1])
    if j == len(d) - 1:
        return np.nan
    return float(t[j] + (d[j] - limit) / (d[j] - d[j + 1]) * (t[j + 1] - t[j]))


def _steps(results: pd.DataFrame, tolerance_V: float) -> list[tuple[pd.DataFrame, pd.DataFrame]]:
    """(previous step, step) for every change of potential in time-resolved runs."""
    usable = results[(results["status"] == "ok") & results["potential_V"].notna()
                     & results["time_s"].notna()]
    out = []
    for _, run in usable.groupby(list(STEP_RUN), sort=False):
        run = run.sort_values("sequence")
        E = run["potential_V"].to_numpy(float)
        cycle = run["cycle"].astype(str).to_numpy()
        new = np.r_[True, (np.abs(np.diff(E)) > tolerance_V) | (cycle[1:] != cycle[:-1])]
        starts = np.flatnonzero(new)
        steps = [run.iloc[a:b] for a, b in zip(starts, np.r_[starts[1:], len(run)])]
        for previous, step in zip(steps, steps[1:]):
            if abs(step["potential_V"].iloc[0] - previous["potential_V"].iloc[0]) > tolerance_V:
                out.append((previous, step))
    return out


def experiment_axis(results: pd.DataFrame, tolerance_V: float = 1e-3) -> str | None:
    """The column to plot states against: time for potential-step experiments (time-resolved
    states with at least one change of potential), else potential, else time, else None."""
    if _steps(results, tolerance_V):
        return "time_s"
    for column in ("potential_V", "time_s"):
        if results[column].notna().all():
            return column
    return None


PROGRESS_COLUMNS = ["step", "direction", "state_id", "sequence", "t_s", "progress_T",
                    "progress_luminous", "progress_dE00", "dE00_to_end"]


def _step_progress(series: Series, start: pd.Series, step: pd.DataFrame,
                   wavelength_nm: float | None) -> dict:
    """Progress of one step from ``start`` to its last state, for every state of the step."""
    end = step.iloc[-1]
    lab = step[["L*", "a*", "b*"]].to_numpy(float)
    lab0, lab1 = (start[["L*", "a*", "b*"]].to_numpy(float),
                  end[["L*", "a*", "b*"]].to_numpy(float))
    Y, Y0, Y1 = step["luminous_T"].to_numpy(float), start["luminous_T"], end["luminous_T"]
    total = float(delta_E(lab0, lab1, "dE00"))
    to_end = np.atleast_1d(delta_E(lab, lab1, "dE00"))
    nan = np.full(len(step), np.nan)
    out = {"t": step["time_s"].to_numpy(float) - float(step["time_s"].iloc[0]),
           "total": total, "to_end": to_end, "dY": float(Y1 - Y0),
           "progress_dE00": 1 - to_end / total + 0.0 if total > 0 else nan,
           "progress_luminous": (Y - Y0) / (Y1 - Y0) + 0.0 if Y1 != Y0 else nan,
           "progress_T": nan, "dT": np.nan, "T_missing": False}
    if wavelength_nm is not None:
        T = np.array([_measured_T(series.measured[s], wavelength_nm)[0]
                      for s in [start["state_id"], *step["state_id"]]])
        out["dT"] = float(T[-1] - T[0])
        out["T_missing"] = not np.isfinite(T).all()
        if not out["T_missing"] and T[-1] != T[0]:
            out["progress_T"] = (T[1:] - T[0]) / (T[-1] - T[0]) + 0.0
    return out


def _direction(dY: float) -> str:
    return "colouring" if dY < 0 else "bleaching" if dY > 0 else ""


def switching_progress(series: Series, results: pd.DataFrame,
                       wavelength_nm: float | None = None,
                       tolerance_V: float = 1e-3) -> pd.DataFrame:
    """Progress of every state of every potential step towards the end of its step (0 at the
    last state before the step, 1 at the last state of the step), for the transmittance at
    ``wavelength_nm``, the luminous transmittance and the colour (see :func:`switching`).
    ``t_s`` is the time since the first state of the step."""
    if wavelength_nm is None:
        wavelength_nm = contrast_wavelength(series, results)
    frames = []
    for number, (previous, step) in enumerate(_steps(results, tolerance_V), start=1):
        p = _step_progress(series, previous.iloc[-1], step, wavelength_nm)
        frames.append(pd.DataFrame({
            "step": number, "direction": _direction(p["dY"]),
            "state_id": step["state_id"].to_numpy(), "sequence": step["sequence"].to_numpy(),
            "t_s": p["t"], "progress_T": p["progress_T"],
            "progress_luminous": p["progress_luminous"], "progress_dE00": p["progress_dE00"],
            "dE00_to_end": p["to_end"]}))
    if not frames:
        return pd.DataFrame(columns=PROGRESS_COLUMNS)
    return pd.concat(frames, ignore_index=True)[PROGRESS_COLUMNS]


def switching(series: Series, results: pd.DataFrame, wavelength_nm: float | None = None,
              fraction: float = 0.9, settled_dE00: float = 1.0,
              tolerance_V: float = 1e-3) -> pd.DataFrame:
    """Switching time of every potential step in a time-resolved series.

    A step is a run of consecutive states (in measurement order, within one film, replicate
    and cycle) at the same potential that follows a state at another potential. Time is
    counted from the first state of the step, which is taken to be recorded at the moment
    of switching. The change runs from the last state before the step to the last state of
    the step, so the result is relative to how long the potential was held.

    ``t_T_s``, ``t_luminous_s`` and ``t_dE00_s`` are the times at which the step first
    reaches ``fraction`` (default 0.9, i.e. t90) of its full change, linear between states:
    for the transmittance at ``wavelength_nm`` (measured spectrum, as in
    :func:`single_wavelength`; default :func:`contrast_wavelength`), for the luminous
    transmittance Y/100, and for the colour, whose progress is
    1 - ΔE00(state, end) / ΔE00(start, end). ``t_settled_s`` is the time after which the
    colour stays within ``settled_dE00`` of the end state. ``direction`` is 'colouring' when
    Y falls and 'bleaching' when it rises. ``dE00_last_interval`` is the colour difference
    between the last two states: if it is not small, the film had not reached a steady
    state and the times are relative to an end point that was still moving.
    """
    if not 0 < fraction < 1:
        raise ValueError("fraction must lie between 0 and 1")
    if not settled_dE00 > 0:
        raise ValueError("settled_dE00 must be positive")
    if wavelength_nm is None:
        wavelength_nm = contrast_wavelength(series, results)
    rows = []
    for number, (previous, step) in enumerate(_steps(results, tolerance_V), start=1):
        start, end = previous.iloc[-1], step.iloc[-1]
        p = _step_progress(series, start, step, wavelength_nm)
        t = p["t"]
        notes = []
        if len(step) < 2:
            notes.append("only one state in the step")
        if p["T_missing"]:
            notes.append(f"no transmittance at {wavelength_nm:g} nm for every state")
        rows.append({
            "sample_id": end["sample_id"], "specimen_id": end["specimen_id"],
            "replicate_id": end["replicate_id"], "cycle": step["cycle"].iloc[0],
            "step": number, "from_potential_V": float(start["potential_V"]),
            "potential_V": float(end["potential_V"]), "direction": _direction(p["dY"]),
            "t_start_s": float(step["time_s"].iloc[0]), "states": int(len(step)),
            "from_state": start["state_id"], "to_state": end["state_id"],
            "dE00_step": p["total"], "d_luminous_T": p["dY"],
            "wavelength_nm": np.nan if wavelength_nm is None else float(wavelength_nm),
            "dT_percent": 100 * p["dT"],
            "t_T_s": _first_crossing(t, p["progress_T"], fraction),
            "t_luminous_s": _first_crossing(t, p["progress_luminous"], fraction),
            "t_dE00_s": _first_crossing(t, p["progress_dE00"], fraction),
            "t_settled_s": (_settled(t, p["to_end"], settled_dE00) if p["total"] > 0
                            else np.nan),
            "dE00_last_interval": float(p["to_end"][-2]) if len(step) > 1 else np.nan,
            "note": "; ".join(notes)})
    return pd.DataFrame(rows, columns=SWITCHING_COLUMNS)


def switching_summary(table: pd.DataFrame, fraction: float = 0.9,
                      settled_dE00: float = 1.0) -> dict | None:
    """Median switching times for colouring and for bleaching, or None without steps.

    For each direction: the number of steps and the median of every time column, and the
    step in which the colour lagged furthest behind the transmittance at the wavelength
    (largest t_dE00_s - t_T_s)."""
    valid = table[table["direction"] != ""] if len(table) else table
    if valid.empty:
        return None
    summary = {"fraction": float(fraction), "settled_dE00": float(settled_dE00),
               "steps": int(len(valid)), "wavelength_nm": float(valid["wavelength_nm"].iloc[0])}
    for direction, group in valid.groupby("direction"):
        part = {"steps": int(len(group))}
        for column in ("t_T_s", "t_luminous_s", "t_dE00_s", "t_settled_s"):
            part[column] = float(group[column].median()) if group[column].notna().any() else np.nan
        lag = (group["t_dE00_s"] - group["t_T_s"]).dropna()
        if len(lag):
            part["max_colour_lag_s"] = float(lag.max())
        summary[direction] = part
    return summary
