"""Colour coordinates for every state of a series, and differences between states."""

from __future__ import annotations

import numpy as np
import pandas as pd

from .core import (FULL, VISIBLE, Settings, XYZ_to_Lab, chromaticity, delta_E, display_colours,
                   dominant_wavelength, luminous_transmittance, spectra_to_XYZ, white_xy)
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
    reverse states cannot be told apart.
    """
    usable = results[(results["status"] == "ok") & results["potential_V"].notna()]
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
                              same_T_percent: float = 1.0) -> dict | None:
    """What the single wavelength misses, or None without two compared states.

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
