"""Colour coordinates for every state of a series, and differences between states."""

from __future__ import annotations

import numpy as np
import pandas as pd

from .core import (FULL, VISIBLE, Settings, XYZ_to_Lab, chromaticity, delta_E, display_colours,
                   dominant_wavelength, luminous_transmittance, spectra_to_XYZ, white_xy)
from .importer import Series, spectra_on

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


HYSTERESIS_COLUMNS = ["cycle", "potential_V", "forward_state", "reverse_state",
                      "forward_sequence", "reverse_sequence", "dE00", "dEab", "dL*", "da*",
                      "db*", "d_luminous_T", "note"]


def hysteresis_pairs(results: pd.DataFrame, tolerance_V: float = 1e-3) -> pd.DataFrame:
    """Forward and reverse states measured at the same potential within one cycle.

    Potentials are matched within ``tolerance_V``; nothing is interpolated, so a potential
    measured on only one branch (e.g. the turning point) has no pair. Differences are
    reverse minus forward. Needs 'branch' to be 'forward'/'reverse' (declared in the file
    or derived with ``infer_branches``).
    """
    rows = []
    usable = results[(results["status"] == "ok") & results["potential_V"].notna()]
    for cycle, group in usable.groupby("cycle", sort=False):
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
            rows.append(row)
    return pd.DataFrame(rows, columns=HYSTERESIS_COLUMNS)


def hysteresis_summary(pairs: pd.DataFrame) -> dict | None:
    """Largest and mean forward/reverse difference, or None without pairs."""
    valid = pairs.dropna(subset=["dE00"])
    if valid.empty:
        return None
    worst = valid.loc[valid["dE00"].idxmax()]
    return {"pairs": int(len(valid)), "max_dE00": float(worst["dE00"]),
            "at_potential_V": float(worst["potential_V"]), "cycle": worst["cycle"],
            "mean_dE00": float(valid["dE00"].mean())}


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
