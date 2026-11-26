"""Read long-format spectral series and apply the v0.1 data-quality rules.

One CSV row = one state at one wavelength. See ``docs/data_contract.md``.

Nothing is guessed: units must be declared, percent is never inferred from small
numbers, values are never clipped or rescaled per curve, and missing spectral
coverage is never extrapolated. Problems are returned as :class:`Issue` records;
a state with an error is kept in the series (so the experiment path shows the gap)
but is not given a colour.
"""

from __future__ import annotations

import csv
import io
import typing
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
import pandas as pd

from .core import Profile, VISIBLE

REQUIRED = ("state_id", "sequence", "wavelength_nm", "unit")
VALUE_COLUMNS = {"transmittance": ("percent", "fraction"), "absorbance": ("decadic",)}
AXIS_COLUMNS = ("potential_V", "time_s")
STATE_METADATA = ("sample_id", "potential_V", "time_s", "potential_reference", "cycle",
                  "branch", "optical_reference", "geometry", "specimen_id", "replicate_id")
ABSOLUTE_REFERENCES = {"air"}
# Absolute transmittance slightly outside [0, 1] is normal instrument noise; beyond this it is an error.
ABSOLUTE_T_TOLERANCE = 0.01
UNREPORTED = "unreported"


@dataclass(frozen=True)
class Issue:
    level: str  # "error" (state not computed) or "warning" (computed, but read the note)
    code: str
    message: str
    state_id: str | None = None
    rows: tuple[int, ...] = ()  # 1-based CSV line numbers (header = line 1)


@dataclass
class Series:
    """States in measurement order plus their resampled transmittance spectra."""

    states: pd.DataFrame  # one row per state, ordered by sequence; column 'status'
    spectra: dict[str, np.ndarray]  # state_id -> T fraction on profile grid (computable only)
    measured: dict[str, pd.DataFrame]  # state_id -> raw (wavelength_nm, T) as measured
    issues: list[Issue] = field(default_factory=list)
    profile: Profile = VISIBLE
    quantity: str = "transmittance"

    @property
    def computable(self) -> list[str]:
        return [s for s in self.states["state_id"] if s in self.spectra]

    def issues_for(self, state_id: str) -> list[Issue]:
        return [i for i in self.issues if i.state_id == state_id]


class DataContractError(ValueError):
    """The file cannot be read as a series at all (e.g. a required column is missing)."""


_DECIMAL_COMMA = r"^[+-]?\d+,\d+(?:[eE][+-]?\d+)?$"


def to_number(values: pd.Series) -> pd.Series:
    """Parse numbers; a single decimal comma ('49,42', common in European exports)
    is read as a decimal point. Blank or unparseable cells become NaN."""
    raw = values.astype(str).str.strip()
    raw = raw.where(~raw.str.match(_DECIMAL_COMMA), raw.str.replace(",", ".", regex=False))
    return pd.to_numeric(raw.where(raw != ""), errors="coerce")


def read_text(source) -> str:
    """Text of a path, bytes or file object: UTF-8 (with or without BOM), else Windows-1254,
    else Latin-1."""
    if isinstance(source, (str, Path)):
        data = Path(source).read_bytes()
    elif isinstance(source, bytes):
        data = source
    else:
        data = source.read()
    if isinstance(data, str):
        return data
    for encoding in ("utf-8-sig", "cp1254", "latin-1"):
        try:
            return data.decode(encoding)
        except UnicodeDecodeError:
            continue
    raise DataContractError("cannot decode the file")


def detect_delimiter(text: str) -> str:
    """Tab, ';' or ','. ';' wins when present because ',' may be a decimal comma."""
    lines = [line for line in text.splitlines() if line.strip() and not line.startswith("#")][:20]
    if any("\t" in line for line in lines):
        return "\t"
    if sum(";" in line for line in lines) > len(lines) / 2:
        return ";"
    return ","


def read_rows(source) -> list[list[str]]:
    """All rows of a delimited text file as strings, padded to equal length (ragged rows,
    trailing separators and footer notes from instrument exports are kept as they are)."""
    text = read_text(source)
    rows = list(csv.reader(io.StringIO(text), delimiter=detect_delimiter(text)))
    width = max((len(r) for r in rows), default=0)
    return [r + [""] * (width - len(r)) for r in rows]


def read_csv_text(source) -> pd.DataFrame:
    """A long-format CSV (header row, '#' comment lines allowed) as a DataFrame of strings."""
    rows = [r for r in read_rows(source) if not (r and r[0].lstrip().startswith("#"))]
    rows = [r for r in rows if any(cell.strip() for cell in r)]
    if not rows:
        raise DataContractError("the file is empty")
    header = [h.strip() for h in rows[0]]
    while header and header[-1] == "":  # trailing separator
        header.pop()
    return pd.DataFrame([r[:len(header)] for r in rows[1:]], columns=header, dtype=str)


def read_series(source: "str | Path | pd.DataFrame | typing.IO", profile: Profile = VISIBLE) -> Series:
    """Read a long-format series (CSV path, file object, or a DataFrame, e.g. from Excel)."""
    if isinstance(source, pd.DataFrame):
        df = source.copy()
    else:
        df = read_csv_text(source)
    df.columns = [str(c).strip() for c in df.columns]
    df["_line"] = np.arange(len(df)) + 2

    missing = [c for c in REQUIRED if c not in df.columns]
    if missing:
        raise DataContractError(f"missing required column(s): {', '.join(missing)}")
    value_cols = [c for c in VALUE_COLUMNS if c in df.columns]
    if len(value_cols) != 1:
        raise DataContractError("provide exactly one value column: 'transmittance' or 'absorbance'")
    quantity = value_cols[0]
    if not any(c in df.columns for c in AXIS_COLUMNS):
        raise DataContractError("provide at least one experiment axis: 'potential_V' or 'time_s'")

    for col in STATE_METADATA:
        if col not in df.columns:
            df[col] = ""
    text_cols = ["state_id", "unit", *STATE_METADATA]
    df[text_cols] = df[text_cols].astype(str).apply(lambda s: s.str.strip())

    issues: list[Issue] = []
    bad_states: set[str] = set()

    def flag(level, code, message, state=None, rows=()):
        issues.append(Issue(level, code, message, state, tuple(int(r) for r in rows)))
        if level == "error" and state is not None:
            bad_states.add(state)

    blank_id = df["state_id"] == ""
    if blank_id.any():
        flag("warning", "missing_state_id", "rows without state_id were ignored",
             rows=df.loc[blank_id, "_line"])
        df = df[~blank_id]

    for col in ("sequence", "wavelength_nm", quantity, *AXIS_COLUMNS):
        if col in df.columns:
            df[col + "_num"] = to_number(df[col])

    # Units: explicit, valid for the quantity, and single-valued within a state.
    allowed = VALUE_COLUMNS[quantity]
    for sid, g in df.groupby("state_id", sort=False):
        units = set(g["unit"])
        if units - set(allowed) or len(units) != 1:
            flag("error", "unit", f"unit must be one of {allowed} and the same for every row "
                 f"of the state; found {sorted(units)}", sid, g["_line"])

    # Sequence: numeric, one value per state, not shared between states.
    seq = {}
    for sid, g in df.groupby("state_id", sort=False):
        values = g["sequence_num"].dropna().unique()
        if len(values) != 1 or g["sequence_num"].isna().any():
            flag("error", "sequence", "sequence must be one number per state", sid, g["_line"])
            seq[sid] = g["sequence_num"].min()
        else:
            seq[sid] = values[0]
    by_seq: dict[float, list[str]] = {}
    for sid, s in seq.items():
        if not np.isnan(s):
            by_seq.setdefault(s, []).append(sid)
    for s, sids in by_seq.items():
        if len(sids) > 1:
            for sid in sids:
                flag("error", "shared_sequence", f"sequence {s:g} is shared by states {sids}", sid)

    # State metadata must not contradict itself.
    meta_rows = []
    for sid, g in df.groupby("state_id", sort=False):
        row = {"state_id": sid, "sequence": seq[sid]}
        for col in STATE_METADATA:
            source = g[col + "_num"] if col + "_num" in g.columns else g[col]
            present = source.dropna()
            present = present[present.astype(str) != ""]
            distinct = present.unique()
            if len(distinct) > 1:
                flag("error", "conflicting_metadata",
                     f"{col} has several values within the state: {list(distinct)}", sid, g["_line"])
            if len(distinct):
                row[col] = distinct[0]
            else:
                row[col] = np.nan if col in AXIS_COLUMNS else UNREPORTED
        meta_rows.append(row)
    states = pd.DataFrame(meta_rows)
    for col in AXIS_COLUMNS:
        if col not in states:
            states[col] = np.nan
    if states[[c for c in AXIS_COLUMNS]].isna().all(axis=1).any():
        for sid in states.loc[states[list(AXIS_COLUMNS)].isna().all(axis=1), "state_id"]:
            flag("error", "no_axis", "state has neither potential_V nor time_s", sid)

    # Numeric values: invalid rows are reported and left out, which may open a spectral gap.
    invalid = ~np.isfinite(df["wavelength_nm_num"]) | ~np.isfinite(df[quantity + "_num"])
    for sid, g in df[invalid].groupby("state_id", sort=False):
        flag("warning", "non_numeric", f"{len(g)} row(s) with a missing or non-numeric "
             f"wavelength or {quantity} were left out", sid, g["_line"])
    df = df[~invalid]

    measured: dict[str, pd.DataFrame] = {}
    spectra: dict[str, np.ndarray] = {}
    for sid, g in df.groupby("state_id", sort=False):
        unit = next(iter(set(g["unit"])))
        values = g[quantity + "_num"].to_numpy(float)
        if quantity == "absorbance":
            T = np.power(10.0, -values)
        elif unit == "percent":
            T = values / 100.0
        else:
            T = values
        m = pd.DataFrame({"wavelength_nm": g["wavelength_nm_num"].to_numpy(float),
                          "T": T, "_line": g["_line"].to_numpy()})

        dup = m[m.duplicated("wavelength_nm", keep=False)]
        if len(dup):
            conflicting = dup.groupby("wavelength_nm")["T"].nunique() > 1
            if conflicting.any():
                wl = list(conflicting[conflicting].index)
                flag("error", "conflicting_duplicate",
                     f"different values at the same wavelength: {wl[:5]} nm", sid,
                     dup[dup["wavelength_nm"].isin(wl)]["_line"])
            else:
                flag("warning", "identical_duplicate", "identical repeated rows were merged", sid,
                     dup["_line"])
        m = m.drop_duplicates("wavelength_nm").sort_values("wavelength_nm", kind="stable")
        measured[sid] = m[["wavelength_nm", "T"]].reset_index(drop=True)

        meta = states.loc[states["state_id"] == sid].iloc[0]
        relative = meta["optical_reference"] not in ABSOLUTE_REFERENCES | {UNREPORTED}
        if (m["T"] < -ABSOLUTE_T_TOLERANCE).any():
            flag("error", "negative_T", "transmittance below zero beyond instrument noise", sid,
                 m.loc[m["T"] < -ABSOLUTE_T_TOLERANCE, "_line"])
        high = m["T"] > 1 + ABSOLUTE_T_TOLERANCE
        if high.any():
            if relative:
                flag("warning", "relative_above_one", "transmittance relative to "
                     f"'{meta['optical_reference']}' exceeds 1; check the optical reference", sid,
                     m.loc[high, "_line"])
            else:
                flag("error", "T_above_one", "absolute transmittance above 1 beyond instrument "
                     "noise; check the unit (percent vs fraction) and the reference", sid,
                     m.loc[high, "_line"])
        if relative:
            flag("warning", "relative", f"transmittance is relative to "
                 f"'{meta['optical_reference']}', not to air", sid)

        reason = coverage_problem(m["wavelength_nm"].to_numpy(), profile)
        if reason:
            flag("error", "coverage", reason, sid)
        if sid not in bad_states:
            spectra[sid] = np.interp(profile.wavelengths, m["wavelength_nm"], m["T"])

    for sid in states["state_id"]:
        if sid not in measured:
            flag("error", "no_data", "no numeric spectral data", sid)
    for sid in bad_states:
        spectra.pop(sid, None)

    states["status"] = np.where(states["state_id"].isin(list(spectra)), "ok", "not computed")
    states = states.sort_values("sequence", kind="stable", na_position="last").reset_index(drop=True)
    return Series(states, spectra, measured, issues, profile, quantity)


def coverage_problem(wavelengths: np.ndarray, profile: Profile) -> str | None:
    """Why a measured grid cannot support ``profile``, or None if it can.

    The measurement must reach both ends of the profile, and no two neighbouring
    measured points that bracket any part of the profile may be more than one profile
    step apart. Linear interpolation then never bridges more than one step.
    """
    wl = np.unique(np.asarray(wavelengths, float))
    if wl.size < 2:
        return "fewer than two measured wavelengths"
    if wl[0] > profile.start or wl[-1] < profile.end:
        return (f"measured {wl[0]:g}-{wl[-1]:g} nm does not cover {profile.start:g}-"
                f"{profile.end:g} nm; colour is not computed and ends are not extrapolated")
    lo = np.searchsorted(wl, profile.start, side="right") - 1
    hi = np.searchsorted(wl, profile.end, side="left")
    window = wl[lo:hi + 1]
    gaps = np.diff(window)
    if gaps.size and gaps.max() > profile.step + 1e-9:
        i = int(np.argmax(gaps))
        return (f"gap of {gaps[i]:g} nm between {window[i]:g} and {window[i + 1]:g} nm "
                f"exceeds the {profile.step:g} nm limit")
    return None


def spectra_on(series: Series, profile: Profile) -> tuple[dict[str, np.ndarray], dict[str, str]]:
    """Resample the measured spectra of a series onto another profile.

    Only states whose sole problem (if any) is spectral coverage are considered; the same
    coverage rule applies. Returns ({state_id: T on the profile grid}, {state_id: reason}).
    """
    blocked = {i.state_id for i in series.issues if i.level == "error" and i.code != "coverage"}
    spectra, reasons = {}, {}
    for sid, m in series.measured.items():
        if sid in blocked:
            continue
        reason = coverage_problem(m["wavelength_nm"].to_numpy(), profile)
        if reason:
            reasons[sid] = reason
        else:
            spectra[sid] = np.interp(profile.wavelengths, m["wavelength_nm"], m["T"])
    return spectra, reasons
