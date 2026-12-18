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
    numbers = pd.to_numeric(raw.where(raw != ""), errors="coerce")
    retry = numbers.isna() & raw.str.contains(",", regex=False)
    if retry.any():  # only cells that did not parse directly are checked for a decimal comma
        cells = raw[retry]
        cells = cells.where(~cells.str.match(_DECIMAL_COMMA), cells.str.replace(",", ".", regex=False))
        numbers[retry] = pd.to_numeric(cells, errors="coerce")
    return numbers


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
    lines = []
    for line in io.StringIO(text):
        if line.strip() and not line.startswith("#"):
            lines.append(line)
            if len(lines) == 20:
                break
    if any("\t" in line for line in lines):
        return "\t"
    if sum(";" in line for line in lines) > len(lines) / 2:
        return ";"
    return ","


def read_grid(source) -> pd.DataFrame:
    """All rows of a delimited text file as a DataFrame of strings whose index is the 1-based
    line in the file. Blank lines, ragged rows, trailing separators and footer notes from
    instrument exports are kept as they are.

    Regular files go through pandas' C parser; files it cannot split one row per line (ragged
    rows, quoted line breaks) fall back to Python's csv module, which keeps exact line numbers.
    """
    text = read_text(source)
    delimiter = detect_delimiter(text)
    n_lines = text.count("\n") + (0 if not text or text.endswith("\n") else 1)
    try:
        grid = pd.read_csv(io.StringIO(text), sep=delimiter, header=None, dtype=str,
                           na_filter=False, skip_blank_lines=False, engine="c")
        if len(grid) != n_lines:
            raise ValueError("rows do not map one-to-one to lines")
        grid.index = np.arange(1, len(grid) + 1)
    except (pd.errors.ParserError, pd.errors.EmptyDataError, ValueError):
        reader = csv.reader(io.StringIO(text), delimiter=delimiter)
        rows, lines = [], []
        for row in reader:
            rows.append(row)
            lines.append(reader.line_num)
        width = max((len(r) for r in rows), default=0)
        grid = pd.DataFrame([r + [""] * (width - len(r)) for r in rows], index=lines, dtype=str)
    grid.columns = range(grid.shape[1])
    return grid.fillna("")


def read_csv_text(source) -> pd.DataFrame:
    """A long-format CSV (header row, '#' comment lines and blank lines allowed) as a
    DataFrame of strings; column '_line' holds each row's line in the file."""
    grid = read_grid(source)
    if grid.empty:
        raise DataContractError("the file is empty")
    filled = grid.apply(lambda column: column.str.strip().ne("")).any(axis=1)
    comment = grid[0].str.lstrip().str.startswith("#")
    grid = grid[filled & ~comment]
    if grid.empty:
        raise DataContractError("the file is empty")
    header = [str(h).strip() for h in grid.iloc[0]]
    while header and header[-1] == "":  # trailing separator
        header.pop()
    frame = grid.iloc[1:, :len(header)].copy()
    frame.columns = header
    frame["_line"] = frame.index.to_numpy()
    return frame.reset_index(drop=True)


class _IssueLog:
    """Collects issues; a state with any error is not given a colour."""

    def __init__(self) -> None:
        self.issues: list[Issue] = []
        self.bad: set[str] = set()

    def add(self, level, code, message, state=None, rows=()) -> None:
        self.issues.append(Issue(level, code, message, state, tuple(int(r) for r in rows)))
        if level == "error" and state is not None:
            self.bad.add(state)


def read_series(source: "str | Path | pd.DataFrame | typing.IO", profile: Profile = VISIBLE) -> Series:
    """Read a long-format series (CSV path, file object, or a DataFrame, e.g. from Excel)."""
    df = _load_frame(source)
    quantity = _check_columns(df)
    log = _IssueLog()
    df = _normalise(df, quantity, log)
    _check_units(df, quantity, log)
    sequence = _check_sequence(df, log)
    states = _state_table(df, sequence, log)
    df = _drop_non_numeric(df, quantity, log)
    measured, spectra = _spectra(df, states, quantity, profile, log)

    for sid in states["state_id"]:
        if sid not in measured:
            log.add("error", "no_data", "no numeric spectral data", sid)
    spectra = {sid: T for sid, T in spectra.items() if sid not in log.bad}
    states["status"] = np.where(states["state_id"].isin(list(spectra)), "ok", "not computed")
    states = states.sort_values("sequence", kind="stable", na_position="last").reset_index(drop=True)
    return Series(states, spectra, measured, log.issues, profile, quantity)


def _load_frame(source) -> pd.DataFrame:
    df = source.copy() if isinstance(source, pd.DataFrame) else read_csv_text(source)
    df.columns = [str(c).strip() for c in df.columns]
    if "_line" in df.columns:  # line numbers of the original file, set by the readers
        df["_line"] = pd.to_numeric(df["_line"]).astype(int)
    else:  # a DataFrame without them: row 1 is the header
        df["_line"] = np.arange(len(df)) + 2
    return df.reset_index(drop=True)


def _check_columns(df: pd.DataFrame) -> str:
    """The value column ('transmittance' or 'absorbance'); raises if the file cannot be read."""
    missing = [c for c in REQUIRED if c not in df.columns]
    if missing:
        raise DataContractError(f"missing required column(s): {', '.join(missing)}")
    value_cols = [c for c in VALUE_COLUMNS if c in df.columns]
    if len(value_cols) != 1:
        raise DataContractError("provide exactly one value column: 'transmittance' or 'absorbance'")
    if not any(c in df.columns for c in AXIS_COLUMNS):
        raise DataContractError("provide at least one experiment axis: 'potential_V' or 'time_s'")
    return value_cols[0]


def _normalise(df: pd.DataFrame, quantity: str, log: _IssueLog) -> pd.DataFrame:
    for col in STATE_METADATA:
        if col not in df.columns:
            df[col] = ""
    text_cols = ["state_id", "unit", *STATE_METADATA]
    df[text_cols] = df[text_cols].astype(str).apply(lambda s: s.str.strip())
    blank_id = df["state_id"] == ""
    if blank_id.any():
        log.add("warning", "missing_state_id", "rows without state_id were ignored",
                rows=df.loc[blank_id, "_line"])
        df = df[~blank_id].reset_index(drop=True)
    for col in ("sequence", "wavelength_nm", quantity, *AXIS_COLUMNS):
        if col in df.columns:
            df[col + "_num"] = to_number(df[col])
    return df


def _rows_of(df: pd.DataFrame, mask: pd.Series) -> np.ndarray:
    return df.loc[mask, "_line"].to_numpy()


def _check_units(df: pd.DataFrame, quantity: str, log: _IssueLog) -> None:
    """Units are explicit, valid for the quantity, and single-valued within a state."""
    allowed = VALUE_COLUMNS[quantity]
    by_state = df.groupby("state_id", sort=False)["unit"]
    bad = by_state.nunique().ne(1) | ~by_state.first().isin(allowed)
    for sid in bad[bad].index:
        mask = df["state_id"] == sid
        found = sorted(set(df.loc[mask, "unit"]))
        log.add("error", "unit", f"unit must be one of {allowed} and the same for every row "
                f"of the state; found {found}", sid, _rows_of(df, mask))


def _check_sequence(df: pd.DataFrame, log: _IssueLog) -> pd.Series:
    """One number per state, not shared between states. Returns state_id -> sequence."""
    by_state = df.groupby("state_id", sort=False)["sequence_num"]
    missing = df["sequence_num"].isna().groupby(df["state_id"], sort=False).any()
    bad = by_state.nunique().ne(1) | missing
    for sid in bad[bad].index:
        log.add("error", "sequence", "sequence must be one number per state", sid,
                _rows_of(df, df["state_id"] == sid))
    sequence = by_state.min()
    shared = sequence.dropna()
    shared = shared[shared.duplicated(keep=False)]
    for value, group in shared.groupby(shared, sort=False):
        sids = list(group.index)
        for sid in sids:
            log.add("error", "shared_sequence", f"sequence {value:g} is shared by states {sids}", sid)
    return sequence


def _state_table(df: pd.DataFrame, sequence: pd.Series, log: _IssueLog) -> pd.DataFrame:
    """One row per state with its metadata; contradictions within a state are errors."""
    order = sequence.index
    states = pd.DataFrame({"state_id": order, "sequence": sequence.to_numpy()})
    for col in STATE_METADATA:
        source = df[col + "_num"] if col + "_num" in df.columns else df[col].mask(df[col] == "")
        by_state = source.groupby(df["state_id"], sort=False)
        counts = by_state.nunique()
        for sid in counts[counts > 1].index:
            mask = df["state_id"] == sid
            values = list(pd.unique(source[mask].dropna()))
            log.add("error", "conflicting_metadata",
                    f"{col} has several values within the state: {values}", sid, _rows_of(df, mask))
        first = by_state.first().reindex(order).to_numpy()
        if col in AXIS_COLUMNS:
            states[col] = pd.to_numeric(first, errors="coerce")
        else:
            states[col] = [UNREPORTED if pd.isna(v) else v for v in first]
    no_axis = states[list(AXIS_COLUMNS)].isna().all(axis=1)
    for sid in states.loc[no_axis, "state_id"]:
        log.add("error", "no_axis", "state has neither potential_V nor time_s", sid)
    return states


def _drop_non_numeric(df: pd.DataFrame, quantity: str, log: _IssueLog) -> pd.DataFrame:
    """Rows without a numeric wavelength or value are reported and left out (which may open
    a spectral gap)."""
    invalid = ~np.isfinite(df["wavelength_nm_num"]) | ~np.isfinite(df[quantity + "_num"])
    for sid, g in df[invalid].groupby("state_id", sort=False):
        log.add("warning", "non_numeric", f"{len(g)} row(s) with a missing or non-numeric "
                f"wavelength or {quantity} were left out", sid, g["_line"])
    return df[~invalid]


def _spectra(df: pd.DataFrame, states: pd.DataFrame, quantity: str, profile: Profile,
             log: _IssueLog) -> tuple[dict[str, pd.DataFrame], dict[str, np.ndarray]]:
    """Measured spectra (as transmittance fractions) and their resampling onto the profile."""
    values = df[quantity + "_num"].to_numpy(float)
    if quantity == "absorbance":
        T = np.power(10.0, -values)
    else:
        T = np.where(df["unit"].to_numpy() == "percent", values / 100.0, values)
    position = {sid: i for i, sid in enumerate(states["state_id"])}
    df = df.assign(T=T, _state=df["state_id"].map(position))

    key = ["_state", "wavelength_nm_num"]
    repeated = df[df.duplicated(key, keep=False)]
    if len(repeated):
        differs = repeated.groupby(key)["T"].transform("nunique") > 1
        for sid, g in repeated.groupby("state_id", sort=False):
            conflict = g[differs.loc[g.index]]
            if len(conflict):
                wl = sorted(conflict["wavelength_nm_num"].unique().tolist())
                log.add("error", "conflicting_duplicate",
                        f"different values at the same wavelength: {wl[:5]} nm", sid,
                        conflict["_line"])
            else:
                log.add("warning", "identical_duplicate", "identical repeated rows were merged",
                        sid, g["_line"])
    df = df.drop_duplicates(key).sort_values(key, kind="stable")

    codes = df["_state"].to_numpy()
    starts = np.flatnonzero(np.r_[True, codes[1:] != codes[:-1]]) if len(codes) else []
    ends = np.r_[starts[1:], len(codes)] if len(codes) else []
    wl_all = df["wavelength_nm_num"].to_numpy(float)
    T_all = df["T"].to_numpy(float)
    lines_all = df["_line"].to_numpy()
    reference = dict(zip(states["state_id"], states["optical_reference"]))
    ids = states["state_id"].to_numpy()

    measured, spectra = {}, {}
    for start, end in zip(starts, ends):
        sid = ids[codes[start]]
        wl, T, lines = wl_all[start:end], T_all[start:end], lines_all[start:end]
        measured[sid] = pd.DataFrame({"wavelength_nm": wl, "T": T})
        ref = reference[sid]
        relative = ref not in ABSOLUTE_REFERENCES | {UNREPORTED}
        low = T < -ABSOLUTE_T_TOLERANCE
        if low.any():
            log.add("error", "negative_T", "transmittance below zero beyond instrument noise", sid,
                    lines[low])
        high = T > 1 + ABSOLUTE_T_TOLERANCE
        if high.any():
            if relative:
                log.add("warning", "relative_above_one", f"transmittance relative to '{ref}' "
                        "exceeds 1; check the optical reference", sid, lines[high])
            else:
                hint = ("; if the spectra were measured against something other than air, "
                        "such as the film in its bleached state, give that optical reference"
                        if ref == UNREPORTED else "")
                log.add("error", "T_above_one", "absolute transmittance above 1 beyond instrument "
                        f"noise; check the unit (percent vs fraction) and the reference{hint}",
                        sid, lines[high])
        if relative:
            log.add("warning", "relative", f"transmittance is relative to '{ref}', not to air", sid)
        reason = coverage_problem(wl, profile)
        if reason:
            log.add("error", "coverage", reason, sid)
        if sid not in log.bad:
            spectra[sid] = np.interp(profile.wavelengths, wl, T)
    return measured, spectra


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
