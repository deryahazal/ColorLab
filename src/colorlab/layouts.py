"""Read instrument-style tables (CSV or Excel) and convert them to the long format.

Two wide layouts are supported, both with states as columns in measurement order:

``shared``  one wavelength column, then one value column per state::

    Wavelength (nm), 0 V, 0.2 V, 0.4 V, 0.2 V, 0 V
    380,             61.5, 58.2,  ...

``pairs``   a (wavelength, value) column pair per state, as written by many UV-Vis
            programs; the state label sits above the first column of each pair and an
            optional second header row ("Wavelength (nm)", "%T") is skipped::

    0 V,             ,    0.2 V,           ,
    Wavelength (nm), %T,  Wavelength (nm), %T
    380,             61.5, 380,            58.2

Column headers give the experiment axis ("0.4", "+0.4 V", "400 mV", "30 s", "1.5 min").
Nothing else is inferred unless asked: units are declared by the user, and scan branches
are only derived from the order of potentials when ``infer_branches`` is set.
"""

from __future__ import annotations

import io
import re
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
import pandas as pd

from .core import VISIBLE, Profile
from .importer import AXIS_COLUMNS, VALUE_COLUMNS, DataContractError, Series, read_csv_text, \
    read_grid, read_series, to_number

LAYOUTS = ("long", "shared", "pairs")
EXCEL_SUFFIXES = (".xlsx", ".xlsm", ".xls")

_NUMBER = r"([+-]?\d+(?:[.,]\d+)?(?:[eE][+-]?\d+)?)"
_SCALES = {
    "potential_V": {"": 1.0, "v": 1.0, "mv": 1e-3},
    "time_s": {"": 1.0, "s": 1.0, "sec": 1.0, "ms": 1e-3, "min": 60.0, "h": 3600.0},
}


@dataclass
class WideOptions:
    layout: str = "shared"
    unit: str = ""  # percent | fraction | decadic  (required for wide tables)
    quantity: str = "transmittance"
    axis: str = "potential_V"
    infer_branches: bool = False
    metadata: dict = field(default_factory=dict)  # copied to every state, e.g. optical_reference


def read_table(source, name: str | None = None, sheet: str | int | None = 0,
               header: bool = False) -> pd.DataFrame:
    """CSV or Excel as strings. ``source`` is a path, bytes or file object; ``name`` gives the
    file name when ``source`` is not a path (to recognise Excel)."""
    name = name or (str(source) if isinstance(source, (str, Path)) else "")
    if name.lower().endswith(EXCEL_SUFFIXES):
        if isinstance(source, bytes):
            source = io.BytesIO(source)
        try:
            frame = pd.read_excel(source, sheet_name=sheet or 0, header=0 if header else None,
                                  dtype=str)
        except ImportError as error:
            raise DataContractError("reading Excel files needs openpyxl: "
                                    "python -m pip install openpyxl") from error
        frame = frame.fillna("")
        frame.index = frame.index + (2 if header else 1)  # spreadsheet row numbers
        return frame
    if header:
        return read_csv_text(source)
    return read_grid(source)  # index = line in the file


def parse_axis(header: str, axis: str) -> float:
    """Number in a column header, converted to volts or seconds."""
    text = str(header).strip().lower()
    scales = _SCALES[axis]
    found = [(m.group(1), m.group(2)) for m in re.finditer(_NUMBER + r"\s*([a-z]*)", text)]
    with_unit = [(n, u) for n, u in found if u and u in scales]
    if len(with_unit) == 1:
        number, unit = with_unit[0]
    elif len(found) == 1 and found[0][1] in scales:
        number, unit = found[0]
    else:
        raise DataContractError(f"cannot read one {axis} value from column header {header!r}; "
                                f"use headers like '0.4 V', '400 mV' or '30 s'")
    return float(number.replace(",", ".")) * scales[unit]


def infer_branches(values: list[float]) -> tuple[list[str], list[int]]:
    """Branch and cycle from the order of potentials.

    The first sweep direction is 'forward'; the opposite one 'reverse'. A turning point
    belongs to the sweep it ends. A new cycle starts when the forward direction resumes.
    """
    branches, cycles = [], []
    direction, first, cycle = 0, 0, 1
    for i, v in enumerate(values):
        if i:
            step = np.sign(v - values[i - 1])
            if step and step != direction:
                if first == 0:
                    first = step
                elif step == first:
                    cycle += 1
                direction = step
        branches.append("forward" if direction in (0, first) or first == 0 else "reverse")
        cycles.append(cycle)
    return branches, cycles


def _data_rows(column: pd.Series) -> np.ndarray:
    """Indices of rows holding numbers, up to the first blank row after the data starts."""
    numbers = to_number(column)
    rows, started = [], False
    for i, (cell, value) in enumerate(zip(column.astype(str).str.strip(), numbers)):
        if np.isfinite(value):
            rows.append(i)
            started = True
        elif started and cell == "":
            break
    return np.array(rows, dtype=int)


def _is_number(cell: str) -> bool:
    return bool(np.isfinite(to_number(pd.Series([cell])).iloc[0]))


def _refuse_data_as_header(headers: list[str], layout: str, wl_col: int, line) -> None:
    """Stop when the first row of a wide table is data rather than column headers.

    Instrument exports often have no header row. Read naively, the first spectral row
    would become the column headers: its values would be taken as potentials or times
    and the row itself would be lost, without any error. A header row is recognised as
    data when the wavelength column of a shared table holds a number, or when a column
    pair holds a number both where its label belongs and above its value column.
    """
    if layout == "shared":
        found = _is_number(headers[wl_col])
        example = headers[wl_col]
    else:
        pairs = [(headers[j], headers[j + 1]) for j in range(0, len(headers) - 1, 2)]
        numeric = [(a, b) for a, b in pairs if _is_number(a) and _is_number(b)]
        found = bool(numeric)
        example = numeric[0][0] if numeric else ""
    if found:
        hint = ("'Wavelength (nm), 0 V, -1.5 V, ...'" if layout == "shared" else
                "'0 V,,-1.5 V,' above the column pairs")
        raise DataContractError(
            f"the first row of the table (line {line}) holds numbers, not column headers "
            f"(e.g. {example!r} where a header is expected); the file seems to have no header "
            f"row. Add one such as {hint} that gives the potential or time of every column.")


def wide_to_long(raw: pd.DataFrame, options: WideOptions,
                 with_lines: bool = False) -> pd.DataFrame:
    """Convert a headerless wide table (as from :func:`read_table`) to the long format.

    The header is the first non-empty row. With ``with_lines`` the result keeps a '_line'
    column (the table's row label, i.e. the line in the file) so that data-quality issues
    point into the original table."""
    if options.layout not in ("shared", "pairs"):
        raise DataContractError(f"layout must be 'shared' or 'pairs', got {options.layout!r}")
    if options.quantity not in VALUE_COLUMNS:
        raise DataContractError(f"quantity must be one of {tuple(VALUE_COLUMNS)}")
    if options.unit not in VALUE_COLUMNS[options.quantity]:
        raise DataContractError(f"declare the unit of the {options.quantity} values: one of "
                                f"{VALUE_COLUMNS[options.quantity]}")
    if options.axis not in AXIS_COLUMNS:
        raise DataContractError(f"axis must be one of {AXIS_COLUMNS}")

    raw = raw.fillna("").astype(str)
    filled = raw.apply(lambda row: row.str.strip().ne("").any(), axis=1).to_numpy()
    if not filled.any():
        raise DataContractError("the table is empty")
    first = int(np.argmax(filled))
    headers = raw.iloc[first].str.strip().tolist()
    body = raw.iloc[first + 1:]
    wl_col = next((i for i, h in enumerate(headers)
                   if re.search(r"wave|nm|λ|lambda", h, re.IGNORECASE)), 0)
    _refuse_data_as_header(headers, options.layout, wl_col, raw.index[first])
    states = []  # (header, wavelengths, values, file lines)
    if options.layout == "shared":
        rows = _data_rows(body.iloc[:, wl_col])
        if not rows.size:
            raise DataContractError("no numeric wavelengths found")
        wavelengths = to_number(body.iloc[rows, wl_col]).to_numpy()
        lines = body.index.to_numpy()[rows]
        for j, h in enumerate(headers):
            if j != wl_col and h:
                states.append((h, wavelengths, to_number(body.iloc[rows, j]).to_numpy(), lines))
    else:
        for j in range(0, len(headers) - 1, 2):
            if not headers[j]:
                continue
            rows = _data_rows(body.iloc[:, j])
            states.append((headers[j], to_number(body.iloc[rows, j]).to_numpy(),
                           to_number(body.iloc[rows, j + 1]).to_numpy(),
                           body.index.to_numpy()[rows]))
    if not states:
        raise DataContractError("no state columns found under the header row")

    axis_values = [parse_axis(h, options.axis) for h, _, _, _ in states]
    branches, cycles = (infer_branches(axis_values) if options.infer_branches
                        else ([""] * len(states), [""] * len(states)))
    frames = []
    for seq, ((header, wl, values, lines), axis_value, branch, cycle) in enumerate(
            zip(states, axis_values, branches, cycles), start=1):
        keep = np.isfinite(wl)  # missing values stay NaN and are reported by read_series
        frame = pd.DataFrame({
            "state_id": f"w{seq:03d}", "sequence": seq, "wavelength_nm": wl[keep],
            options.quantity: values[keep], "unit": options.unit,
            options.axis: axis_value, "branch": branch, "cycle": cycle,
            "column_header": header,
        })
        if with_lines:
            frame["_line"] = lines[keep]
        frames.append(frame)
    long = pd.concat(frames, ignore_index=True)
    for key, value in options.metadata.items():
        if value not in (None, ""):
            long[key] = value
    return long


def load_series(source, name: str | None = None, options: WideOptions | None = None,
                sheet: str | int | None = 0, profile: Profile = VISIBLE) -> Series:
    """Read a long or wide table from CSV or Excel. ``options=None`` means long format."""
    if options is None or options.layout == "long":
        if isinstance(source, pd.DataFrame):
            return read_series(source, profile)
        return read_series(read_table(source, name, sheet, header=True), profile)
    return read_series(wide_to_long(read_table(source, name, sheet), options, with_lines=True),
                       profile)
