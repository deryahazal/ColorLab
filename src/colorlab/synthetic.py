"""Synthetic series used for the demo, the examples folder and the tests.

All spectra are analytic, so every number in the README can be recomputed from
the formulas below without any external data.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

GRID = np.arange(380.0, 781.0, 5.0)
GRID_1NM = np.arange(360.0, 831.0, 1.0)


def tilt(slope: float, wavelengths: np.ndarray = GRID) -> np.ndarray:
    """T(lambda) = 0.50 + slope * (lambda - 550): always 50 % at 550 nm."""
    return 0.5 + slope * (wavelengths - 550.0)


def _rows(state_id, sequence, T, wavelengths, unit="percent", **meta) -> list[dict]:
    values = T * 100 if unit == "percent" else T
    return [{"sample_id": meta.get("sample_id", "synthetic"), "state_id": state_id,
             "sequence": sequence, "wavelength_nm": float(w), "transmittance": round(float(v), 6),
             "unit": unit, **{k: v2 for k, v2 in meta.items() if k != "sample_id"}}
            for w, v in zip(wavelengths, values)]


def same_at_550(n_states: int = 9) -> pd.DataFrame:
    """Nine states between a blue-leaning and a yellow-leaning film, equal at 550 nm.

    T = (1 - u) T0 + u T1 with T0 = tilt(-0.001), T1 = tilt(+0.001), u = 0 ... 1.
    """
    rows = []
    for i, u in enumerate(np.linspace(0, 1, n_states)):
        T = (1 - u) * tilt(-0.001) + u * tilt(0.001)
        rows += _rows(f"s{i + 1:02d}", i + 1, T, GRID, time_s=float(i * 10),
                      optical_reference="air", geometry="direct")
    return pd.DataFrame(rows)


def hysteresis_scan(step_V: float = 0.2, lag_V: float = 0.2, intermediate: float = 0.12,
                    wavelengths: np.ndarray = GRID, uv_edge_nm: float | None = None,
                    cycles: int = 1, noise_T: float = 0.0, seed: int = 0) -> pd.DataFrame:
    """Cyclic sweeps 0 -> +0.8 V -> 0 in which the reverse branch lags behind.

    Colouring fraction u = clip((E - E_half) / 0.8 + 0.5, 0, 1) with E_half = 0.4 V on the
    forward branch and 0.4 V - lag_V on the reverse branch. The film moves from tilt(-0.001)
    to 0.8 * tilt(+0.0006), i.e. it turns yellower and darker. On the way back an
    intermediate species absorbs around 600 nm (depth intermediate * 4u(1 - u), Gaussian,
    50 nm wide), so the reverse branch takes a different path through colour space: the
    same potential on the two branches gives two different colours, and 0 V is not fully
    recovered.

    ``uv_edge_nm`` multiplies every spectrum by a substrate-like absorption edge
    1 / (1 + exp(-(lambda - edge) / 8 nm)); use it with ``wavelengths=GRID_1NM`` for a
    series that supports the full 360-830 nm / 1 nm profile.

    ``cycles`` repeats the sweep on the same film, and ``noise_T`` adds Gaussian noise
    with this standard deviation (transmittance as a fraction, independent at every
    wavelength, reproducible through ``seed``) to every measured spectrum. Together they
    give a series whose cycle-to-cycle variation can be estimated.
    """
    forward = np.round(np.arange(0.0, 0.8 + 1e-9, step_V), 6)
    reverse = forward[::-1][1:]
    wl = np.asarray(wavelengths, dtype=float)
    band = np.exp(-(((wl - 600.0) / 50.0) ** 2))
    edge = 1.0 if uv_edge_nm is None else 1 / (1 + np.exp(-(wl - uv_edge_nm) / 8.0))
    rng = np.random.default_rng(seed)
    rows, sequence = [], 0
    for cycle in range(1, cycles + 1):
        for branch, potentials, e_half in (("forward", forward, 0.4),
                                           ("reverse", reverse, 0.4 - lag_V)):
            for E in potentials:
                sequence += 1
                u = float(np.clip((E - e_half) / 0.8 + 0.5, 0, 1))
                T = (1 - u) * tilt(-0.001, wl) + u * (0.8 * tilt(0.0006, wl))
                if branch == "reverse":
                    T = T - intermediate * 4 * u * (1 - u) * band
                T = T * edge
                if noise_T:
                    T = T + rng.normal(0.0, noise_T, wl.size)
                rows += _rows(f"c{cycle}_{branch[0]}{sequence:02d}", sequence, T, wl,
                              potential_V=float(E), potential_reference="Ag/AgCl", cycle=cycle,
                              branch=branch, optical_reference="air", geometry="direct")
    return pd.DataFrame(rows)


def switching_steps(cycles: int = 2, hold_s: float = 40.0, interval_s: float = 2.0,
                    tau_fast_s: tuple[float, float] = (2.0, 1.5),
                    tau_slow_s: tuple[float, float] = (8.0, 5.0),
                    noise_T: float = 0.0, seed: int = 0) -> pd.DataFrame:
    """Potential steps 0 V -> 0.8 V -> 0 V with spectra recorded every ``interval_s``.

    The bleached film is tilt(-0.001). On colouring two species grow, each with first-order
    kinetics: a fast one absorbing around 650 nm (peak absorbance 0.35, 60 nm wide) and a
    slow one around 480 nm (0.20, 50 nm wide), so T = T0 * 10**(-(x_fast A_fast + x_slow
    A_slow)) with x = 1 - exp(-t / tau) after a step to 0.8 V and x = exp(-t / tau) after a
    step back to 0 V. ``tau_*_s`` are (colouring, bleaching) time constants. The fast band
    dominates the transmittance change at its own wavelength, while the colour keeps moving
    until the slow species has caught up, so the single-wavelength switching time is shorter
    than the colour switching time.

    Each cycle holds 0 V for two spectra and then steps to 0.8 V and back, ``hold_s`` each.
    The first spectrum after a step is taken at the moment of switching. ``time_s`` counts
    from the start of the experiment.
    """
    wl = GRID
    T0 = tilt(-0.001, wl)
    fast = 0.35 * np.exp(-(((wl - 650.0) / 60.0) ** 2))
    slow = 0.20 * np.exp(-(((wl - 480.0) / 50.0) ** 2))
    rng = np.random.default_rng(seed)
    rows, sequence, time, x = [], 0, 0.0, (0.0, 0.0)
    for cycle in range(1, cycles + 1):
        steps = [(0.0, 2 * interval_s, None), (0.8, hold_s, 0), (0.0, hold_s, 1)]
        for E, duration, direction in steps:
            start = x
            for t in np.arange(0.0, duration - 1e-9, interval_s):
                if direction is None:
                    x_now = start
                else:
                    target = 1.0 if direction == 0 else 0.0
                    x_now = tuple(target + (s0 - target) * np.exp(-t / tau[direction])
                                  for s0, tau in zip(start, (tau_fast_s, tau_slow_s)))
                T = T0 * 10 ** (-(x_now[0] * fast + x_now[1] * slow))
                if noise_T:
                    T = T + rng.normal(0.0, noise_T, wl.size)
                sequence += 1
                rows += _rows(f"c{cycle}_{sequence:03d}", sequence, T, wl,
                              potential_V=E, time_s=round(time + t, 6),
                              potential_reference="Ag/AgCl", cycle=cycle,
                              optical_reference="air", geometry="direct")
            if direction is not None:
                x = tuple(target + (s0 - target) * np.exp(-duration / tau[direction])
                          for s0, tau in zip(start, (tau_fast_s, tau_slow_s)))
            time += duration
    return pd.DataFrame(rows)


def truncated(frame: pd.DataFrame, start: float = 400.0, end: float = 750.0) -> pd.DataFrame:
    """Copy of a series measured only between ``start`` and ``end`` nm."""
    w = frame["wavelength_nm"].astype(float)
    return frame[(w >= start) & (w <= end)].reset_index(drop=True)


def _states(frame: pd.DataFrame):
    for _, g in frame.groupby("sequence", sort=True):
        yield g["potential_V"].iloc[0], g["wavelength_nm"].to_numpy(), g["transmittance"].to_numpy()


def wide_shared_text(frame: pd.DataFrame) -> str:
    """A long series as an instrument-style table: one wavelength column, one column per state."""
    states = list(_states(frame))
    lines = ["Wavelength (nm)," + ",".join(f"{E:g} V" for E, _, _ in states)]
    for i, wl in enumerate(states[0][1]):
        lines.append(f"{wl:g}," + ",".join(f"{T[i]:g}" for _, _, T in states))
    return "\n".join(lines) + "\n"


def wide_pairs_text(frame: pd.DataFrame) -> str:
    """(wavelength, %T) column pairs with ';' separators and decimal commas, as exported
    by spreadsheet software in many European locales."""
    states = list(_states(frame))
    comma = lambda v: f"{v:g}".replace(".", ",")  # noqa: E731
    lines = [";".join(f"{comma(E)} V;" for E, _, _ in states),
             ";".join("Wavelength (nm);%T" for _ in states)]
    for i in range(len(states[0][1])):
        lines.append(";".join(f"{comma(wl[i])};{comma(T[i])}" for _, wl, T in states))
    lines += ["", "Method;synthetic example written by colorlab.synthetic"]
    return "\n".join(lines) + "\n"


def write_examples(folder: str | Path) -> list[Path]:
    folder = Path(folder)
    folder.mkdir(parents=True, exist_ok=True)
    files = {
        "same_at_550nm.csv": same_at_550(),
        "hysteresis_scan.csv": hysteresis_scan(),
        "hysteresis_scan_400-750nm.csv": truncated(hysteresis_scan()),
        "hysteresis_scan_360-830nm_1nm.csv": hysteresis_scan(wavelengths=GRID_1NM, uv_edge_nm=370),
        "hysteresis_scan_3cycles.csv": hysteresis_scan(cycles=3, noise_T=0.002, seed=1),
        "switching_steps.csv": switching_steps(),
    }
    paths = []
    for name, frame in files.items():
        path = folder / name
        frame.to_csv(path, index=False)
        paths.append(path)
    texts = {
        "wide/hysteresis_scan_shared.csv": wide_shared_text(hysteresis_scan()),
        "wide/hysteresis_scan_pairs_semicolon.csv": wide_pairs_text(hysteresis_scan()),
    }
    for name, text in texts.items():
        path = folder / name
        path.parent.mkdir(exist_ok=True)
        path.write_text(text, encoding="utf-8")
        paths.append(path)
    return paths
