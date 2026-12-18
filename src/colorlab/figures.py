"""Publication-ready static figures (matplotlib): SVG with editable text, PDF, or 600 dpi PNG.

Every figure is drawn from the results table, so what is plotted is exactly what is
exported in coordinates.csv. Markers are filled with each state's approximate sRGB
colour; forward branches are solid, reverse branches dashed; states without a colour
break the line instead of being bridged.

Needs the ``figures`` extra: ``python -m pip install "colorlab[figures]"``.
"""

from __future__ import annotations

import io
from pathlib import Path

import numpy as np
import pandas as pd

from .analysis import experiment_axis
from .core import Settings, spectral_locus, white_xy
from .importer import Series

SINGLE_COLUMN_IN = 3.35  # common single-column width of journals
FORMATS = ("svg", "pdf", "png")
FIGURES = ("ab_path", "xy_path", "spectra", "lightness", "hysteresis", "single_wavelength",
           "switching")

_STYLE = {
    "font.size": 8, "axes.labelsize": 8, "axes.titlesize": 8, "legend.fontsize": 7,
    "xtick.labelsize": 7, "ytick.labelsize": 7, "axes.linewidth": 0.6,
    "xtick.major.width": 0.6, "ytick.major.width": 0.6, "lines.linewidth": 1.0,
    "axes.spines.top": False, "axes.spines.right": False, "svg.fonttype": "none",
    "pdf.fonttype": 42, "savefig.bbox": "tight", "savefig.pad_inches": 0.02,
}


def _plt():
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError as error:  # pragma: no cover - depends on the environment
        raise ImportError('figures need matplotlib: python -m pip install "colorlab[figures]"') from error
    return plt


def _segments(results: pd.DataFrame, x: str, y: str):
    """Runs of consecutive computed states, split at missing states and at branch changes."""
    run, branch = [], None
    for _, r in results.sort_values("sequence").iterrows():
        if r["status"] != "ok":
            if len(run) > 1:
                yield branch, run
            run, branch = [], None
            continue
        if branch is not None and r["branch"] != branch:
            if len(run) > 1:
                yield branch, run
            run = run[-1:]  # keep the turning point so the path stays connected
        run.append((r[x], r[y]))
        branch = r["branch"]
    if len(run) > 1:
        yield branch, run


def _path(ax, results: pd.DataFrame, x: str, y: str, label_axis: bool) -> None:
    for branch, run in _segments(results, x, y):
        pts = np.array(run, float)
        ax.plot(pts[:, 0], pts[:, 1], color="0.45", lw=0.8, zorder=1,
                ls="--" if branch == "reverse" else "-")
        for (x0, y0), (x1, y1) in zip(pts[:-1], pts[1:]):
            ax.annotate("", xy=((x0 + x1) / 2 + (x1 - x0) * 0.05, (y0 + y1) / 2 + (y1 - y0) * 0.05),
                        xytext=((x0 + x1) / 2, (y0 + y1) / 2),
                        arrowprops=dict(arrowstyle="-|>", color="0.45", lw=0.6,
                                        mutation_scale=6), zorder=1)
    ok = results[results["status"] == "ok"]
    ax.scatter(ok[x], ok[y], s=22, c=list(ok["srgb_hex"]), edgecolors="0.15", linewidths=0.5,
               zorder=2)
    ref = ok[ok["state_id"] == ok["reference_state"]]
    ax.scatter(ref[x], ref[y], s=60, facecolors="none", edgecolors="0.1", linewidths=0.7,
               zorder=3, label="reference")
    if label_axis and ok["potential_V"].notna().any():
        labelled = set()  # repeated cycles: label each potential once, where it first occurs
        for _, r in ok.iterrows():
            if r["branch"] != "reverse" and r["potential_V"] not in labelled:
                labelled.add(r["potential_V"])
                ax.annotate(f"{r['potential_V']:g}", (r[x], r[y]), xytext=(3, 3),
                            textcoords="offset points", fontsize=6, color="black")


def ab_path(results: pd.DataFrame, settings: Settings, label_potentials: bool = True):
    plt = _plt()
    with plt.rc_context(_STYLE):
        fig, ax = plt.subplots(figsize=(SINGLE_COLUMN_IN, SINGLE_COLUMN_IN))
        _path(ax, results, "a*", "b*", label_potentials)
        ax.axhline(0, color="0.85", lw=0.5, zorder=0)
        ax.axvline(0, color="0.85", lw=0.5, zorder=0)
        ax.set_aspect("equal", adjustable="datalim")
        ax.set_xlabel("a*")
        ax.set_ylabel("b*")
    return fig


def xy_path(results: pd.DataFrame, settings: Settings, zoom: bool = True,
            label_potentials: bool = True):
    plt = _plt()
    with plt.rc_context(_STYLE):
        fig, ax = plt.subplots(figsize=(SINGLE_COLUMN_IN, SINGLE_COLUMN_IN))
        wl, locus = spectral_locus(settings.observer)
        keep = (wl >= 380) & (wl <= 700)
        ax.plot(np.r_[locus[keep, 0], locus[keep, 0][0]], np.r_[locus[keep, 1], locus[keep, 1][0]],
                color="0.6", lw=0.6, zorder=0)
        w = white_xy(settings)
        ax.plot(*w, marker="+", color="0.2", ms=6, mew=0.8, zorder=2, ls="none",
                label=f"white ({settings.illuminant})")
        _path(ax, results, "x", "y", label_potentials)
        ok = results[results["status"] == "ok"]
        if zoom and len(ok):
            pts = np.vstack([ok[["x", "y"]].to_numpy(float), w])
            centre = (pts.max(0) + pts.min(0)) / 2
            half = max(float((pts.max(0) - pts.min(0)).max()) / 2 * 1.25, 0.005)
            ax.set_xlim(centre[0] - half, centre[0] + half)
            ax.set_ylim(centre[1] - half, centre[1] + half)
        else:
            for nm in (460, 480, 500, 520, 540, 560, 580, 600, 620):
                i = int(np.argmin(np.abs(wl - nm)))
                ax.annotate(f"{nm}", locus[i], xytext=(-3, 0), textcoords="offset points",
                            ha="right", fontsize=6, color="0.45")
            ax.set_xlim(0, 0.8)
            ax.set_ylim(0, 0.9)
        ax.set_aspect("equal")
        ax.set_xlabel("x")
        ax.set_ylabel("y")
        ax.legend(frameon=False, loc="best")
    return fig


def spectra(series: Series, results: pd.DataFrame, cmap: str = "viridis"):
    """Measured spectra of all states, coloured by potential (or time, or measurement order)."""
    plt = _plt()
    axis = experiment_axis(results) or "sequence"
    label = {"potential_V": "Potential (V)", "time_s": "Time (s)", "sequence": "Measurement order"}
    with plt.rc_context(_STYLE):
        fig, ax = plt.subplots(figsize=(SINGLE_COLUMN_IN * 1.15, SINGLE_COLUMN_IN * 0.75))
        values = results[axis].to_numpy(float)
        norm = plt.Normalize(np.nanmin(values), np.nanmax(values) if np.nanmax(values) >
                             np.nanmin(values) else np.nanmin(values) + 1)
        colormap = plt.get_cmap(cmap)
        for _, r in results.sort_values("sequence").iterrows():
            m = series.measured.get(r["state_id"])
            if m is None:
                continue
            ax.plot(m["wavelength_nm"], 100 * m["T"], color=colormap(norm(r[axis])), lw=0.8,
                    ls="--" if r["branch"] == "reverse" else "-",
                    alpha=1.0 if r["status"] == "ok" else 0.35)
        if (results["branch"] == "reverse").any():
            ax.plot([], [], color="0.3", lw=0.8, label="forward")
            ax.plot([], [], color="0.3", lw=0.8, ls="--", label="reverse")
            ax.legend(frameon=False, loc="best")
        sm = plt.cm.ScalarMappable(norm=norm, cmap=colormap)
        fig.colorbar(sm, ax=ax, pad=0.02).set_label(label[axis])
        ax.set_xlabel("Wavelength (nm)")
        ax.set_ylabel("Transmittance (%)")
        ax.set_xlim(series.profile.start, series.profile.end)
    return fig


def lightness(results: pd.DataFrame, settings: Settings):
    """L* (top) and luminous transmittance (bottom) against potential, time or order.

    Forward segments are solid and reverse segments dashed; the turning point joins them.
    """
    plt = _plt()
    ok = results[results["status"] == "ok"]
    x = experiment_axis(ok) if len(ok) else None
    x = x or "sequence"
    table = results.assign(tau=100 * results["luminous_T"])
    tau_label = ("τv (%)" if settings.is_tau_v else
                 f"Y ({settings.illuminant}, {settings.observer_label})")
    with plt.rc_context(_STYLE):
        fig, (top, bottom) = plt.subplots(2, 1, sharex=True, figsize=(SINGLE_COLUMN_IN,
                                                                     SINGLE_COLUMN_IN * 1.05))
        for ax, column, colour, ylabel in ((top, "L*", "#11625f", "L*"),
                                           (bottom, "tau", "#b07a1f", tau_label)):
            for branch, run in _segments(table, x, column):
                pts = np.array(run, float)
                ax.plot(pts[:, 0], pts[:, 1], color=colour, ls="--" if branch == "reverse" else "-")
            ax.scatter(ok[x], table.loc[ok.index, column], s=12, c=list(ok["srgb_hex"]),
                       edgecolors="0.15", linewidths=0.4, zorder=3)
            ax.set_ylabel(ylabel)
        if (ok["branch"] == "reverse").any():
            top.plot([], [], color="0.3", label="forward")
            top.plot([], [], color="0.3", ls="--", label="reverse")
            top.legend(frameon=False, loc="best")
        bottom.set_xlabel({"potential_V": "Potential (V)", "time_s": "Time (s)",
                           "sequence": "Measurement order"}[x])
        fig.align_ylabels()
    return fig


def hysteresis(pairs: pd.DataFrame, uncertainty: pd.DataFrame | None = None):
    """ΔE00 between forward and reverse states at the same potential, one line per cycle.

    When the film was scanned more than once, a grey area shows the largest ΔE00 between
    cycles at each potential: forward/reverse differences above it exceed the cycle-to-cycle
    variation. With an uncertainty table (:func:`colorlab.analysis.uncertainty`) a dotted line
    shows, at each potential, the largest ΔE00 that two measurements of one of the paired
    states reach from the measurement uncertainty alone (95th percentile)."""
    plt = _plt()
    with plt.rc_context(_STYLE):
        fig, ax = plt.subplots(figsize=(SINGLE_COLUMN_IN, SINGLE_COLUMN_IN * 0.7))
        repeat = (pairs.dropna(subset=["cycle_variation_dE00"]).groupby("potential_V")["cycle_variation_dE00"]
                  .max().sort_index())
        if len(repeat):
            ax.fill_between(repeat.index, 0, repeat.to_numpy(), color="0.85", lw=0, zorder=0,
                            label="between cycles (largest)")
        if uncertainty is not None and len(uncertainty):
            limit = uncertainty.set_index("state_id")["same_state_dE00_95"]
            valid = pairs.dropna(subset=["dE00"])
            floor = (valid.assign(limit=np.maximum(valid["forward_state"].map(limit),
                                                   valid["reverse_state"].map(limit)))
                     .groupby("potential_V")["limit"].max().sort_index())
            if floor.notna().any():
                ax.plot(floor.index, floor.to_numpy(), color="0.35", ls=":", lw=1.0,
                        label="measurement uncertainty (95 %)")
        for cycle, group in pairs.dropna(subset=["dE00"]).groupby("cycle", sort=False):
            group = group.sort_values("potential_V")
            ax.plot(group["potential_V"], group["dE00"], marker="o", ms=3,
                    label=f"cycle {cycle}")
        ax.set_xlabel("Potential (V)")
        ax.set_ylabel("ΔE00 (reverse vs forward)")
        ax.set_ylim(bottom=0)
        if pairs["cycle"].nunique() > 1 or len(repeat) or uncertainty is not None:
            ax.legend(frameon=False)
    return fig


def single_wavelength(contrast: pd.DataFrame, results: pd.DataFrame):
    """ΔE00 from the reference against the transmittance change at one wavelength.

    If the single wavelength described the colour change, the states would lie on one
    rising curve; states at the same ΔT but different heights have the same contrast and a
    different colour. Reverse-branch segments are dashed."""
    plt = _plt()
    table = results.drop(columns=["dT_percent"], errors="ignore").merge(
        contrast[["state_id", "dT_percent"]], on="state_id", how="left")
    table.loc[table["dT_percent"].isna(), "status"] = "no single-wavelength value"
    wavelength = float(contrast["wavelength_nm"].iloc[0])
    with plt.rc_context(_STYLE):
        fig, ax = plt.subplots(figsize=(SINGLE_COLUMN_IN, SINGLE_COLUMN_IN * 0.8))
        _path(ax, table, "dT_percent", "dE00", label_axis=True)
        ax.axvline(0, color="0.85", lw=0.5, zorder=0)
        ax.set_xlabel(f"ΔT at {wavelength:g} nm (%T, from the reference)")
        ax.set_ylabel("ΔE00 from the reference")
        ax.set_ylim(bottom=0)
    return fig


def switching(progress: pd.DataFrame, settings: Settings, wavelength_nm: float | None,
              fraction: float = 0.9):
    """Progress of every potential step towards its end state against the time since the
    step, for colouring (top) and bleaching (bottom): transmittance at one wavelength,
    luminous transmittance and colour (1 - ΔE00 to the end / ΔE00 of the step). The dotted
    line is ``fraction``; where a curve crosses it is the switching time of that measure."""
    plt = _plt()
    directions = [d for d in ("colouring", "bleaching") if (progress["direction"] == d).any()]
    tau = "τv" if settings.is_tau_v else "Y"
    measures = [("progress_T", f"T at {wavelength_nm:g} nm" if wavelength_nm else "T",
                 "#1a4f8a", "-"),
                ("progress_luminous", tau, "#b07a1f", "--"),
                ("progress_dE00", "colour (ΔE00)", "#11625f", "-")]
    with plt.rc_context(_STYLE):
        fig, axes = plt.subplots(len(directions), 1, sharex=True, squeeze=False,
                                 figsize=(SINGLE_COLUMN_IN,
                                          SINGLE_COLUMN_IN * (0.45 + 0.4 * len(directions))))
        for ax, direction in zip(axes[:, 0], directions):
            part = progress[progress["direction"] == direction]
            for column, label, colour, ls in measures:
                if part[column].isna().all():
                    continue
                for k, (_, step) in enumerate(part.groupby("step", sort=False)):
                    ax.plot(step["t_s"], 100 * step[column], color=colour, ls=ls, lw=0.9,
                            label=label if k == 0 else None)
            ax.axhline(100 * fraction, color="0.5", ls=":", lw=0.6)
            ax.set_ylabel(f"{direction.capitalize()} progress (%)")
        axes[0, 0].legend(frameon=False, loc="lower right")
        axes[-1, 0].set_xlabel("Time since the potential step (s)")
        fig.align_ylabels()
    return fig


def _save(fig, fmt: str) -> bytes:
    if fmt not in FORMATS:
        raise ValueError(f"format must be one of {FORMATS}")
    buffer = io.BytesIO()
    with _plt().rc_context(_STYLE):  # font embedding and editable SVG text apply at save time
        fig.savefig(buffer, format=fmt, dpi=600 if fmt == "png" else None,
                    bbox_inches="tight", pad_inches=0.02)
    return buffer.getvalue()


def render(fig, fmt: str = "svg", close: bool = True) -> bytes:
    """Figure as bytes; PNG at 600 dpi."""
    data = _save(fig, fmt)
    if close:
        _plt().close(fig)
    return data


def build_all(series: Series, results: pd.DataFrame, settings: Settings,
              pairs: pd.DataFrame | None = None, contrast: pd.DataFrame | None = None,
              uncertainty: pd.DataFrame | None = None,
              progress: pd.DataFrame | None = None, fraction: float = 0.9) -> dict:
    """{name: figure} for every figure that applies to this series."""
    figures = {"ab_path": ab_path(results, settings), "xy_path": xy_path(results, settings),
               "spectra": spectra(series, results), "lightness": lightness(results, settings)}
    if pairs is not None and pairs["dE00"].notna().any():
        figures["hysteresis"] = hysteresis(pairs, uncertainty)
    if contrast is not None and contrast["dT_percent"].notna().sum() >= 2:
        figures["single_wavelength"] = single_wavelength(contrast, results)
    if progress is not None and (progress["direction"] != "").any():
        wavelength = (float(contrast["wavelength_nm"].iloc[0])
                      if contrast is not None and len(contrast) else None)
        figures["switching"] = switching(progress, settings, wavelength, fraction)
    return figures


def write_all(folder: str | Path, series: Series, results: pd.DataFrame, settings: Settings,
              pairs: pd.DataFrame | None = None, formats: tuple[str, ...] = ("svg", "png"),
              contrast: pd.DataFrame | None = None,
              uncertainty: pd.DataFrame | None = None,
              progress: pd.DataFrame | None = None, fraction: float = 0.9) -> list[Path]:
    folder = Path(folder)
    folder.mkdir(parents=True, exist_ok=True)
    paths = []
    for name, fig in build_all(series, results, settings, pairs, contrast, uncertainty,
                               progress, fraction).items():
        for fmt in formats:
            path = folder / f"{name}.{fmt}"
            path.write_bytes(_save(fig, fmt))
            paths.append(path)
        _plt().close(fig)
    return paths
