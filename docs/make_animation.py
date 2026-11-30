"""Write the README animation, docs/images/hysteresis_scan.gif.

    py docs/make_animation.py

A synthetic cyclic scan (0 -> +0.8 V -> 0 V in 0.05 V steps, see
``colorlab.synthetic.hysteresis_scan``) is analysed with the default settings, and every
frame shows one measured state: its spectrum, its place on the a*-b* path so far, and
its approximate colour with L*a*b*, luminous transmittance and ΔE00 to the first state.
Each frame is a computed state; nothing is interpolated between states. The output is
deterministic, so re-running the script after a change shows up in the diff only when
the picture changes.
"""

from __future__ import annotations

import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from PIL import Image  # noqa: E402  (installed with matplotlib)

from colorlab.analysis import compute  # noqa: E402
from colorlab.core import Settings  # noqa: E402
from colorlab.importer import read_series  # noqa: E402
from colorlab.synthetic import hysteresis_scan  # noqa: E402

OUT = Path(__file__).resolve().parent / "images" / "hysteresis_scan.gif"
STEP_V = 0.05
FRAME_MS = 280
HOLD_LAST_MS = 2600
PALETTE_SIZE = 128
STYLE = {"font.size": 9, "axes.labelsize": 9, "xtick.labelsize": 8, "ytick.labelsize": 8,
         "axes.linewidth": 0.6, "axes.spines.top": False, "axes.spines.right": False,
         "font.family": "DejaVu Sans"}


def main(out: Path = OUT) -> Path:
    settings = Settings()
    series = read_series(hysteresis_scan(step_V=STEP_V), profile=settings.profile)
    results = compute(series, settings).sort_values("sequence").reset_index(drop=True)
    wl = settings.profile.wavelengths
    spectra = np.stack([100 * series.spectra[s] for s in results["state_id"]])
    a, b = results["a*"].to_numpy(), results["b*"].to_numpy()
    reverse = (results["branch"] == "reverse").to_numpy()

    with plt.rc_context(STYLE):
        fig = plt.figure(figsize=(8.8, 3.3), dpi=100)
        grid = fig.add_gridspec(1, 3, width_ratios=[1.25, 1.0, 0.75], wspace=0.38,
                                left=0.07, right=0.98, bottom=0.16, top=0.86)
        ax_s, ax_ab, ax_c = (fig.add_subplot(grid[0, i]) for i in range(3))

        # spectra: every state faint, the current one bold
        for i, T in enumerate(spectra):
            ax_s.plot(wl, T, color="0.86", lw=0.6, ls="--" if reverse[i] else "-", zorder=0)
        (current_spectrum,) = ax_s.plot([], [], color="0.1", lw=1.6)
        ax_s.set_xlim(wl[0], wl[-1])
        ax_s.set_ylim(np.floor(spectra.min() / 5) * 5 - 2, np.ceil(spectra.max() / 5) * 5 + 2)
        ax_s.set_xlabel("Wavelength (nm)")
        ax_s.set_ylabel("Transmittance (%)")

        # a*-b* path: drawn up to the current state, forward solid, reverse dashed
        pad = 1.5
        ax_ab.set_xlim(a.min() - pad, a.max() + pad)
        ax_ab.set_ylim(b.min() - pad, b.max() + pad)
        ax_ab.set_aspect("equal", adjustable="box")
        ax_ab.axhline(0, color="0.88", lw=0.5, zorder=0)
        ax_ab.axvline(0, color="0.88", lw=0.5, zorder=0)
        ax_ab.set_xlabel("a*")
        ax_ab.set_ylabel("b*", labelpad=0)
        (forward_line,) = ax_ab.plot([], [], color="0.45", lw=1.0, zorder=1)
        (reverse_line,) = ax_ab.plot([], [], color="0.45", lw=1.0, ls="--", zorder=1)
        dots = ax_ab.scatter([], [], s=16, edgecolors="0.2", linewidths=0.4, zorder=2)
        head = ax_ab.scatter([], [], s=70, edgecolors="0.05", linewidths=1.0, zorder=3)
        ax_ab.scatter([a[0]], [b[0]], s=120, facecolors="none", edgecolors="0.1",
                      linewidths=0.7, zorder=4)

        # current colour and numbers
        ax_c.set_axis_off()
        ax_c.set_xlim(0, 1)
        ax_c.set_ylim(0, 1)
        swatch = plt.Rectangle((0.05, 0.50), 0.9, 0.44, transform=ax_c.transAxes,
                               edgecolor="0.2", linewidth=0.6)
        ax_c.add_patch(swatch)
        numbers = ax_c.text(0.05, 0.43, "", transform=ax_c.transAxes, va="top", ha="left",
                            fontsize=9, family="DejaVu Sans Mono", linespacing=1.45)

        title = fig.text(0.07, 0.94, "", fontsize=11, fontweight="bold", va="center")
        fig.text(0.98, 0.94, "ColorLab · D65, 2°, 380–780 nm / 5 nm", fontsize=8,
                 color="0.4", ha="right", va="center")

        def draw(i: int):
            row = results.iloc[i]
            current_spectrum.set_data(wl, spectra[i])
            current_spectrum.set_linestyle("--" if reverse[i] else "-")
            upto = np.arange(i + 1)
            fwd = upto[~reverse[: i + 1]]
            turn = np.flatnonzero(~reverse)[-1]  # the reverse path starts at the turning point
            rev = np.r_[turn, upto[reverse[: i + 1]]] if reverse[: i + 1].any() else []
            forward_line.set_data(a[fwd], b[fwd])
            reverse_line.set_data(a[rev], b[rev])
            dots.set_offsets(np.c_[a[upto], b[upto]])
            dots.set_facecolors(list(results["srgb_hex"].iloc[upto]))
            head.set_offsets([[a[i], b[i]]])
            head.set_facecolors([row["srgb_hex"]])
            swatch.set_facecolor(row["srgb_hex"])
            direction = "reverse" if reverse[i] else "forward"
            title.set_text(f"E = {row['potential_V']:+.2f} V  ·  {direction} scan".replace("-", "−"))
            numbers.set_text(
                f"L*   {row['L*']:6.2f}\n"
                f"a*   {row['a*']:6.2f}\n"
                f"b*   {row['b*']:6.2f}\n"
                f"τv   {100 * row['luminous_T']:5.1f} %\n"
                f"ΔE00 {row['dE00']:6.2f}".replace("-", "−"))
            return current_spectrum, forward_line, reverse_line, dots, head, swatch, numbers, title

        frames = []
        for i in range(len(results)):
            draw(i)
            fig.canvas.draw()
            frames.append(Image.fromarray(np.asarray(fig.canvas.buffer_rgba())[..., :3]))
        plt.close(fig)

    # one palette for all frames keeps colours steady and the file small
    palette = frames[-1].quantize(colors=PALETTE_SIZE, method=Image.Quantize.MEDIANCUT)
    frames = [f.quantize(palette=palette, dither=Image.Dither.NONE) for f in frames]
    durations = [FRAME_MS] * (len(frames) - 1) + [HOLD_LAST_MS]  # hold the closed loop
    out.parent.mkdir(parents=True, exist_ok=True)
    frames[0].save(out, save_all=True, append_images=frames[1:], duration=durations, loop=0,
                   optimize=True)
    return out


if __name__ == "__main__":
    print(main(Path(sys.argv[1]) if len(sys.argv) > 1 else OUT))
