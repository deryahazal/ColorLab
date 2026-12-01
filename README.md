# ColorLab

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24710851.svg)](https://doi.org/10.5281/zenodo.24710851)

**Same transmittance at 550 nm. Different colour.**

Electrochromic switching is usually reported at one wavelength. ColorLab reads the whole
visible spectrum of every measured state and turns a potential- or time-resolved series
into CIELAB colour paths: in measurement order, with forward and reverse scans kept apart
and every assumption written down.

<p align="center"><img src="docs/images/hysteresis_scan.gif" width="880" alt="Animation of a cyclic potential scan, state by state: the transmission spectrum, the a*-b* colour path that the forward and reverse scans trace, and the colour with its L*a*b* values"></p>
A synthetic cyclic scan from 0 V to +0.8 V and back to 0 V in 0.05 V steps. Every frame is
one measured state; nothing is interpolated. Made with `python docs/make_animation.py`.

<table>
<tr>
<td width="50%"><img src="docs/images/same_at_550nm.png" alt="Nine transmission spectra that all cross 50 % at 550 nm"></td>
<td width="50%"><img src="docs/images/hysteresis_loop.png" alt="a*-b* path of a cyclic scan: the reverse branch returns along a different path"></td>
</tr>
<tr>
<td>Nine states, all 50 % at 550 nm.<br>From first to last: <b>ΔE00 = 18.8</b>.</td>
<td>One potential, two colours.<br>Reverse vs forward scan: up to <b>ΔE00 = 6.0</b>.</td>
</tr>
</table>

## Context

I work with electrochromic polymers and UV-Vis spectroelectrochemistry, where a
colour change is usually summarised by the optical contrast at one chosen wavelength.
That number does not show what happens elsewhere in the spectrum, or which colours a
film passes through at intermediate potentials. ColorLab makes the steps from a
measured spectrum to a statement about colour explicit and repeatable.

## What you get

- **Colour of every state**: L\*a\*b\*, CIEDE2000, xy, dominant wavelength, luminous transmittance
- **Hysteresis in colour**: forward vs reverse ΔE00 at each potential, never interpolated
- **Checks that never guess**: declared units, no clipping, no extrapolation, the file line of every issue
- **Reproducible output**: CSV results, `settings.json` with the input hash, SVG/PDF/PNG figures,
  and a single-file HTML report with methods, results and references
- **Your files as they are**: long CSV or instrument exports (CSV/Excel, one column per potential)

Illuminant D65 or A, 2° or 10° observer, 380-780 nm at 5 nm or 360-830 nm at 1 nm.

## Quick start

```
python -m pip install -e ".[app]"
python -m streamlit run app/streamlit_app.py
python -m colorlab analyze examples/hysteresis_scan.csv --out results --figures svg --report
```

Options, outputs and instrument formats: [docs/usage.md](docs/usage.md).

## Validated against

- 34 published CIEDE2000 test pairs (Sharma et al., 2005): max error 5e-5
- the official CIE 1 nm D65 table: within 3e-5
- colour-science reference calculations: within 1e-6

ColorLab is numerically verified; a comparison with a colorimeter on a real film is still
to come. Details: [docs/validation.md](docs/validation.md) and
[docs/data_contract.md](docs/data_contract.md).

## License

MIT © 2026 Derya Hazal Yıldırım. Colorimetric tables via
[colour-science](https://www.colour-science.org/). How to cite: [CITATION.cff](CITATION.cff),
archived on Zenodo as [doi:10.5281/zenodo.24710851](https://doi.org/10.5281/zenodo.24710851).
