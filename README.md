# ColorLab

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24710851.svg)](https://doi.org/10.5281/zenodo.24710851)

ColorLab turns the UV-Vis transmission spectra of an electrochromic film into colour.
You give it the spectra measured at each potential (or time). It tells you what colour
the film has in each state, how far that colour is from a reference state, and whether
the forward and reverse scans pass through the same colours.

## Why

**Same transmittance at 550 nm. Different colour.**

Electrochromic switching is usually reported at one wavelength. Two states of a film can
have the same transmittance at that wavelength and still look clearly different, because
the rest of the spectrum has changed. ColorLab uses the whole visible spectrum instead.

<p align="center"><img src="docs/images/hysteresis_scan.gif" width="880" alt="Animation of a cyclic potential scan, state by state: the transmission spectrum, the a*-b* colour path that the forward and reverse scans trace, and the colour with its L*a*b* values"></p>

A synthetic cyclic scan from 0 V to +0.8 V and back to 0 V in 0.05 V steps. Left: the
spectrum of the current state. Middle: the path of the film through the a\*-b\* colour
plane. Right: the colour and its values. Every frame is one measured state; nothing is
interpolated.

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

## What ColorLab does

- **Gives the colour of every state.** CIELAB coordinates (L\* for lightness, a\* from
  green to red, b\* from blue to yellow), CIE xy chromaticity, dominant wavelength and
  luminous transmittance.
- **Measures colour differences.** ΔE00 (CIEDE2000) between each state and a reference
  state. As a rough guide, a ΔE00 near 1 is close to the smallest difference people can
  see. The formula is made for small differences (up to about 5); larger values still put
  states in order, but they do not tell you how much more different a colour looks.
- **Shows what one wavelength misses.** Next to the colour difference it gives the
  transmittance change at one wavelength (yours, or where the change is largest), and
  lists states with the same transmittance there but a different colour.
- **Keeps forward and reverse scans apart.** For every potential measured on both scans,
  it gives the colour difference between them. Potentials are matched, never
  interpolated. If you scanned the film more than once, it also tells you whether that
  difference is larger than the difference from one cycle to the next.
- **Times switching by colour, not only at one wavelength.** For potential steps measured
  over time, it gives the time to reach 90 % of the change (t90) at one wavelength, by
  luminous transmittance and by colour, and when the colour settles. The colour can take
  much longer than the wavelength usually reported.
- **Tells you which differences the instrument can resolve.** Give the noise, offset,
  scale and wavelength uncertainty of your spectrophotometer, and ColorLab carries them
  through the colour calculation by Monte Carlo trials (JCGM 101:2008). You get the
  uncertainty of every colour value and the ΔE00 that two measurements of the same state
  can reach by chance, so you can see which differences are larger than that.
- **Checks instead of guessing.** The unit of your values must be declared, spectra that
  do not cover the visible range get no colour, and every problem is reported with its
  line number in your file.
- **Makes results repeatable.** CSV tables, a settings file with the checksum of your
  input, figures (SVG, PDF or PNG) and a single-file HTML report.
- **Reads your files as they are.** A long CSV, or the wide table that most UV-Vis
  software exports (CSV or Excel, one column per potential).

Settings: illuminant D65 or A, 2° or 10° observer, 380-780 nm in 5 nm steps or
360-830 nm in 1 nm steps.

## Install

You need Python 3.10 or newer.

```
git clone https://github.com/deryahazal/ColorLab.git
cd ColorLab
python -m pip install -e ".[app]"
```

A virtual environment is recommended; see [docs/usage.md](docs/usage.md).

## Use

**In the browser.** Start the local app, load your file or one of the examples, move
through the states, compare two states and download the results:

```
python -m streamlit run app/streamlit_app.py
```

The app runs on your own computer only (`localhost`).

**From the command line.** Analyse a file, print the colour of every state, and write
the result files, figures and report to `results/`:

```
python -m colorlab analyze examples/hysteresis_scan.csv --out results --figures svg --report
```

**With an instrument export.** For a wide table with one column per potential, say how
the table is laid out and what unit the values have:

```
python -m colorlab analyze export.csv --layout shared --unit percent
```

All options are listed in [docs/usage.md](docs/usage.md).

## Your data

One row is one state at one wavelength:

```
state_id,sequence,potential_V,wavelength_nm,transmittance,unit
s1,1,0.0,380,67.0,percent
s1,1,0.0,385,66.5,percent
...
s2,2,0.2,380,58.21,percent
...
```

- **Required columns:** `state_id`, `sequence` (the measurement order), `wavelength_nm`,
  `transmittance` or `absorbance`, `unit`, and `potential_V` or `time_s`.
- **Coverage:** to get a colour, a spectrum must cover 380-780 nm with measured points at
  most 5 nm apart.
- **Wide tables** need a header row that gives the potential or time of each column,
  for example `Wavelength (nm), 0 V, 0.2 V, 0.4 V`.

The full rules are in [docs/data_contract.md](docs/data_contract.md).

## Output

| File | Contents |
|---|---|
| `coordinates.csv` | Colour values of every state |
| `hysteresis.csv` | Forward vs reverse scan at the same potential |
| `cycle_variation.csv` | Differences from cycle to cycle on the same film |
| `single_wavelength.csv` | Transmittance change at one wavelength next to ΔE00 |
| `switching.csv` | Switching time of every potential step (t90 by wavelength, luminous transmittance and colour) |
| `switching_progress.csv` | Progress of every state of every step towards its end |
| `uncertainty.csv` | Uncertainty of every colour value, with `--u-noise` and the other `--u-` options |
| `issues.csv` | Every data-quality decision, with the line in your file |
| `settings.json` | Settings, data sources, software versions and the checksum of your file |
| `figures/` | Publication figures, with `--figures` |
| `report.html` | Methods, results, data quality and references in one file, with `--report` |

Your input file is never changed.

## How accurate it is

ColorLab has been checked against published reference values:

- 34 published CIEDE2000 test pairs (Sharma et al., 2005): largest error 0.00005
- the official CIE D65 table at 1 nm: within 0.00003
- reference calculations with colour-science: within 0.000001

It has not yet been compared with a colorimeter measuring a real film. Details:
[docs/validation.md](docs/validation.md).

## Cite and license

If you use ColorLab in your work, please cite it: see [CITATION.cff](CITATION.cff) or
the Zenodo archive, [doi:10.5281/zenodo.24710851](https://doi.org/10.5281/zenodo.24710851).

MIT © 2026 Derya Hazal Yıldırım. Colorimetric tables via
[colour-science](https://www.colour-science.org/).
