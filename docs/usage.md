# Using ColorLab

## Install

```
python -m venv .venv
.venv\Scripts\activate
python -m pip install -e ".[app]"
```

On macOS/Linux use `python3 -m venv .venv` and `source .venv/bin/activate`.
Extras: `app` (Streamlit app, Excel, figures), `excel` (openpyxl), `figures` (matplotlib),
`dev` (tests).

## Local app

```
python -m streamlit run app/streamlit_app.py
```

Runs on `localhost` only. Load a file or an example, choose illuminant, observer and
profile, move through the measured states, compare two states, and download
`coordinates.csv`, `settings.json`, the HTML report and publication figures.

## Command line

```
python -m colorlab analyze examples/hysteresis_scan.csv --compare c1_f03 c1_r07 --out results --figures svg,png --report
python -m colorlab analyze examples/hysteresis_scan_360-830nm_1nm.csv --profile full --observer 10 --profile-check
python -m colorlab analyze examples/hysteresis_scan_3cycles.csv --out results --report
```

| Option | Meaning |
|---|---|
| `--illuminant D65\|A` | CIE illuminant (default D65) |
| `--observer 2\|10` | CIE 1931 2° or CIE 1964 10° observer (default 2) |
| `--profile visible\|full` | 380-780 nm / 5 nm (default) or 360-830 nm / 1 nm |
| `--profile-check` | ΔE00 between the full and visible profile, state by state |
| `--reference STATE` | reference state for ΔE (default: first computed state) |
| `--compare A B` | difference between two states |
| `--tolerance-V` | potential tolerance for forward/reverse pairing and for repeats (default 0.001) |
| `--out DIR` | write the result files below |
| `--figures svg,pdf,png` | also write figures to `DIR/figures` |
| `--report` | also write `DIR/report.html`, a single-file report (see below) |

Files written with `--out`:

- `coordinates.csv`: XYZ, xy, L\*a\*b\*, dominant wavelength, purity, luminous
  transmittance and ΔE to the reference for every state
- `hysteresis.csv`: forward vs reverse at the same potential (when branches are known);
  with repeated scans also the largest difference between repeats at that potential
  (`repeat_dE00`), `ratio_to_repeat` and `exceeds_repeat`
- `repeatability.csv`: with repeated scans of the same film, the colour differences
  between them for every branch and potential (see below)
- `profile_check.csv`: with `--profile-check`
- `issues.csv`: every data-quality decision, with the line in the input file
- `settings.json`: illuminant, observer, grid, data sources, library versions and the
  SHA-256 of the input file
- `report.html`: with `--report`

The input file is never modified.

## Repeated scans

A forward/reverse difference only means something if it is larger than the difference
between two measurements of the same thing. When the same film was scanned more than once,
ColorLab measures that directly:

- **Repeats** are states of the same film (same `sample_id`, `specimen_id`,
  `optical_reference` and `geometry`) on the same branch at the same potential, from a
  different `cycle` or `replicate_id`. Different specimens are never treated as repeats.
- For each such group, ΔE00 is computed between every two repeats (`repeatability.csv`:
  `runs`, `comparisons`, `max_dE00`, `mean_dE00`).
- Every forward/reverse pair is compared with the largest repeat difference at its
  potential, on either branch. `exceeds_repeat` is true when the forward/reverse difference
  is larger.

With two or three cycles this is a transparent comparison, not a statistical test. Drift of
the film between cycles counts as a repeat difference, which makes the comparison
conservative. Without a declared branch, repeats are only used where each run has a single
state at that potential; otherwise forward and reverse could be mixed up.

`examples/hysteresis_scan_3cycles.csv` is a synthetic series of three cycles with 0.2 %T noise.

## HTML report

`--report` (or *Prepare report* in the app) writes one self-contained HTML file that is
written like the methods and results sections of a paper:

1. **Data**: file, checksum, number of states, potential or time range, scan direction,
   optical reference and geometry.
2. **Colorimetric method**: the summation, illuminant and observer, white, CIELAB,
   CIEDE2000, chromaticity, dominant wavelength and luminous transmittance, with the
   standards they follow.
3. **Results**: the coordinates of every state (Table 1), the figures, repeated scans,
   forward vs reverse at equal potential and, with `--profile-check`, the influence of the
   wavelength range.
4. **Data quality**: every importer decision, with the line in the input file.
5. **Reproducibility**: settings, software versions and the full `settings.json`.
6. **Limitations** and **References**.

Every number in the report comes from the same tables as the CSV files. Figures are
embedded as SVG, so the file opens offline and prints on A4; without matplotlib the
report is written without figures. Text taken from the input file is escaped.

## Instrument exports (wide tables)

One column per potential (or time), as most UV-Vis software writes them:

```
python -m colorlab analyze export.csv --layout shared --unit percent --infer-branches --optical-reference air
python -m colorlab analyze export.csv --layout pairs --unit percent
python -m colorlab convert export.xlsx --layout shared --unit percent --output series_long.csv
```

`shared` has one wavelength column; `pairs` has a wavelength/value pair per state.
Column headers carry the axis (`0.4`, `+0,4 V`, `400 mV`, `30 s`). The unit is always
declared; branches are derived from the potential order only with `--infer-branches`.
`,` `;` and tab separators, decimal commas, UTF-8 and Windows-1254 text, and `.xlsx`
workbooks are read. Details: [data_contract.md](data_contract.md).

## What is computed

- Weighted-ordinate summation; white = perfect transmitter under the same settings.
- CIELAB, CIEDE2000 (kL = kC = kH = 1) and ΔE\*ab.
- xy; dominant wavelength and excitation purity (purples: negative complementary
  wavelength); luminous transmittance Y/100, which is the τv of ISO 9050 only for D65 with
  the 2° observer.
- An approximate sRGB swatch for the screen (Bradford adaptation, gamut flag).

Colour is not computed when a spectrum does not cover the profile range or has a gap wider
than the profile step. Missing ends are never extrapolated, and states measured against
different optical references or geometries are not compared.

## Limitations

- Transmission only (no reflectance, emission or angle-resolved colour).
- D65 above 780 nm is extended from the CIE daylight basis functions; it agrees with the
  official CIE 1 nm table to 2.8e-5 ([validation.md](validation.md)).
- The sRGB swatch is approximate, and only indicative for the 10° observer.
