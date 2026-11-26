# ColorLab

**Can two states transmit exactly 50 % at 550 nm and still have different colours?**

ColorLab turns potential- or time-resolved transmission spectra into CIELAB colour
trajectories. Explore measured states in the order they were measured, compare forward
and reverse scans, and export colour differences together with the assumptions behind them.

> Status: early development (v0.1.0.dev0). The numerical core is tested; the data
> contract may still change.

## Why

Electrochromic switching is usually summarised by optical contrast at one wavelength.
That number cannot show what happens elsewhere in the visible range, or which colours
the film passes through between its end states. Two spectra that are identical at 550 nm
can look clearly different:

| | first state | last state |
|---|---:|---:|
| T at 400 / 550 / 700 nm | 65 / 50 / 35 % | 35 / 50 / 65 % |
| L\*, a\*, b\* (D65, 2°) | 75.65, −2.68, −10.14 | 76.48, +2.60, +11.41 |

ΔE00 = 18.82 and ΔE\*ab = 22.20 under D65 (ΔE00 = 22.64 under illuminant A).
The spectra are `T = 0.50 ∓ 0.001 (λ − 550)`; see `colorlab/synthetic.py`.

## What you get

- L\*a\*b\*, CIEDE2000 and ΔE\*ab against a reference state of your choice
- CIE 1931 xy, dominant (or complementary) wavelength and excitation purity
- luminous transmittance τv (D65), and its change between states
- a\*–b\* and xy trajectories in measurement order, with forward and reverse scans kept apart
- forward vs reverse ΔE00 at every potential measured on both branches (no interpolation)
- publication-ready figures: SVG with editable text, PDF, 600 dpi PNG
- CSV or Excel input, in the long format or as instrument-style wide tables

## Install

```
py -m venv .venv
.venv\Scripts\activate
py -m pip install -e ".[app]"
```

(On macOS/Linux use `python3` and `source .venv/bin/activate`.)

## Use

Local app (runs on `localhost` only):

```
py -m streamlit run app/streamlit_app.py
```

Command line:

```
py -m colorlab analyze examples/hysteresis_scan.csv --compare c1_f03 c1_r07 --out results
py -m colorlab analyze examples/hysteresis_scan_360-830nm_1nm.csv --profile full --observer 10 --profile-check
```

Instrument-style wide tables (one column per potential) work directly; declare the unit,
and optionally let ColorLab derive forward/reverse branches from the order of potentials:

```
py -m colorlab analyze examples/wide/hysteresis_scan_pairs_semicolon.csv --layout pairs --unit percent --infer-branches --optical-reference air
py -m colorlab convert my_export.xlsx --layout shared --unit percent --output series_long.csv
```

With `--out results`, ColorLab writes `coordinates.csv` (XYZ, L\*a\*b\*, ΔE to the reference for every state),
`hysteresis.csv` (forward vs reverse at the same potential, when branches are known),
`issues.csv` (data-quality decisions) and `settings.json` (illuminant, observer, grid,
library versions and the SHA-256 of the input file). The input file is never modified.
Add `--figures svg,png` (or `pdf`) to also write publication figures to `results/figures/`.

## Input

Long-format CSV, one row per state and wavelength. Minimal example:

```
state_id,sequence,potential_V,branch,wavelength_nm,transmittance,unit,optical_reference
c1_f03,3,0.4,forward,380,49.42,percent,air
...
```

Units must be declared (`percent`, `fraction`, or `decadic` for an `absorbance` column).
Wide tables are supported in two layouts (`shared`: one wavelength column; `pairs`:
wavelength/value column pairs). `,` `;` and tab separators, decimal commas, UTF-8 and
Windows-1254 files, and `.xlsx` workbooks are read. See
[docs/data_contract.md](docs/data_contract.md) for all columns and the rules applied.

## What is computed

- CIE 1931 2° or CIE 1964 10° observer, illuminant D65 or A, weighted-ordinate summation;
  white = perfect transmitter under the same settings.
- Two profiles: `visible` (380–780 nm, 5 nm; default) and `full` (360–830 nm, 1 nm, for
  spectra measured at 1 nm or finer). `--profile-check` reports, state by state, how much
  the visible profile differs from the full one for your measurement.
- CIELAB, CIEDE2000 (kL = kC = kH = 1) and ΔE\*ab.
- xy chromaticity; dominant wavelength and excitation purity against the illuminant's white
  (purples get a negative complementary wavelength); luminous transmittance Y/100, which
  under D65 is the τv of ISO 9050 / EN 410 (computed here on the 5 nm grid).
- An approximate sRGB swatch for the screen (Bradford adaptation, gamut flag).

Colour is **not** computed when a spectrum does not cover 380–780 nm or has a gap
wider than 5 nm. Missing ends are never extrapolated. States measured against
different optical references or geometries are not compared.

## Validation

`py -m pytest` checks, among others: neutral filters (L\* = 0, 76.0693, 100),
the 34 published CIEDE2000 pairs of Sharma et al. (2005) to 1e-4, agreement with an
independent weighted sum within 0.01, and the 550 nm counter-example above.
See [docs/validation.md](docs/validation.md).

## Limitations (v0.1)

- Transmission only (no reflectance, emission or angle-resolved colour).
- D65 above 780 nm is extended from the CIE daylight basis functions (colour-science's
  D65 table ends at 780 nm). Checked against the official CIE 1 nm D65 dataset: at most
  2.8e-5 relative difference over 360–830 nm and |ΔL\*a\*b\*| ≤ 2.3e-5 (see
  [docs/validation.md](docs/validation.md)).
- Luminous transmittance is reported as Y/100; it is the τv of ISO 9050 only for D65 with
  the 2° observer.
- The sRGB swatch is approximate, and only indicative for the 10° observer.

## Acknowledgements and data

Colorimetric tables come from [colour-science](https://www.colour-science.org/), which
reproduces the CIE datasets. CIEDE2000 test pairs: G. Sharma, W. Wu, E. N. Dalal,
*Color Res. Appl.* 30 (2005) 21–30, doi:10.1002/col.20070.

## License

MIT for the code. See [LICENSE](LICENSE).
