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
python -m colorlab analyze examples/same_at_550nm.csv --wavelength 550
python -m colorlab analyze examples/hysteresis_scan_3cycles.csv --u-noise 0.2 --u-offset 0.1 --u-scale 0.3 --u-wavelength 0.2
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
| `--wavelength NM` | wavelength for the single-wavelength contrast (default: where the transmittance changes most from the reference, see below) |
| `--same-t PERCENT` | states within this many percentage points of T at that wavelength count as the same (default 1) |
| `--u-noise PERCENT` | standard uncertainty of random noise, independent at every wavelength (percentage points of T) |
| `--u-offset PERCENT` | standard uncertainty of an offset of a whole spectrum (percentage points of T) |
| `--u-scale PERCENT` | standard uncertainty of a scale error of a whole spectrum (percent of T) |
| `--u-wavelength NM` | standard uncertainty of the wavelength scale, the same for every spectrum |
| `--mc-trials N` | Monte Carlo trials (default 10000) |
| `--mc-seed N` | random seed (default 0); the same seed gives the same numbers |
| `--out DIR` | write the result files below |
| `--figures svg,pdf,png` | also write figures to `DIR/figures` |
| `--report` | also write `DIR/report.html`, a single-file report (see below) |

Files written with `--out`:

- `coordinates.csv`: XYZ, xy, L\*a\*b\*, dominant wavelength, purity, luminous
  transmittance and ΔE to the reference for every state
- `hysteresis.csv`: forward vs reverse at the same potential (when branches are known);
  with repeated scans also the largest difference between cycles at that potential
  (`cycle_variation_dE00`), `ratio_to_cycle_variation` and `exceeds_cycle_variation`
- `cycle_variation.csv`: with repeated scans of the same film, the colour differences
  between cycles for every branch and potential (see below)
- `single_wavelength.csv`: transmittance at one wavelength for every state compared with
  the reference, its change (`dT_percent`, `dA`) and the ΔE00 from the same reference
- `uncertainty.csv`: with any `--u-` option, the standard uncertainty of L\*, a\*, b\* and
  luminous transmittance for every state, the 95 % interval of ΔE00 from the reference
  and `same_state_dE00_95` (see below)
- `profile_check.csv`: with `--profile-check`
- `issues.csv`: every data-quality decision, with the line in the input file
- `settings.json`: illuminant, observer, grid, data sources, library versions and the
  SHA-256 of the input file
- `report.html`: with `--report`

The input file is never modified.

## Cycle-to-cycle variation

A forward/reverse difference only means something if it is larger than the difference
between two scans of the same film. When the same film was scanned more than once,
ColorLab measures that directly:

- **Repeats** are states of the same film (same `sample_id`, `specimen_id`,
  `optical_reference` and `geometry`) on the same branch at the same potential, from a
  different `cycle` or `replicate_id`. Different specimens are never treated as repeats.
- For each such group, ΔE00 is computed between every two repeats (`cycle_variation.csv`:
  `runs`, `comparisons`, `max_dE00`, `mean_dE00`).
- Every forward/reverse pair is compared with the largest cycle-to-cycle difference at its
  potential, on either branch. `exceeds_cycle_variation` is true when the forward/reverse
  difference is larger.

With two or three cycles this is a transparent comparison, not a statistical test. The film
may change between cycles, so the differences combine measurement precision with drift of
the film. That is why ColorLab calls it cycle-to-cycle variation and not repeatability,
which in metrology (VIM 2.20) means repeated measurement of an unchanged object over a short
time. Including drift makes the comparison conservative. Without a declared branch, repeats are only used where each run has a single
state at that potential; otherwise forward and reverse could be mixed up.

`examples/hysteresis_scan_3cycles.csv` is a synthetic series of three cycles with 0.2 %T noise.

## Single wavelength and colour

Electrochromic switching is usually reported as the change in transmittance at one
wavelength. ColorLab puts that number next to the colour difference, so you can see what
it misses:

- **Wavelength.** Give it with `--wavelength` (in the app: *Wavelength (nm)*), for example
  the absorption maximum of your film. Without it, ColorLab uses the point of the 380-780 nm
  grid where the transmittance of some state differs most from the reference state, and
  says so.
- **Values.** T at that wavelength is read from the measured spectrum, linearly between the
  two neighbouring points if that wavelength itself was not measured (the `note` column says
  so). `dT_percent` is the change from the reference in percentage points, `dA` =
  -log10(T / T_ref) the change in decadic absorbance (often written ΔOD).
- **Same transmittance, different colour.** Pairs of states whose T differs by at most
  `--same-t` percentage points (default 1) are listed with the ΔE00 between them, largest
  first (report and app).
- **Order.** For every pair of states ColorLab checks whether the one with the larger
  |ΔT| also has the larger ΔE00 from the reference. Pairs whose |ΔT| differ by no more than
  `--same-t` are not counted.
- **Figure** `single_wavelength`: ΔE00 against ΔT. If one wavelength described the colour
  change, the states would lie on one rising curve.

Only states that were compared with the reference (same optical reference and geometry)
are included. The comparison is descriptive.

`examples/same_at_550nm.csv` with `--wavelength 550` is the extreme case: every state has
50 % T, and the first and last differ by ΔE00 = 18.8.

## Measurement uncertainty

A colour difference is only meaningful if it is larger than what the spectrophotometer
itself can produce. ColorLab propagates the uncertainty of the measured transmittance to
every colour value by a Monte Carlo method (JCGM 101:2008, the GUM Supplement 1). You give
standard uncertainties; nothing is assumed, and with none given nothing is computed.

| Component | Option (app field) | Acts on | Typical source |
|---|---|---|---|
| Noise | `--u-noise` (*Noise (%T)*) | every measured point on its own | detector noise |
| Offset | `--u-offset` (*Offset (%T)*) | the whole spectrum, added | zero level, stray light |
| Scale | `--u-scale` (*Scale (% of T)*) | the whole spectrum, multiplied | drift of the 100 % line between baseline and scan |
| Wavelength | `--u-wavelength` (*Wavelength (nm)*) | the wavelength axis of every spectrum | wavelength calibration |

Each value is a standard uncertainty (one standard deviation) with a normal distribution.
Offset and scale are drawn anew for every spectrum, as for drift between scans; the
wavelength shift is the same for all spectra of the series, as for one instrument. The
split matters: noise that is independent at every wavelength largely averages out in the
colour sums, while an offset or scale error that moves the whole spectrum does not (CIE
198-SP2:2018). With 0.5 %T each, an offset gives several times the uncertainty in L\* that
noise does.

In every trial each measured spectrum is perturbed, resampled and turned into colour in
exactly the same way as the measurement itself. The results (`uncertainty.csv`, report,
app):

- `u_L*`, `u_a*`, `u_b*`, `u_luminous_T`: standard deviations over the trials.
- `dE00_low`, `dE00_high`: the 95 % interval of ΔE00 from the reference (2.5th to 97.5th
  percentile). ΔE00 cannot be negative, so for small differences the interval is not
  centred on the value.
- `same_state_dE00_95`: two measurements of the same state are simulated in every trial;
  95 % of the trials give a ΔE00 between them no larger than this. Differences below it
  cannot be told apart from measurement uncertainty. The summary counts how many
  forward/reverse pairs and groups of repeated scans stay within it.

With repeated scans the hysteresis figure shows this limit as a dotted line next to the
cycle-to-cycle variation. Only the stated components are included: sample position,
non-uniformity of the film and the uncertainty of the stated values themselves are not.
Results depend slightly on the seed; with 10000 trials the standard uncertainties of the
three-cycle example agree within about 2 % between seeds.

## HTML report

`--report` (or *Prepare report* in the app) writes one self-contained HTML file that is
written like the methods and results sections of a paper:

1. **Data**: file, checksum, number of states, potential or time range, scan direction,
   optical reference and geometry.
2. **Colorimetric method**: the summation, illuminant and observer, white, CIELAB,
   CIEDE2000, chromaticity, dominant wavelength and luminous transmittance, with the
   standards they follow.
3. **Results**: the coordinates of every state (Table 1), the figures, the measurement
   uncertainty (with the `--u-` options), cycle-to-cycle variation,
   forward vs reverse at equal potential, single wavelength and colour and, with
   `--profile-check`, the influence of the wavelength range.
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
- CIELAB, CIEDE2000 (kL = kC = kH = 1) and ΔE\*ab. CIEDE2000 is defined for small
  differences (reference conditions up to 5 CIELAB units, ISO/CIE 11664-6); larger values
  order states but are not proportional to the perceived difference.
- xy; dominant wavelength and excitation purity. For purples the complementary wavelength
  λc is given, with a negative sign (the colour-science convention).
- Luminous transmittance Y/100, which is the τv of ISO 9050 only for D65 with the 2°
  observer. ISO 9050 sums over a 10 nm table; ColorLab uses the computation grid, which
  changes τv by less than 0.001 percentage points for the examples.
- Measured spectra are resampled by linear interpolation. CIE 15 recommends higher-order
  methods (Lagrange, cubic spline or Sprague) for measured data; because ColorLab never
  interpolates across more than one grid step, the difference stays below 0.02 ΔE00 for
  smooth spectra (tested).
- An approximate sRGB swatch for the screen (Bradford adaptation, gamut flag).

Colour is not computed when a spectrum does not cover the profile range or has a gap wider
than the profile step. Missing ends are never extrapolated, and states measured against
different optical references or geometries are not compared.

## Limitations

- Transmission only (no reflectance, emission or angle-resolved colour).
- D65 above 780 nm is extended from the CIE daylight basis functions; it agrees with the
  official CIE 1 nm table to 2.8e-5 ([validation.md](validation.md)).
- The sRGB swatch is approximate, and only indicative for the 10° observer.
