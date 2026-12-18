# Changelog

The tool was developed intermittently over an extended period before its first
public release; the public history of this repository begins with the code
prepared for that release.

## Unreleased

Found by running the device spectra of Otaegui et al. (2025, doi:10.34810/DATA2132), recorded
as absorbance against the bleached device:

- When absolute transmittance above 1 is refused and no optical reference was given, the
  message now says that spectra measured against something other than air (such as the
  bleached film) need that optical reference. Before, it pointed only to the unit, and the
  bleached state of such data was left out.
- Single wavelength: the eye sensitivity at the wavelength (ȳ of the observer relative to its
  peak) is given in the command line output, the report and the app. When the automatic
  wavelength falls where the eye is almost blind (below 1 % of the peak), a note suggests
  giving the absorption maximum of the film in the visible. For the viologen device the
  automatic wavelength is 396 nm (395 nm on the grid), at 0.02 % of the peak, while its
  visible band is near 605 nm.
- The command line prints a note when the default reference is not the first state of the
  series because earlier states were not computed. Before, colour differences silently
  started from a later, already coloured state.

## 0.2.0 (2026-12-18)

- Switching time: for potential steps measured over time (`potential_V` and `time_s`), the
  time to reach 90 % of the full change (`--switch-fraction`) at the single wavelength, by
  luminous transmittance and by colour (1 - ΔE00 to the end / ΔE00 across the step), and
  the time after which the colour stays within ΔE00 = 1 of the end (`--settled-de`).
  `switching.csv` and `switching_progress.csv`, a new figure, a report section (with the
  reference to Hassab et al. 2018), the command line output and the app. New synthetic
  example `switching_steps.csv`. States of step experiments are no longer treated as
  repeats for the cycle-to-cycle variation, and figures plot them against time.
- Measurement uncertainty: standard uncertainties of the measured transmittance (noise
  `--u-noise`, offset `--u-offset`, scale `--u-scale`, wavelength scale `--u-wavelength`)
  are propagated to the colour by a Monte Carlo method (JCGM 101:2008; `--mc-trials`,
  `--mc-seed`). `uncertainty.csv` gives the standard uncertainty of L\*, a\*, b\* and the
  luminous transmittance of every state, the 95 % interval of ΔE00 from the reference, and
  the ΔE00 that two measurements of the same state reach in 95 % of the trials. The summary
  counts the forward/reverse differences and groups of repeated scans within that limit.
  Shown in the command line output, the app, the hysteresis figure (dotted line), the report
  (with references to JCGM 101:2008 and CIE 198-SP2:2018) and `settings.json`. Nothing is
  computed unless uncertainties are given.
- Single wavelength and colour: the transmittance at one wavelength (given with
  `--wavelength`, or where it changes most from the reference) for every state, its change
  in percentage points and in absorbance, next to ΔE00 (`single_wavelength.csv`). Pairs of
  states with the same transmittance there (within `--same-t`, default 1 %T) are listed with
  the colour difference between them, and pairs ordered differently by |ΔT| and by ΔE00
  are counted. Shown in the command line output, the app, a new figure and the report.
- Figures: with repeated cycles each potential is labelled once instead of once per cycle.
- Cycle-to-cycle variation from repeated scans: states of the same film, branch and
  potential from another cycle or replicate are compared with each other
  (`cycle_variation.csv`). Every forward/reverse pair is compared with the largest
  cycle-to-cycle difference at its potential (`cycle_variation_dE00`,
  `ratio_to_cycle_variation`, `exceeds_cycle_variation` in `hysteresis.csv`). Shown in the
  command line output, the app, the hysteresis figure (grey area) and the report. It is not
  called repeatability, because the film may change between cycles (VIM 2.20).
- Report and documentation: CIEDE2000 is described as a formula for small differences
  (reference conditions up to 5 CIELAB units, ISO/CIE 11664-6); larger values are flagged as
  an ordering, not a perceived magnitude. The README no longer says larger values mean
  proportionally larger visible changes.
- Report: linear interpolation is named as a simplification of the higher-order methods
  usually recommended; the complementary wavelength of purples is called λc and its negative
  sign is described as the colour-science convention; new references to ISO/CIE 11664-4,
  ISO/CIE 11664-6 and the VIM, and the colour-science DOI.
- Fix: the data contract said that missing spectral regions are shaded in the plots. They
  are not; the sentence now describes what happens.
- New example `hysteresis_scan_3cycles.csv`: three cycles with 0.2 %T noise.
- Fix: forward and reverse states are paired within one specimen and replicate. Before,
  a file with several specimens or replicates could pair a forward state of one with a
  reverse state of another when their cycle numbers matched.

## 0.1.3 (2026-12-01)

- README: a short Context section on the research that led to the tool.

## 0.1.2 (2026-12-01)

- Commands in the documentation, docstrings and install hints use `python` instead of the Windows `py` launcher,
  so they run unchanged on every platform.
- CITATION.cff lists only the concept DOI, which always resolves to the latest archived version.
- The changelog describes how the tool was developed before its first public release.

## 0.1.1 (2026-12-01)

- CITATION.cff with author, version and abstract, so the release can be cited.
- Figures and the README animation have no grey title text; potential labels are black.
- README in plain text throughout: no small print, hyphens instead of en dashes.
- Fix: a wide table without a header row is refused with a clear message. Before, its
  first spectral row was silently read as the column headers: the values at the first
  wavelength became potentials and that row was lost. Found with the viologen device
  data of Otaegui et al. (2025, doi:10.34810/DATA2132), whose files have no header row.

## 0.1.0 (2026-11-30)

First release.

- README animation of a cyclic scan (`docs/make_animation.py`, `docs/images/hysteresis_scan.gif`).
- Single-file HTML report (`--report`, *Prepare report* in the app): data, colorimetric
  method with references, colour coordinates, figures, forward/reverse comparison,
  profile check, data-quality decisions, settings and limitations, written in the style
  of a methods and results section. Self-contained (inline SVG figures), prints on A4.

- Shorter README with two example figures; options, outputs and instrument formats moved
  to `docs/usage.md`.

- Fix: data-quality issues now report the real line in the file. Comment and blank lines
  in long CSVs, and blank rows above the header of wide tables, no longer shift the numbers;
  for wide tables the line points into the original table.
- Fix: wide tables that start with blank lines (common in instrument exports) are read.
- Faster reading and computing of large series: CSVs go through pandas' C parser (with a
  csv-module fallback for ragged rows and quoted line breaks), the importer checks run on
  the whole table at once, and white points are cached. On a 600-state, 1 nm series reading
  is about 10 times and computing 20-40 times faster.
- `read_series` is split into one function per data-quality rule.

- CIE 1964 10° observer (`--observer 10`) and the full 360-830 nm / 1 nm profile
  (`--profile full`); D65 extended above 780 nm from the daylight basis functions,
  illuminant A from its formula.
- Profile check (`--profile-check`, `profile_check.csv`, a section in the app): ΔE00 between the
  full and the visible profile for every state measured densely enough.
- New example `hysteresis_scan_360-830nm_1nm.csv`.
- D65 checked against the official CIE 1 nm dataset (optional test, `COLORLAB_CIE_D65`):
  relative difference ≤ 2.8e-5, |ΔL*a*b*| ≤ 2.3e-5.
- Luminous transmittance is labelled τv only for D65 with the 2° observer.

- Forward/reverse pairing at equal potentials per cycle (`hysteresis.csv`, summary in the CLI
  and the app); no interpolation between potentials.
- Publication figures with matplotlib (`--figures svg,pdf,png`, zip download in the app):
  a*-b* and xy paths, spectra coloured by potential, L* and luminous transmittance, and
  forward/reverse ΔE00.
- The synthetic forward/reverse example now takes a different path back (an intermediate
  absorbing near 600 nm), so it shows a real colour hysteresis loop.

- xy chromaticity, dominant/complementary wavelength, excitation purity, luminous
  transmittance (τv under D65) and its change against the reference; CIE xy plot in the app.
- Wide instrument tables (`shared` and `pairs` layouts) from CSV or Excel, with axis values
  read from column headers (V, mV, s, min) and optional forward/reverse branch inference.
- `colorlab convert` writes the long data-contract CSV; import options are stored in
  settings.json.
- Separator detection (`,` `;` tab), decimal commas, UTF-8 / Windows-1254 decoding.

- Colorimetric core: transmittance → XYZ → CIELAB, CIEDE2000 and ΔE*ab; D65 and A,
  CIE 1931 2°, 380-780 nm / 5 nm.
- Long-format CSV importer with explicit units, absorbance (decadic) conversion and
  coverage / duplicate / sequence / reference checks.
- Pair comparison, CSV/JSON export with input hash and library versions.
- Command line (`colorlab analyze`, `colorlab examples`) and local Streamlit app.
- Synthetic examples: same-at-550 nm series, forward/reverse scan, truncated copy.
