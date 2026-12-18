# Data contract (v0.1)

One CSV row is one measured **state** at one **wavelength**. A state keeps its identity
even when the potential repeats (forward and reverse scan) or the time axis restarts.

## Columns

| Column | Required | Meaning |
|---|---|---|
| `state_id` | yes | Unique name of the measured state. |
| `sequence` | yes | Measurement order, one number per state, not shared. States are shown in this order, never re-sorted by potential. |
| `wavelength_nm` | yes | Numeric wavelength. Rows may be in any order. |
| `transmittance` *or* `absorbance` | exactly one | The measured value. |
| `unit` | yes | `percent` or `fraction` for transmittance; `decadic` for absorbance (A = −log10(I/I0)). Never inferred. |
| `potential_V` / `time_s` | at least one | Experiment axis. With both, a change of `potential_V` over time is a potential step and gets a switching time ([usage.md](usage.md#switching-time)). |
| `potential_reference` | no | e.g. `Ag/AgCl`, or `cell voltage`. |
| `cycle`, `branch` | no | e.g. `1`, `forward` / `reverse`. Stored as `unreported` when absent. Forward and reverse states are paired within one cycle; several cycles of one film are used as repeats. |
| `optical_reference` | no | `air` = absolute. Anything else (`bare ITO`, `empty cell`, …) marks the result as relative. |
| `geometry` | no | e.g. `direct`, `total`. |
| `sample_id`, `specimen_id`, `replicate_id` | no | Identify samples and repeats. States of different specimens are never paired or compared as repeats; another `replicate_id` of the same specimen is a repeat. |

State-level columns must have one value per state; contradictions are errors.

## Rules

| Situation | Behaviour |
|---|---|
| Covers 380-780 nm, neighbouring points ≤ 5 nm apart | Linear interpolation onto the 5 nm grid; colour computed (default `visible` profile). |
| Covers 360-830 nm, neighbouring points ≤ 1 nm apart | Also usable with the `full` profile (360-830 nm, 1 nm). |
| Starts after 380 nm or ends before 780 nm | Spectrum still plotted (faded in the figures), colour **not** computed. |
| Gap > 5 nm inside the range | Colour not computed; the gap is reported. |
| Missing / unknown / mixed unit | State not computed. |
| Identical duplicate rows | Merged, warning. |
| Different values at the same wavelength | State not computed. |
| Non-numeric value | Row left out and reported (this may open a gap). |
| Absolute T < −0.01 or > 1.01 | State not computed (often a percent/fraction mix-up, or spectra measured against the bleached film with no optical reference given). Values are never clipped. |
| Relative T > 1 | Computed, with a warning to check the optical reference. |
| Two states share a `sequence` | Both not computed. |
| Different `optical_reference` or `geometry` from the reference state | No ΔE is produced. |

A state that is not computed stays in the series, so the colour path shows a break
instead of a line drawn across the missing state.

## Wide tables (instrument exports)

Wide tables are converted to the long format above before any rule is applied, so every
rule in the table still holds. States are the columns, in measurement order.

| Layout | Shape |
|---|---|
| `shared` | First row: a wavelength header (containing "wave", "nm" or "λ"; otherwise the first column) and one header per state. Below: one wavelength column and one value column per state. |
| `pairs` | First row: a state header above the first column of each (wavelength, value) pair. An optional second header row (e.g. `Wavelength (nm);%T`) is skipped. Each state may have its own wavelengths. |

- **Column headers carry the experiment axis**: `0.4`, `+0,4 V`, `400 mV`, `-0.2 V vs Ag/AgCl`,
  `30 s`, `1.5 min`. A header with several numbers and no unit (`c1 0.4`) is refused.
- **A header row is required.** Many instrument exports start directly with numbers. If the
  wavelength header of a `shared` table, or both cells of a `pairs` column pair, are plain
  numbers, the first row is data and the file is refused with the line number, instead of
  reading the first spectrum as potentials. Plain numbers as *state* headers (`0`, `0.2`) are
  still accepted.
- **The unit is always declared by the user** (`--unit percent|fraction|decadic`).
- **Branches** are derived from the order of potentials only with `--infer-branches`: the
  first sweep direction is `forward`, a turning point belongs to the sweep it ends, and a new
  cycle starts when the forward direction resumes. Otherwise they stay `unreported`.
- Data rows end at the first blank row, so footers with method notes are ignored.
- `--optical-reference`, `--geometry` and `--potential-reference` apply to every state.
- State ids are `w001`, `w002`, … in column order; the original header is kept in
  `column_header`.

## File formats

- Separators `,` `;` and tab are detected; with `;` or tab, a decimal comma (`49,42`) is read
  as a decimal point. In comma-separated files a decimal comma is only possible in quotes.
- Text is decoded as UTF-8 (with or without BOM), then Windows-1254, then Latin-1.
- Excel workbooks (`.xlsx`) need `openpyxl` (installed with the `app` or `excel` extra).
  `--sheet` selects a sheet by name or index.
