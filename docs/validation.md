# Validation

Tolerances are engineering targets for the same spectrum, grid, white and observer.
They are not measurement uncertainties. All checks run with `python -m pytest`.

| Check | Target | Test |
|---|---|---|
| Neutral filters T = 0, 0.5, 1 under D65 and A | L\* = 0, 76.0693, 100; a\*, b\* ≈ 0; abs. error < 0.001 | `test_core.py::test_neutral_triple` |
| CIEDE2000, 34 published pairs (Sharma et al. 2005) | max abs. error ≤ 1e-4 (currently 5.0e-5) | `test_ciede2000_published_pairs` |
| Independent weighted sum from the tabulated CIE data, 12 curves, D65 and A | every Lab component within 0.01 | `test_against_independent_sum` |
| Same-at-550 nm counter-example | ΔE00 18.82 (D65), 22.64 (A); ΔE\*ab 22.20, 26.64; ±0.01 | `test_same_at_550_counterexample` |
| Luminous transmittance | equals Σ T·S·V / Σ S·V with V = ȳ; 0.5 for a 50 % neutral filter | `test_luminous_transmittance_is_the_V_weighted_mean` |
| τv on the 5 nm grid vs a 10 nm sum (as in ISO 9050) | difference < 0.001 percentage points for every example | `test_tau_v_on_5nm_and_10nm_grids` |
| Linear vs Sprague interpolation | 5 nm data interpolated to 1 nm both ways: ΔE00 < 0.02 for the 1 nm example (ColorLab itself never bridges more than one grid step) | `test_linear_and_sprague_interpolation_agree` |
| Dominant wavelength and purity | narrow bands at 470/520/580 nm within 2 nm; purples negative; agrees with colour-science within 0.5 nm (its output is rounded to the table) and purity within 1e-9 | `test_dominant_wavelength_*` |
| Wide tables, Excel, semicolon CSV | shared and pairs layouts give the same numbers as the long file; branches derived only on request; decimal comma, `;`, cp1254 | `test_layouts.py` |
| Forward/reverse pairing | potentials matched within 1 mV within one cycle of one specimen and replicate, never interpolated; turning points unpaired; identical paths give ΔE00 = 0; missing or incomparable states drop or flag only their pair | `test_hysteresis_figures.py`, `test_pairs_stay_within_one_specimen` |
| Cycle-to-cycle variation | identical cycles give ΔE00 = 0; 0.2 %T noise stays below 1; specimens, optical references and undeclared branches are never mixed; with noise only and no hysteresis, not every pair exceeds it | `test_cycle_variation.py` |
| Single wavelength and colour | same-at-550 nm series at 550 nm: ΔT = 0 for all, 36 same-T pairs, largest ΔE00 18.82 (first vs last); T read from the measured spectrum, interpolated only between neighbouring points and never outside the measured range; automatic wavelength equals a direct search; order disagreement equals a direct pair count; eye sensitivity is 1 at the peak of ȳ (555 nm for 2°, 557 nm for 10°), equals the tabulated ȳ ratio elsewhere and is 0 outside 360-830 nm; the note appears for an automatic wavelength at the edge of the visible and not for one that is given | `test_single_wavelength.py` |
| Switching time | single-wavelength t90 within 0.02 s of the analytic value for first-order growth of one absorber (10**(-A x), x = 1 - exp(-t/τ)); steps found only on a change of potential (not at a hold across a cycle boundary); interpolation of the crossing and of the settling time checked by hand; progress runs from 0 to 1; t50 < t90; series without steps give none | `test_switching.py` |
| Measurement uncertainty (Monte Carlo) | without perturbation the simulated spectra equal the resampled ones exactly (5 nm and 1 nm data); u(Y/100) agrees within 5 % with the exact value for an offset (u), a scale error (u × Y/100) and independent noise (u × √Σw², w = S ȳ / Σ S ȳ); independent noise gives under a quarter of the u(L\*) of an equal offset; a shared wavelength shift gives same_state_dE00_95 = 0; same seed, same numbers; another seed within 8 % | `test_uncertainty.py` |
| Figures | all seven render as SVG (editable text), PDF and PNG (~600 dpi at single-column width), also with missing states and time series | `test_all_figures_render`, `test_figures_for_time_series_and_missing_states` |
| 10° observer and full profile | neutral triple for every illuminant × observer × profile; visible profile equals colour-science `sd_to_XYZ` (Integration) within 1e-6 for 2° and 10°; full profile with illuminant A equals colour-science within 1e-6 | `test_profiles_observers.py` |
| D65 white points | computed white within 2e-4 of the CIE chromaticities (0.31271, 0.32902) for 2° and (0.31382, 0.33100) for 10°, on both profiles; illuminant A likewise | `test_d65_white_point_matches_cie`, `test_illuminant_a_white_point` |
| D65 above 780 nm | ±5 % change of the 781-830 nm extension moves L\*a\*b\* < 1e-4 | `test_d65_extension_above_780nm_does_not_matter` |
| D65 against the official CIE 1 nm table | relative difference < 1e-4 over 360-830 nm; L\*a\*b\* within 1e-4 on the full profile, 2° and 10° (optional test, see below) | `test_d65_matches_the_official_cie_1nm_table` |
| Full vs visible profile | smooth 1 nm film series: max ΔE00 between profiles < 0.01 (0.005 for 2°, 0.001 for 10° in the example) | `test_profile_check_on_a_1nm_series` |
| Coverage and corrupted data | truncated range, interior gap, wrong unit, duplicates, shared sequence | `test_importer.py` |
| Forward/reverse at the same potential | separate states, different colour | `test_forward_and_reverse_at_same_potential_stay_separate` |
| Reproducibility | identical outputs on re-run; input hash and results change when one value changes; input untouched | `test_export_and_app.py` |
| HTML report | same input gives the same report; every state and the quoted ΔE00 values match the tables; τv named only for D65 + 2°; no external resources; text from the file escaped | `test_report.py` |

## D65 against the official CIE dataset

The CIE publishes D65 at 1 nm over 300-830 nm (CIE standard illuminant D65,
doi:10.25039/CIE.DS.hjfjmt59, CC BY-SA 4.0). It is not bundled with ColorLab. With the CSV
downloaded, the optional test compares it with ColorLab's D65:

```
$env:COLORLAB_CIE_D65 = "C:\path\to\CIE_std_illum_D65.csv"
python -m pytest tests/test_profiles_observers.py -k official
```

Result on 26 November 2026 (colour-science 0.4.7):

| Range | Largest relative difference |
|---|---|
| 300-359 nm | 4.0e-6 |
| 360-379 nm | 8.4e-7 |
| 380-780 nm | 7.7e-6 (5 nm points identical) |
| 781-830 nm (extended from the daylight basis functions) | 2.8e-5 |

Over 29 test spectra on the full profile the largest colour difference was ΔE00 = 1.9e-5
(2°) and 1.7e-5 (10°); the D65 white points agree to six decimals
(x, y = 0.312727, 0.329023 for 2°; 0.313824, 0.330999 for 10°). The official 1 nm table is
therefore reproduced by linear interpolation of the 5 nm table, as ColorLab does.

## Not yet validated

- Comparison with an independent instrument (transmission colorimeter) on a real film.
- Real-world series from other groups and a usability test with researchers.

Until these exist, results are described as *numerically verified*, not as
experimentally validated.
