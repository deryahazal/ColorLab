"""Single-file HTML report of one analysis.

The report is written in the register of the methods and results sections of a paper:
what was measured, how colour was computed (with the standards it follows), what came
out, which data were set aside and why, and what is needed to repeat the calculation.
Every number in it is taken from the same tables that are exported as CSV, so the report
never states a value that the exported files do not contain.

The file is self-contained: styles are inline and figures are embedded as SVG data, so it
opens offline and can be archived or sent as one attachment. Figures need matplotlib
(the ``figures`` extra); without it the report is still written and says so.
"""

from __future__ import annotations

import base64
import html
import json
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd

from . import __version__
from .analysis import (LOW_EYE_SENSITIVITY, cycle_variation_summary, experiment_axis,
                       hysteresis_summary, percent_of_peak, same_transmittance_pairs,
                       single_wavelength_summary, switching_summary, uncertainty_summary)
from .core import ILLUMINANT_SOURCES, OBSERVER_10, Settings
from .importer import UNREPORTED, Series

REFERENCES = {
    "cie15": "CIE (2018). <i>CIE 015:2018 Colorimetry</i>, 4th ed. Vienna: CIE. "
             '<a href="https://doi.org/10.25039/TR.015.2018">doi:10.25039/TR.015.2018</a>',
    "iso11664-3": "ISO/CIE 11664-3:2019. <i>Colorimetry - Part 3: CIE tristimulus values.</i> "
                  '<a href="https://doi.org/10.25039/DS11664-3.2019">'
                  "doi:10.25039/DS11664-3.2019</a>",
    "iso11664-4": "ISO/CIE 11664-4:2019. <i>Colorimetry - Part 4: CIE 1976 L*a*b* colour "
                  'space.</i> <a href="https://doi.org/10.25039/DS11664-4.2019">'
                  "doi:10.25039/DS11664-4.2019</a>",
    "iso11664-6": "ISO/CIE 11664-6:2022. <i>Colorimetry - Part 6: CIEDE2000 colour-difference "
                  "formula.</i> Vienna: CIE; Geneva: ISO.",
    "luo2001": "Luo, M. R., Cui, G. and Rigg, B. (2001). The development of the CIE 2000 "
               "colour-difference formula: CIEDE2000. <i>Color Research &amp; Application</i>, "
               '26(5), 340-350. <a href="https://doi.org/10.1002/col.1049">doi:10.1002/col.1049</a>',
    "sharma2005": "Sharma, G., Wu, W. and Dalal, E. N. (2005). The CIEDE2000 color-difference "
                  "formula: implementation notes, supplementary test data, and mathematical "
                  "observations. <i>Color Research &amp; Application</i>, 30(1), 21-30. "
                  '<a href="https://doi.org/10.1002/col.20070">doi:10.1002/col.20070</a>',
    "iso9050": "ISO 9050:2003. <i>Glass in building - Determination of light transmittance, "
               "solar direct transmittance, total solar energy transmittance, ultraviolet "
               "transmittance and related glazing factors.</i> Geneva: ISO.",
    "colour": "Mansencal, T., Mauderer, M., Parsons, M. et al. <i>Colour</i> (colour-science), "
              "version {version}. "
              '<a href="https://doi.org/10.5281/zenodo.605791">doi:10.5281/zenodo.605791</a>',
    "vim": "JCGM 200:2012. <i>International vocabulary of metrology - Basic and general "
           "concepts and associated terms (VIM)</i>, 3rd ed. Sèvres: BIPM. "
           '<a href="https://www.bipm.org/documents/20126/2071204/JCGM_200_2012.pdf">'
           "JCGM_200_2012.pdf</a>",
    "jcgm101": "JCGM 101:2008. <i>Evaluation of measurement data - Supplement 1 to the "
               "\"Guide to the expression of uncertainty in measurement\" - Propagation of "
               "distributions using a Monte Carlo method.</i> Sèvres: BIPM. "
               '<a href="https://doi.org/10.59161/JCGM101-2008">doi:10.59161/JCGM101-2008</a>',
    "cie198sp2": "CIE (2018). <i>CIE 198-SP2:2018 Determination of measurement uncertainties in "
                 "photometry - Supplement 2: Spectral measurements and derivative "
                 "quantities.</i> Vienna: CIE. "
                 '<a href="https://doi.org/10.25039/TR.198SP2.2018">'
                 "doi:10.25039/TR.198SP2.2018</a>",
    "hassab2018": "Hassab, S., Shen, D. E., Österholm, A. M. et al. (2018). A new standard "
                  "method to calculate electrochromic switching time. "
                  "<i>Solar Energy Materials and Solar Cells</i>, 185, 54-60. "
                  '<a href="https://doi.org/10.1016/j.solmat.2018.04.031">'
                  "doi:10.1016/j.solmat.2018.04.031</a>",
}

CSS = """
@page { size: A4; margin: 20mm 18mm; }
:root { color-scheme: light; }
body { font-family: "Charter", "Georgia", "Times New Roman", serif; font-size: 11pt;
       line-height: 1.5; color: #111; background: #fff; margin: 0; }
main { max-width: 46em; margin: 0 auto; padding: 2.5em 1.5em 4em; }
h1 { font-size: 1.6em; line-height: 1.25; margin: 0 0 0.3em; font-weight: 600; }
h2 { font-size: 1.2em; margin: 2em 0 0.6em; font-weight: 600; }
h3 { font-size: 1.02em; margin: 1.5em 0 0.4em; font-weight: 600; font-style: italic; }
p { margin: 0 0 0.8em; text-align: justify; hyphens: auto; }
.meta { color: #444; font-size: 0.92em; margin-bottom: 1.6em; }
.abstract { border-top: 1px solid #111; border-bottom: 1px solid #111; padding: 0.8em 0;
            margin: 1.2em 0 1.8em; }
.abstract p { margin: 0; }
.abstract strong { font-variant: small-caps; letter-spacing: 0.04em; }
table { border-collapse: collapse; width: 100%; margin: 0.4em 0 1.4em; font-size: 0.86em;
        font-variant-numeric: tabular-nums; }
caption { caption-side: top; text-align: left; font-size: 0.95em; padding-bottom: 0.4em; }
thead th { border-top: 1.5px solid #111; border-bottom: 0.75px solid #111; }
tbody tr:last-child td { border-bottom: 1.5px solid #111; }
th, td { padding: 0.25em 0.5em; text-align: right; vertical-align: top; }
th:first-child, td:first-child, td.text, th.text { text-align: left; }
td.text { white-space: normal; }
.swatch { display: inline-block; width: 1.4em; height: 0.9em; border: 0.5px solid #333;
          vertical-align: middle; }
figure { margin: 1.2em 0 1.6em; break-inside: avoid; }
figure img { display: block; max-width: 100%; height: auto; margin: 0 auto; }
figcaption { font-size: 0.92em; margin-top: 0.5em; }
.label { font-weight: 600; }
.note { font-size: 0.92em; color: #333; }
code, pre { font-family: "Consolas", "SFMono-Regular", monospace; font-size: 0.85em; }
pre { white-space: pre-wrap; word-break: break-all; background: #f6f6f4; padding: 0.8em;
      border: 0.5px solid #ccc; }
dl.settings { display: grid; grid-template-columns: max-content 1fr; gap: 0.2em 1.2em;
              font-size: 0.9em; margin: 0.4em 0 1.2em; }
dl.settings dt { font-weight: 600; }
dl.settings dd { margin: 0; overflow-wrap: anywhere; }
ol.refs { padding-left: 1.6em; font-size: 0.9em; }
ol.refs li { margin-bottom: 0.4em; }
a { color: #1a4f8a; }
@media print { main { padding: 0; max-width: none; } a { color: inherit; text-decoration: none; }
               details { display: none; } h2 { break-after: avoid; } }
"""


def _e(value) -> str:
    """Escape anything that comes from the input file before it is placed in the page."""
    return html.escape("" if value is None else str(value), quote=True)


def _isnan(value) -> bool:
    return value is None or (isinstance(value, (float, np.floating)) and np.isnan(value))


def _num(value, digits: int = 2) -> str:
    return "-" if _isnan(value) else f"{value:.{digits}f}"


def _signed(value, digits: int = 2) -> str:
    """Signed number with a true minus sign, for differences."""
    return "-" if _isnan(value) else f"{value:+.{digits}f}".replace("-", "−")


def _minus(text: str) -> str:
    return text.replace("-", "−")


def _g(value) -> str:
    return "" if _isnan(value) else _minus(f"{value:g}")


def _axis(results: pd.DataFrame) -> str | None:
    """The independent variable of the series: potential, time, or none."""
    return experiment_axis(results)


def _table(headers: list[str], rows: list[list[str]], caption: str,
           text_columns: tuple[int, ...] = (0,)) -> str:
    """A three-rule table. Cells are already escaped/formatted HTML."""
    text = ' class="text"'
    head = "".join(f'<th{text if i in text_columns else ""} scope="col">{h}</th>'
                   for i, h in enumerate(headers))
    body = "".join("<tr>" + "".join(
        f'<td{text if i in text_columns else ""}>{c}</td>' for i, c in enumerate(r))
        + "</tr>" for r in rows)
    return (f"<table><caption>{caption}</caption><thead><tr>{head}</tr></thead>"
            f"<tbody>{body}</tbody></table>")


def _figures(series: Series, results: pd.DataFrame, settings: Settings,
             pairs: pd.DataFrame | None,
             contrast: pd.DataFrame | None = None,
             uncertainty: pd.DataFrame | None = None, progress: pd.DataFrame | None = None,
             fraction: float = 0.9) -> dict[str, str] | None:
    """{name: data URI} for every applicable figure, or None without matplotlib."""
    try:
        from .figures import build_all, render
        figures = build_all(series, results, settings, pairs, contrast, uncertainty, progress,
                            fraction)
    except ImportError:
        return None
    return {name: "data:image/svg+xml;base64," + base64.b64encode(render(fig, "svg")).decode("ascii")
            for name, fig in figures.items()}


class _Counter:
    """Numbers tables and figures in the order they are placed in the text."""

    def __init__(self) -> None:
        self.table = 0
        self.figure = 0

    def next_table(self) -> int:
        self.table += 1
        return self.table

    def next_figure(self) -> int:
        self.figure += 1
        return self.figure


def _figure(uri: str, number: int, caption: str, alt: str) -> str:
    return (f'<figure><img src="{uri}" alt="{_e(alt)}">'
            f'<figcaption><span class="label">Figure {number}.</span> {caption}</figcaption></figure>')


def _observer_name(settings: Settings) -> str:
    return ("CIE 1964 10° supplementary standard colorimetric observer"
            if settings.observer == OBSERVER_10 else "CIE 1931 2° standard colorimetric observer")


def _quantity_sentence(series: Series) -> str:
    if series.quantity == "absorbance":
        return ("The input contained decadic absorbance <i>A</i>, which was converted to "
                "transmittance by <i>T</i> = 10<sup>−<i>A</i></sup>; no other correction "
                "(for reflection or scattering losses) was applied.")
    return "The input contained transmittance spectra, used as supplied."


def _unique(states: pd.DataFrame, column: str) -> list[str]:
    values = [v for v in states[column].dropna().astype(str).unique() if v and v != UNREPORTED]
    return values


def _data_section(series: Series, results: pd.DataFrame, record: dict) -> str:
    states = series.states
    n_total, n_ok = len(results), int((results["status"] == "ok").sum())
    axis = _axis(results)
    parts = []
    file_name = record["input"].get("file")
    digest = record["input"].get("sha256")
    source = (f"The analysed file was <code>{_e(file_name)}</code>"
              + (f" (SHA-256 <code>{_e(digest[:16])}…</code>, full value in Section 5)"
                 if digest else "") + ". ") if file_name else ""
    sentence = (f"{source}It describes {n_total} spectral state{'s' if n_total != 1 else ''}, "
                f"of which {n_ok} {'were' if n_ok != 1 else 'was'} suitable for colour "
                "computation.")
    if axis == "potential_V":
        sentence += (f" The applied potential ranged from {_g(results['potential_V'].min())} to "
                     f"{_g(results['potential_V'].max())} V")
        references = _unique(states, "potential_reference")
        sentence += (f" (vs. {_e(', '.join(references))})." if references else
                     "; the reference electrode was not reported.")
    elif axis == "time_s":
        sentence += (f" The states span {_g(results['time_s'].min())} to "
                     f"{_g(results['time_s'].max())} s.")
    parts.append(f"<p>{sentence}</p>")

    branches = set(results["branch"]) - {UNREPORTED}
    cycles = _unique(states, "cycle")
    if branches:
        inferred = (record["input"].get("import_options") or {}).get("infer_branches")
        parts.append("<p>Scan direction was "
                     + ("derived from the order of the applied potentials" if inferred
                        else "declared in the file")
                     + f"; the series contains {_e(' and '.join(sorted(branches)))} branches"
                     + (f" over {len(cycles)} cycle{'s' if len(cycles) != 1 else ''}" if cycles
                        else "") + ".</p>")

    optical = _unique(states, "optical_reference")
    geometry = _unique(states, "geometry")
    detail = []
    if optical:
        detail.append(f"optical reference (100 % line): {_e(', '.join(optical))}")
    if geometry:
        detail.append(f"measurement geometry: {_e(', '.join(geometry))}")
    text = _quantity_sentence(series)
    if detail:
        text += " Reported " + "; ".join(detail) + "."
    else:
        text += " Neither the optical reference nor the measurement geometry was reported."
    parts.append(f"<p>{text}</p>")
    return "".join(parts)


def _method_section(settings: Settings, repeat_text: str = "") -> str:
    p = settings.profile
    observer = _observer_name(settings)
    tau = ("With CIE standard illuminant D65 and the 2° observer, whose <i>ȳ</i>(λ) equals the "
           "photopic luminous efficiency <i>V</i>(λ), <i>Y</i>/100 is the luminous transmittance "
           "<i>τ</i><sub>v</sub> defined in ISO 9050 [7], here evaluated on the computation grid."
           if settings.is_tau_v else
           f"Because the calculation uses illuminant {_e(settings.illuminant)} and the "
           f"{_e(settings.observer_label)} observer, <i>Y</i>/100 is an illuminant-weighted "
           "luminous transmittance and not the <i>τ</i><sub>v</sub> of ISO 9050 [7], which "
           "requires D65 and the 2° observer.")
    return f"""
<p>Tristimulus values were computed by weighted-ordinate summation on a uniform grid from
{p.start:g} to {p.end:g} nm in steps of {p.step:g} nm, following CIE 015:2018 [1] and
ISO/CIE 11664-3:2019 [2]:</p>
<p style="text-align:center"><i>X</i> = <i>k</i> Σ <i>T</i>(λ) <i>S</i>(λ) <i>x̄</i>(λ) Δλ,
&nbsp; <i>k</i> = 100 / Σ <i>S</i>(λ) <i>ȳ</i>(λ) Δλ,</p>
<p>and likewise for <i>Y</i> and <i>Z</i>, where <i>T</i> is the spectral transmittance,
<i>S</i> the relative spectral power distribution of CIE standard illuminant
{_e(settings.illuminant)}, and <i>x̄</i>, <i>ȳ</i>, <i>z̄</i> the colour-matching functions of
the {observer}. The illuminant was taken from the following source:
{_e(ILLUMINANT_SOURCES[settings.illuminant])}. The colour-matching functions are tabulated at
1 nm, so every grid point is a tabulated value. Measured spectra were resampled onto the grid
by linear interpolation; a state was computed only if its measurement covered the whole grid
without any gap wider than one grid step, so interpolation never bridges more than
{p.step:g} nm. Linear interpolation is simpler than the higher-order methods (such as
Sprague interpolation) that are usually recommended for spectral data; because it never spans
more than one grid step here, the difference is small for smooth spectra. Values are not
extrapolated.</p>
<p>The reference white was the perfect transmitter (<i>T</i> = 1) under the same illuminant,
observer and grid, so that it has <i>Y</i> = 100. CIELAB coordinates <i>L</i>*, <i>a</i>*,
<i>b</i>* were obtained relative to this white [1, 3]. Colour differences from the reference
state are given as CIEDE2000, Δ<i>E</i><sub>00</sub>, with parametric factors
<i>k</i><sub>L</sub> = <i>k</i><sub>C</sub> = <i>k</i><sub>H</sub> = 1 [4-6], and as the
CIE 1976 difference Δ<i>E</i>*<sub>ab</sub>. CIEDE2000 was derived for small colour
differences; its reference conditions cover differences of up to 5 CIELAB units [4]. Larger
values, such as those between distant states of a film, still order the states but are not
proportional to the perceived difference. Only states that share the optical reference and
measurement geometry of the reference state were compared with it. Chromaticity coordinates
<i>x</i>, <i>y</i> were derived from <i>X</i>, <i>Y</i>, <i>Z</i>; the dominant wavelength and
excitation purity were found by intersecting the ray from the white point through each
chromaticity with the spectral locus. For purple colours the ray meets the purple line, and
the complementary wavelength <i>λ</i><sub>c</sub> is given instead, with a negative sign (the
convention of colour-science [8]). {tau}</p>
<p>Colour swatches are approximate sRGB renderings for the screen (Bradford adaptation to
D65); colours outside the sRGB gamut are clipped for display only. No reported value is
derived from the swatches. Calculations used ColorLab {_e(__version__)} with colour-science
[8] for the tabulated colorimetric data and the CIELAB and colour-difference formulae.</p>
{repeat_text}"""


def _repeat_method(tolerance_V: float) -> str:
    return (
        "<p>Cycle-to-cycle variation was estimated from repeated scans of the same film. "
        "States were treated as repeats when they shared sample, specimen, optical reference, "
        f"measurement geometry, scan branch and potential (within {1000 * tolerance_V:g} mV) "
        "but belonged to a different cycle or replicate scan. Within each such group "
        "Δ<i>E</i><sub>00</sub> was computed between every two states from different runs. "
        "Because the film may change between cycles, these differences combine the precision "
        "of the measurement with any drift of the film; they are therefore not a "
        "repeatability in the sense of the VIM [9], and comparisons against them are "
        "conservative. A forward/reverse difference is said to exceed the cycle-to-cycle "
        "variation when it is larger than the largest of these differences at the same "
        "potential on either branch. With few cycles this is a descriptive comparison, not a "
        "statistical test.</p>")


def _single_wavelength_method(summary: dict, given: bool) -> str:
    choice = ("chosen for this analysis" if given else
              "the point of the computation grid within 380-780 nm at which the transmittance "
              "of a state differed most from that of the reference state")
    return (
        "<p>For comparison with the way electrochromic switching is usually reported, the "
        "optical contrast was also evaluated at a single wavelength, "
        f"<i>λ</i> = {_g(summary['wavelength_nm'])} nm, {choice}. The transmittance at "
        "<i>λ</i> was taken from the measured spectrum, by linear interpolation between the two "
        "neighbouring points where <i>λ</i> itself was not measured. Its change from the "
        "reference state is given in percentage points, Δ<i>T</i>, and as the change in "
        "decadic absorbance, Δ<i>A</i> = −log<sub>10</sub>(<i>T</i>/<i>T</i><sub>ref</sub>). "
        "Two states were taken to have the same transmittance at <i>λ</i> when their values "
        f"differed by at most {_g(summary['same_T_percent'])} percentage point"
        f"{'s' if summary['same_T_percent'] != 1 else ''}; the colour difference between such "
        "states is what the single wavelength does not show. States were also compared in "
        "pairs by the size of their change from the reference, once by |Δ<i>T</i>| and once by "
        "Δ<i>E</i><sub>00</sub>; pairs whose |Δ<i>T</i>| differed by no more than the same "
        "threshold were left out of this comparison. The comparison is descriptive. "
        + _eye_sentence(summary, given) + "</p>")


def _eye_sentence(summary: dict, given: bool) -> str:
    text = ("At <i>λ</i> the sensitivity of the eye, the colour-matching function "
            "<span style=\"text-decoration:overline\"><i>y</i></span> of the observer relative "
            f"to its maximum, is {_e(percent_of_peak(summary['eye_sensitivity']))}.")
    if not given and summary["eye_sensitivity"] < LOW_EYE_SENSITIVITY:
        text += (" The eye is almost blind there, so the contrast at this wavelength says "
                 "little about the visible change; the absorption maximum of the film in the "
                 "visible would be a more representative choice.")
    return text


def _uncertainty_method(summary: dict, refs: dict[str, int]) -> str:
    parts = [(summary["noise_percent"], "{v} percentage points of random noise, independent at "
                                         "every measured wavelength"),
             (summary["offset_percent"], "an offset of {v} percentage points of the whole "
                                          "spectrum"),
             (summary["scale_percent"], "a relative scale error of {v} % of the whole spectrum"),
             (summary["wavelength_nm"], "a shift of {v} nm of the wavelength scale, common to "
                                         "all spectra of the series")]
    given = [t.format(v=_g(v)) for v, t in parts if v > 0]
    listing = given[0] if len(given) == 1 else "; ".join(given[:-1]) + "; and " + given[-1]
    return (
        "<p>The uncertainty of the measured transmittance was propagated to the colour "
        f"coordinates by a Monte Carlo method, following JCGM 101:2008 [{refs['jcgm101']}]. "
        "The standard "
        f"uncertainties stated for this analysis were {listing}; each was given a normal "
        "distribution. Offset and scale were drawn anew for every spectrum, as for drift "
        "between scans, while the wavelength shift was shared, as for the calibration of one "
        "instrument. Keeping these components apart matters because errors that are "
        "correlated across wavelengths do not average out in the colour sums "
        f"[{refs['cie198sp2']}]. In each of "
        f"{summary['trials']:,} trials (random seed {summary['seed']}) every spectrum was "
        "perturbed, resampled onto the grid and converted to colour exactly as above. Standard "
        "uncertainties are the standard deviations of the trial values; for "
        "Δ<i>E</i><sub>00</sub> from the reference the probabilistically symmetric 95 % "
        "coverage interval is given, because a colour difference cannot be negative and its "
        "distribution is skewed when it is small. To show which differences the measurement "
        "can resolve, two measurements of the same state were also simulated in every trial; "
        "the 95th percentile of Δ<i>E</i><sub>00</sub> between them is the difference that the "
        "stated uncertainty alone produces. Only the stated components are included: "
        "positioning of the sample, non-uniformity of the film and the uncertainty of the "
        "stated values themselves are not.</p>")


def _switching_method(summary: dict, settings: Settings, refs: dict[str, int]) -> str:
    pct = _g(100 * summary["fraction"])
    tau = "<i>τ</i><sub>v</sub>" if settings.is_tau_v else "<i>Y</i>/100"
    wl = ("" if _isnan(summary["wavelength_nm"]) else
          f"the transmittance at {_g(summary['wavelength_nm'])} nm (the single wavelength "
          "above), ")
    return (
        "<p>Switching times were evaluated for every potential step. A step is a run of "
        "consecutive states at one potential, within one film, replicate and cycle, that "
        "follows a state at another potential; time was counted from the first state of the "
        "step, which is taken to be recorded at the moment of switching. The full change of a "
        "step runs from the last state before it to its last state, so the times are relative "
        "to how long the potential was held. Because no standard fixes the threshold, the "
        f"wavelength or these end points [{refs['hassab2018']}], all three are stated here. "
        f"The time to reach {pct} % of the full change (<i>t</i><sub>{pct}</sub>) was "
        f"determined, by linear interpolation between states, for {wl}for {tau} and for the "
        "colour. Progress in colour was taken as 1 − Δ<i>E</i><sub>00</sub>(state, end) / "
        "Δ<i>E</i><sub>00</sub>(start, end), so it reaches the threshold when the remaining "
        f"colour difference has fallen to {_g(100 - 100 * summary['fraction'])} % of the "
        "difference across the step. In addition, the colour was taken to have settled when "
        "it stayed within Δ<i>E</i><sub>00</sub> = "
        f"{_g(summary['settled_dE00'])} of the end state. Steps in which {tau} falls are "
        "called colouring, those in which it rises bleaching.</p>")


def _summary(results: pd.DataFrame, settings: Settings, pairs: pd.DataFrame | None,
             series: Series, contrast_summary: dict | None = None,
             u_summary: dict | None = None, switch_summary: dict | None = None) -> str:
    ok = results[results["status"] == "ok"]
    n_total, n_ok = len(results), len(ok)
    if not n_ok:
        return (f"<p><strong>Summary.</strong> None of the {n_total} states yielded a colour; "
                "the reasons are listed in Section 4.</p>")
    reference = ok.loc[ok["state_id"] == ok["reference_state"]].iloc[0]
    text = (f"<p><strong>Summary.</strong> Colour coordinates were computed for {n_ok} of "
            f"{n_total} states under illuminant {_e(settings.illuminant)} with the "
            f"{_e(settings.observer_label)} observer ({settings.profile.start:g}-"
            f"{settings.profile.end:g} nm, {settings.profile.step:g} nm). ")
    text += (f"The reference state {_e(reference['state_id'])} has <i>L</i>* = "
             f"{_num(reference['L*'])}, <i>a</i>* = {_minus(_num(reference['a*']))}, "
             f"<i>b</i>* = {_minus(_num(reference['b*']))}. ")
    others = ok[(ok["state_id"] != reference["state_id"]) & ok["dE00"].notna()]
    if len(others):
        far = others.loc[others["dE00"].idxmax()]
        text += (f"The largest difference from it is Δ<i>E</i><sub>00</sub> = "
                 f"{_num(far['dE00'])} (state {_e(far['state_id'])}"
                 + (f", {_g(far['potential_V'])} V" if not _isnan(far["potential_V"]) else "")
                 + "). ")
    lum = "<i>τ</i><sub>v</sub>" if settings.is_tau_v else "the luminous transmittance <i>Y</i>/100"
    text += (f"Across the series {lum} ranges from {_num(100 * ok['luminous_T'].min(), 1)} % "
             f"to {_num(100 * ok['luminous_T'].max(), 1)} %. ")
    summary = hysteresis_summary(pairs) if pairs is not None else None
    if summary:
        text += (f"At equal potential, forward and reverse scans differ by up to "
                 f"Δ<i>E</i><sub>00</sub> = {_num(summary['max_dE00'])} at "
                 f"{_g(summary['at_potential_V'])} V (cycle {_e(summary['cycle'])}), with a mean "
                 f"of {_num(summary['mean_dE00'])} over {summary['pairs']} matched potentials. ")
        if summary["judged"]:
            text += (f"In {summary['exceeding']} of these {summary['judged']} pairs the "
                     "difference exceeds the largest difference between repeated scans at the "
                     "same potential. ")
    if contrast_summary and contrast_summary["same_T_pairs"]:
        text += (f"States with the same transmittance at {_g(contrast_summary['wavelength_nm'])} "
                 f"nm (within {_g(contrast_summary['same_T_percent'])} percentage point"
                 f"{'s' if contrast_summary['same_T_percent'] != 1 else ''}) differ in colour by "
                 f"up to Δ<i>E</i><sub>00</sub> = {_num(contrast_summary['same_T_max_dE00'])}. ")
    if u_summary:
        text += ("From the stated measurement uncertainty alone, two measurements of the same "
                 "state would differ by up to Δ<i>E</i><sub>00</sub> = "
                 f"{_num(u_summary['same_state_dE00_95_max'])} (95th percentile)")
        if "pairs_judged" in u_summary:
            text += "; " + within_phrase(u_summary["pairs_within"], u_summary["pairs_judged"],
                                          "forward/reverse differences")
        text += ". "
    if switch_summary:
        pct = _g(100 * switch_summary["fraction"])
        for direction in ("colouring", "bleaching"):
            d = switch_summary.get(direction)
            if d:
                text += (f"After a {direction} step, the colour reached {pct} % of its change "
                         f"in {_num(d['t_dE00_s'], 1)} s"
                         + (f", the transmittance at {_g(switch_summary['wavelength_nm'])} nm "
                            f"in {_num(d['t_T_s'], 1)} s" if not _isnan(d["t_T_s"]) else "")
                         + f" (median of {d['steps']}). ")
    errors = n_total - n_ok
    warnings = sum(1 for i in series.issues if i.level == "warning")
    if errors or warnings:
        text += ("Section 4 lists "
                 + " and ".join(x for x in (f"{errors} excluded state{'s' if errors != 1 else ''}"
                                            if errors else "",
                                            f"{warnings} warning{'s' if warnings != 1 else ''}"
                                            if warnings else "") if x) + ".")
    return text.strip() + "</p>"


def _coordinates_table(results: pd.DataFrame, settings: Settings, number: int) -> str:
    axis = _axis(results)
    has_branch = (results["branch"] != UNREPORTED).any()
    tau = "<i>τ</i><sub>v</sub> (%)" if settings.is_tau_v else "<i>Y</i> (%)"
    headers = ["No.", "State"]
    columns = (["time_s", "potential_V"] if axis == "time_s" and results["potential_V"].notna().any()
               else [axis] if axis else [])
    headers += ["<i>E</i> (V)" if c == "potential_V" else "<i>t</i> (s)" for c in columns]
    if has_branch:
        headers.append("Branch")
    headers += ["", "<i>L</i>*", "<i>a</i>*", "<i>b</i>*", "<i>x</i>", "<i>y</i>", tau,
                "Δ<i>E</i><sub>00</sub>"]
    rows = []
    for _, r in results.iterrows():
        row = [_g(r["sequence"]), _e(r["state_id"])]
        row += [_g(r[c]) for c in columns]
        if has_branch:
            row.append("" if r["branch"] == UNREPORTED else _e(r["branch"]))
        if r["status"] == "ok":
            gamut = " title=\"outside sRGB; swatch clipped\"" if r["out_of_srgb_gamut"] else ""
            swatch = (f'<span class="swatch" style="background:{_e(r["srgb_hex"])}"{gamut}>'
                      "</span>" + ("*" if r["out_of_srgb_gamut"] else ""))
            row += [swatch, _num(r["L*"]), _minus(_num(r["a*"])), _minus(_num(r["b*"])),
                    _num(r["x"], 4), _num(r["y"], 4), _num(100 * r["luminous_T"], 1),
                    _num(r["dE00"])]
        else:
            row += ["", "not computed", "", "", "", "", "", ""]
        rows.append(row)
    text_cols = tuple(i for i, h in enumerate(headers) if h in ("State", "Branch"))
    note =("Colour coordinates of all states in measurement order. Δ<i>E</i><sub>00</sub> is "
            f"relative to the reference state {_e(results['reference_state'].iloc[0])}.")
    if results["out_of_srgb_gamut"].any():
        note += " *Swatch clipped to the sRGB gamut; the tabulated values are not affected."
    return _table(headers, rows, f'<span class="label">Table {number}.</span> {note}',
                  text_columns=(1, *text_cols))


def _hysteresis_part(pairs: pd.DataFrame, settings: Settings, counter: _Counter,
                     figure_uri: str | None, tolerance_V: float,
                     with_uncertainty: int = 0, repeat_section: int = 2) -> str:
    """``with_uncertainty`` and ``repeat_section`` are the numbers of the subsections of
    Section 3 on measurement uncertainty (0 if absent) and cycle-to-cycle variation."""
    valid = pairs.dropna(subset=["dE00"])
    summary = hysteresis_summary(pairs)
    tau = "<i>τ</i><sub>v</sub>" if settings.is_tau_v else "<i>Y</i>"
    text = ("<p>Forward and reverse states were paired when they were measured at the same "
            f"potential, within {1000 * tolerance_V:g} mV, in the same cycle of the same film; no "
            "values were "
            "interpolated between "
            "potentials, so a turning point measured on one branch only has no partner. "
            "Differences are reverse minus forward. ")
    if summary:
        text += (f"Over {summary['pairs']} matched potentials the mean difference was "
                 f"Δ<i>E</i><sub>00</sub> = {_num(summary['mean_dE00'])}, and the largest, "
                 f"{_num(summary['max_dE00'])}, occurred at {_g(summary['at_potential_V'])} V "
                 f"(cycle {_e(summary['cycle'])}). ")
        if summary["judged"] == summary["pairs"]:
            text += (f"{summary['exceeding']} of the {summary['pairs']} differences exceed the "
                     "largest difference between repeated scans at the same potential "
                     f"(Section 3.{repeat_section}).")
        elif summary["judged"]:
            text += (f"Repeated scans exist at {summary['judged']} of these potentials; there "
                     f"{summary['exceeding']} of the {summary['judged']} differences exceed the "
                     "largest difference between repeats. At the other potentials the "
                     "cycle-to-cycle variation is unknown.")
        else:
            text += ("Whether such differences exceed the variation between repeated scans "
                     "cannot be judged from a single scan; at least two cycles of the same film "
                     "are required for that comparison.")
    text += "</p>"
    judged = summary is not None and summary["judged"] > 0
    rows = []
    for _, r in pairs.iterrows():
        row = [_e(r["cycle"]), _g(r["potential_V"]), _e(r["forward_state"]),
               _e(r["reverse_state"]), _num(r["dE00"]), _num(r["dEab"]), _signed(r["dL*"]),
               _signed(r["da*"]), _signed(r["db*"]), _signed(100 * r["d_luminous_T"], 1)]
        if judged:
            row += [_num(r["cycle_variation_dE00"]), _num(r["ratio_to_cycle_variation"], 1)]
        rows.append(row)
    headers = ["Cycle", "<i>E</i> (V)", "Forward", "Reverse", "Δ<i>E</i><sub>00</sub>",
               "Δ<i>E</i>*<sub>ab</sub>", "Δ<i>L</i>*", "Δ<i>a</i>*", "Δ<i>b</i>*",
               f"Δ{tau} (%)"]
    caption = "Forward and reverse states at equal potential (reverse minus forward)."
    if judged:
        headers += ["Between cycles", "Ratio"]
        caption += (" Between cycles: largest Δ<i>E</i><sub>00</sub> between repeated scans at this "
                    "potential, on either branch; Ratio: Δ<i>E</i><sub>00</sub> divided by it.")
    number = counter.next_table()
    table = _table(headers, rows, f'<span class="label">Table {number}.</span> {caption}',
                   text_columns=(0, 2, 3))
    notes = [r["note"] for _, r in pairs.iterrows() if r["note"]]
    if notes:
        table += "".join(f'<p class="note">Note: {_e(n)}</p>' for n in dict.fromkeys(notes))
    figure = ""
    if figure_uri and len(valid):
        figure = _figure(figure_uri, counter.next_figure(),
                         "Δ<i>E</i><sub>00</sub> between reverse and forward states measured at "
                         "the same potential, one line per cycle."
                         + (" The grey area reaches the largest Δ<i>E</i><sub>00</sub> between "
                            "repeated scans at each potential." if judged else "")
                         + (" The dotted line is the Δ<i>E</i><sub>00</sub> that two "
                            "measurements of one of the paired states reach from the measurement "
                            "uncertainty alone (95th percentile, Section 3."
                            f"{with_uncertainty})." if with_uncertainty else ""),
                         "Forward versus reverse colour difference against potential")
    return text + table + figure


def _repeat_part(repeat: pd.DataFrame, counter: _Counter) -> str:
    summary = cycle_variation_summary(repeat)
    if summary is None:
        return ""
    runs = (f"{summary['min_runs']}" if summary["min_runs"] == summary["max_runs"]
            else f"{summary['min_runs']} to {summary['max_runs']}")
    text = (f"<p>The film was measured in {runs} runs (cycles or replicates) at "
            f"{summary['groups']} combinations of potential and branch, giving "
            f"{summary['comparisons']} comparisons between repeats. Repeats differed by "
            f"Δ<i>E</i><sub>00</sub> = {_num(summary['median_dE00'])} (median of the group "
            f"means) and by at most {_num(summary['max_dE00'])}, at "
            f"{_g(summary['at_potential_V'])} V on the {_e(summary['branch'])} branch.")
    if summary["min_runs"] == 2:
        text += (" Where only two runs exist, each limit rests on a single difference per "
                 "branch and is correspondingly uncertain.")
    text += "</p>"
    rows = [[_e(r["branch"]), _g(r["potential_V"]), _g(r["runs"]), _num(r["max_dE00"]),
             _num(r["mean_dE00"]), _e(r["states"].replace(";", ", "))]
            for _, r in repeat.iterrows()]
    multi = repeat[["sample_id", "specimen_id"]].drop_duplicates()
    if len(multi) > 1:
        for row, (_, r) in zip(rows, repeat.iterrows()):
            row.insert(0, _e(" / ".join(v for v in (r["sample_id"], r["specimen_id"])
                                        if v != UNREPORTED)))
    number = counter.next_table()
    headers = ["Branch", "<i>E</i> (V)", "Runs", "Largest Δ<i>E</i><sub>00</sub>",
               "Mean Δ<i>E</i><sub>00</sub>", "States"]
    text_columns = (0, 5)
    if len(multi) > 1:
        headers.insert(0, "Film")
        text_columns = (0, 1, 6)
    table = _table(headers, rows,
                   f'<span class="label">Table {number}.</span> Colour differences between '
                   "repeated measurements of the same branch at the same potential.",
                   text_columns=text_columns)
    notes = [n for n in repeat["note"] if n]
    if notes:
        table += "".join(f'<p class="note">Note: {_e(n)}</p>' for n in dict.fromkeys(notes))
    return text + table


def _single_wavelength_part(contrast: pd.DataFrame, results: pd.DataFrame, summary: dict,
                            counter: _Counter, figure_uri: str | None) -> str:
    wl, same = _g(summary["wavelength_nm"]), _g(summary["same_T_percent"])
    points = f"percentage point{'s' if summary['same_T_percent'] != 1 else ''}"
    text = (f"<p>At {wl} nm the transmittance changed from that of the reference state by up "
            f"to |Δ<i>T</i>| = {_num(summary['max_abs_dT_percent'], 1)} percentage points (state "
            f"{_e(summary['max_dT_state'])}, Δ<i>E</i><sub>00</sub> = "
            f"{_num(summary['dE00_at_max_dT'])}), whereas the largest colour difference, "
            f"Δ<i>E</i><sub>00</sub> = {_num(summary['max_dE00'])} (state "
            f"{_e(summary['max_dE00_state'])}), came with Δ<i>T</i> = "
            f"{_minus(_signed(summary['dT_at_max_dE00'], 1))} percentage points. ")
    if summary["same_T_pairs"]:
        text += (f"{summary['same_T_pairs']} pair{'s' if summary['same_T_pairs'] != 1 else ''} "
                 f"of states had the same transmittance at {wl} nm within {same} {points}; their "
                 f"colours differed by up to Δ<i>E</i><sub>00</sub> = "
                 f"{_num(summary['same_T_max_dE00'])} (states {_e(summary['same_T_state_a'])} "
                 f"and {_e(summary['same_T_state_b'])}). ")
    else:
        text += f"No two states had the same transmittance at {wl} nm within {same} {points}. "
    if summary["order_pairs"]:
        text += (f"Of the {summary['order_pairs']} pairs of states whose |Δ<i>T</i>| differed by "
                 f"more than {same} {points}, {summary['ordered_differently']} were ordered "
                 "differently by |Δ<i>T</i>| and by Δ<i>E</i><sub>00</sub>.")
    text += "</p>"
    html_parts = [text]
    same_pairs = same_transmittance_pairs(contrast, results, summary["same_T_percent"])
    if len(same_pairs):
        shown = same_pairs.head(10)
        rows = [[_e(r["state_a"]), _num(r["T_a_percent"], 1), _e(r["state_b"]),
                 _num(r["T_b_percent"], 1), _num(r["dE00"])] for _, r in shown.iterrows()]
        more = (f" The {len(shown)} pairs with the largest colour difference of "
                f"{len(same_pairs)} are shown." if len(same_pairs) > len(shown) else "")
        number = counter.next_table()
        html_parts.append(_table(
            ["State", f"<i>T</i> at {wl} nm (%)", "State", f"<i>T</i> at {wl} nm (%)",
             "Δ<i>E</i><sub>00</sub>"], rows,
            f'<span class="label">Table {number}.</span> Pairs of states with the same '
            f"transmittance at {wl} nm (within {same} {points}) and the colour difference "
            f"between them.{more}", text_columns=(0, 2)))
    notes = [n for n in contrast["note"] if n]
    if notes:
        html_parts.append(f'<p class="note">Note: the transmittance at {wl} nm was '
                          f"interpolated or missing for {len(notes)} state"
                          f"{'s' if len(notes) != 1 else ''} (see "
                          "<code>single_wavelength.csv</code>).</p>")
    if figure_uri:
        html_parts.append(_figure(
            figure_uri, counter.next_figure(),
            f"Colour difference from the reference state against the transmittance change at "
            f"{wl} nm. If this wavelength described the colour change, the states would lie on "
            "one rising curve; states at the same Δ<i>T</i> but at different heights have the "
            "same contrast and a different colour. Reverse-scan segments are dashed.",
            "Colour difference against single-wavelength transmittance change"))
    return "".join(html_parts)


def _switching_part(table: pd.DataFrame, summary: dict, settings: Settings,
                    counter: _Counter, figure_uri: str | None) -> str:
    pct = _g(100 * summary["fraction"])
    tau = "<i>τ</i><sub>v</sub>" if settings.is_tau_v else "<i>Y</i>"
    has_T = not _isnan(summary["wavelength_nm"])
    parts = []
    for direction in ("colouring", "bleaching"):
        d = summary.get(direction)
        if not d:
            continue
        text = (f"For {direction} ({d['steps']} step{'s' if d['steps'] != 1 else ''}, "
                f"medians) <i>t</i><sub>{pct}</sub> was ")
        values = ([f"{_num(d['t_T_s'], 1)} s at {_g(summary['wavelength_nm'])} nm"]
                  if has_T else [])
        values += [f"{_num(d['t_luminous_s'], 1)} s by {tau}",
                   f"{_num(d['t_dE00_s'], 1)} s by colour"]
        text += ", ".join(values[:-1]) + " and " + values[-1]
        text += (f"; the colour stayed within Δ<i>E</i><sub>00</sub> = "
                 f"{_g(summary['settled_dE00'])} of the end state after "
                 f"{_num(d['t_settled_s'], 1)} s.")
        if "max_colour_lag_s" in d and d["max_colour_lag_s"] > 0:
            text += (f" In the slowest case the colour lagged {_num(d['max_colour_lag_s'], 1)} s "
                     "behind the single wavelength.")
        parts.append(text)
    html_parts = ["<p>" + " ".join(parts) + "</p>"]
    rows = [[_e(r["cycle"]), f"{_g(r['from_potential_V'])} → {_g(r['potential_V'])}",
             _e(r["direction"]), _g(r["t_start_s"]), _num(r["dE00_step"]),
             _signed(100 * r["d_luminous_T"], 1)]
            + ([_signed(r["dT_percent"], 1), _num(r["t_T_s"], 1)] if has_T else [])
            + [_num(r["t_luminous_s"], 1), _num(r["t_dE00_s"], 1), _num(r["t_settled_s"], 1),
               _num(r["dE00_last_interval"])] for _, r in table.iterrows()]
    sub = f"<sub>{pct}</sub>"
    headers = (["Cycle", "<i>E</i> (V)", "Direction", "Start (s)", "Δ<i>E</i><sub>00</sub>",
                f"Δ{tau} (%)"]
               + ([f"Δ<i>T</i><sub>{_g(summary['wavelength_nm'])}</sub> (%)",
                   f"<i>t</i>{sub}, <i>T</i> (s)"] if has_T else [])
               + [f"<i>t</i>{sub}, {tau} (s)", f"<i>t</i>{sub}, colour (s)", "Settled (s)",
                  "Last Δ<i>E</i><sub>00</sub>"])
    number = counter.next_table()
    html_parts.append(_table(
        headers, rows,
        f'<span class="label">Table {number}.</span> Potential steps and their switching times. '
        "Δ values run from the last state before the step to the last state of the step; "
        "Settled: time after which the colour stays within Δ<i>E</i><sub>00</sub> = "
        f"{_g(summary['settled_dE00'])} of the end state; Last Δ<i>E</i><sub>00</sub>: between "
        "the last two states of the step, a check that the end state was steady.",
        text_columns=(0, 1, 2)))
    notes = [n for n in table["note"] if n]
    if notes:
        html_parts.append("".join(f'<p class="note">Note: {_e(n)}</p>'
                                  for n in dict.fromkeys(notes)))
    if figure_uri:
        html_parts.append(_figure(
            figure_uri, counter.next_figure(),
            "Progress of every potential step towards its end state against the time since "
            "the step" + (f": transmittance at {_g(summary['wavelength_nm'])} nm, " if has_T
                          else ": ")
            + f"{tau} and colour. The dotted line marks {pct} %; where a curve crosses it is "
            "the switching time of that measure.",
            "Switching progress against time"))
    return "".join(html_parts)


def within_phrase(within: int, total: int, what: str) -> str:
    """How many of ``total`` items are within the same-state limit, in words."""
    if within == 0:
        return f"all {total} {what} are larger than that" if total > 1 else \
            f"the {what.rstrip('s')} is larger than that"
    if within == total:
        return f"all {total} {what} are within that" if total > 1 else \
            f"the {what.rstrip('s')} is within that"
    return f"{within} of {total} {what} are within that, the others larger"


def _uncertainty_part(table: pd.DataFrame, summary: dict, settings: Settings,
                      counter: _Counter) -> str:
    tau = "<i>τ</i><sub>v</sub>" if settings.is_tau_v else "<i>Y</i>/100"
    text = (f"<p>Over the {summary['states']} states the standard uncertainty of <i>L</i>* was "
            f"at most {_num(summary['max_u_L*'], 3)} and that of {tau} at most "
            f"{_num(100 * summary['max_u_luminous_T'], 2)} percentage points. ")
    if "max_u_dE00" in summary:
        text += (f"The colour difference from the reference had a standard uncertainty of at "
                 f"most {_num(summary['max_u_dE00'], 3)} (state "
                 f"{_e(summary['max_u_dE00_state'])}, Δ<i>E</i><sub>00</sub> = "
                 f"{_num(summary['max_u_dE00_value'])}). ")
    text += ("Two measurements of the same state would differ by up to Δ<i>E</i><sub>00</sub> = "
             f"{_num(summary['same_state_dE00_95_max'])} (95th percentile, state "
             f"{_e(summary['same_state_dE00_95_state'])}; median over the states "
             f"{_num(summary['same_state_dE00_95_median'])}). ")
    if "pairs_judged" in summary:
        text += (within_phrase(summary["pairs_within"], summary["pairs_judged"],
                                "forward/reverse differences").capitalize()
                 + " for their states; differences within it cannot be told apart from "
                 "measurement uncertainty. ")
    if "repeat_groups" in summary:
        text += (within_phrase(summary["repeat_within"], summary["repeat_groups"],
                                "groups of repeated scans").capitalize()
                 + " in their largest difference between repeats; where a group is within it, "
                 "the cycle-to-cycle variation is no larger than the measurement uncertainty. ")
    text = text.strip() + "</p>"
    rows = [[_e(r["state_id"]), _num(r["L*"]), _num(r["u_L*"], 3), _minus(_num(r["a*"])),
             _num(r["u_a*"], 3), _minus(_num(r["b*"])), _num(r["u_b*"], 3),
             _num(100 * r["luminous_T"], 2), _num(100 * r["u_luminous_T"], 3),
             _num(r["dE00"]),
             "-" if _isnan(r["dE00_low"]) else f"{_num(r['dE00_low'])} to {_num(r['dE00_high'])}",
             _num(r["same_state_dE00_95"])] for _, r in table.iterrows()]
    number = counter.next_table()
    tau_head = "<i>τ</i><sub>v</sub>" if settings.is_tau_v else "<i>Y</i>"
    return text + _table(
        ["State", "<i>L</i>*", "<i>u</i>", "<i>a</i>*", "<i>u</i>", "<i>b</i>*", "<i>u</i>",
         f"{tau_head} (%)", "<i>u</i> (%)", "Δ<i>E</i><sub>00</sub>", "95 % interval",
         "Same state, 95th percentile"], rows,
        f'<span class="label">Table {number}.</span> Colour coordinates with their standard '
        "uncertainties <i>u</i>, the colour difference from the reference state with its 95 % "
        "coverage interval, and the Δ<i>E</i><sub>00</sub> between two simulated measurements of "
        "the same state that is not exceeded in 95 % of the trials.")


def _profile_part(check: pd.DataFrame, settings: Settings, counter: _Counter) -> str:
    compared = check.dropna(subset=["dE00_full_vs_visible"])
    if compared.empty:
        return ("<p>No state was measured over 360-830 nm at 1 nm or finer, so the influence "
                "of the wavelength range could not be assessed.</p>")
    worst = compared.loc[compared["dE00_full_vs_visible"].idxmax()]
    text = (f"<p>For the {len(compared)} states measured over 360-830 nm at 1 nm or finer, "
            "colour was also computed on the full profile (360-830 nm, 1 nm) and on the "
            f"visible profile (380-780 nm, 5 nm) with illuminant {_e(settings.illuminant)} and "
            f"the {_e(settings.observer_label)} observer. The largest difference between the two "
            f"was Δ<i>E</i><sub>00</sub> = {_num(worst['dE00_full_vs_visible'], 4)} (state "
            f"{_e(worst['state_id'])}); the mean was "
            f"{_num(compared['dE00_full_vs_visible'].mean(), 4)}.</p>")
    if len(compared) > 12:
        return text
    rows = [[_e(r["state_id"]), _num(r["L*_full"], 3), _num(r["L*_visible"], 3),
             _num(r["dE00_full_vs_visible"], 4)] for _, r in compared.iterrows()]
    number = counter.next_table()
    return text + _table(["State", "<i>L</i>* (full)", "<i>L</i>* (visible)",
                          "Δ<i>E</i><sub>00</sub>"], rows,
                         f'<span class="label">Table {number}.</span> Colour on the full and '
                         "the visible profile.")


def _issues_section(series: Series, counter: _Counter) -> str:
    if not series.issues:
        return ("<p>The importer raised no data-quality issues: every state covered the "
                "computation grid, no duplicates or unit inconsistencies were found, and no row "
                "was discarded.</p>")
    errors = [i for i in series.issues if i.level == "error"]
    text = ("<p>The importer applies fixed rules to every file (coverage of the grid, gaps, "
            "units, duplicate wavelengths and states, measurement order). Errors exclude a state "
            "from colour computation; warnings leave it in but qualify its result. Line numbers "
            "refer to the input file, with the header as line 1. "
            f"{len(errors)} error{'s' if len(errors) != 1 else ''} and "
            f"{len(series.issues) - len(errors)} warning"
            f"{'s' if len(series.issues) - len(errors) != 1 else ''} were raised.</p>")

    def lines(rows: tuple[int, ...]) -> str:
        if not rows:
            return ""
        shown = ", ".join(str(r) for r in rows[:6])
        return shown + (f" … (+{len(rows) - 6})" if len(rows) > 6 else "")

    with_lines = any(i.rows for i in series.issues)
    rows = [[_e(i.level), _e(i.state_id or "-"), _e(i.code)]
            + ([lines(i.rows)] if with_lines else []) + [_e(i.message)] for i in series.issues]
    headers = ["Level", "State", "Rule"] + (["Lines"] if with_lines else []) + ["Description"]
    number = counter.next_table()
    return text + _table(headers, rows,
                         f'<span class="label">Table {number}.</span> Data-quality decisions.',
                         text_columns=(0, 1, 2, len(headers) - 1))


def _reproducibility_section(record: dict, settings: Settings) -> str:
    s = record["settings"]
    items = [
        ("Input file", f"<code>{_e(record['input'].get('file') or '-')}</code>"),
        ("SHA-256", f"<code>{_e(record['input'].get('sha256') or '-')}</code>"),
        ("Quantity", _e(record["input"].get("quantity"))),
        ("Import options", f"<code>{_e(json.dumps(record['input'].get('import_options')))}</code>"),
        ("Illuminant", _e(s["illuminant"])),
        ("Observer", _e(s["observer"])),
        ("Grid", f"{s['wavelength_start_nm']:g}-{s['wavelength_end_nm']:g} nm, "
                 f"{s['wavelength_step_nm']:g} nm"),
        ("Reference state", _e(record.get("reference_state"))),
        ("CIEDE2000 k<sub>L</sub>, k<sub>C</sub>, k<sub>H</sub>",
         _e(", ".join(str(k) for k in s["ciede2000_kL_kC_kH"]))),
        ("Software", f"ColorLab {_e(record['colorlab_version'])}, colour-science "
                     f"{_e(s['colour_science_version'])}, NumPy {_e(s['numpy_version'])}"),
    ]
    listing = "".join(f"<dt>{k}</dt><dd>{v}</dd>" for k, v in items)
    return (
        "<p>The calculation is fully determined by the input file and the settings below. The "
        "SHA-256 checksum identifies the exact file that was read; the input was not modified. "
        "The same information is stored in <code>settings.json</code>, and all tabulated values "
        "are exported with six decimals in <code>coordinates.csv</code>.</p>"
        f'<dl class="settings">{listing}</dl>'
        "<details><summary>settings.json</summary><pre>"
        f"{_e(json.dumps(record, indent=2, default=str))}</pre></details>"
    )


def _limitations(repeats: bool = False, uncertainty: bool = False) -> str:
    return (
        "<p>ColorLab is numerically verified: its CIEDE2000 implementation reproduces the 34 "
        "published test pairs of Sharma et al. [6], and its tristimulus values agree with an "
        "independent summation of the tabulated CIE data and with the official CIE 1 nm D65 "
        "table. It has not yet been compared with an independent transmission colorimeter on "
        "a real film, so the results above are computational and not experimentally validated. "
        "Colour differences describe differences between computed colours. "
        + ("Their cycle-to-cycle variation was estimated only from the repeated scans in "
           "this file. " if repeats else "")
        + ("The measurement uncertainty in Section 3 rests on the standard uncertainties "
           "stated for this analysis and is only as good as they are. " if uncertainty else
           "The uncertainty of the spectrophotometer itself (photometric accuracy, wavelength "
           "scale) is not included. " if repeats else
           "They do not include the uncertainty of the spectral measurement, which was not "
           "assessed here. ") +
        "CIEDE2000 values above about 5 lie outside the reference conditions of the formula "
        "[4]; they order states but do not measure how much larger a difference looks. "
        "The sRGB swatches are display aids and are not colour measurements.</p>")


def build_report(series: Series, settings: Settings, results: pd.DataFrame, *,
                 record: dict, pairs: pd.DataFrame | None = None,
                 check: pd.DataFrame | None = None, repeat: pd.DataFrame | None = None,
                 contrast: pd.DataFrame | None = None, same_T_percent: float = 1.0,
                 wavelength_given: bool = False, uncertainty: pd.DataFrame | None = None,
                 switching: pd.DataFrame | None = None, progress: pd.DataFrame | None = None,
                 switch_fraction: float = 0.9, settled_dE00: float = 1.0,
                 title: str | None = None, figures: bool = True,
                 generated: datetime | None = None, tolerance_V: float = 1e-3) -> str:
    """The report as an HTML string.

    ``record`` is :func:`colorlab.export.settings_record` for the same run; ``pairs``,
    ``check`` and ``repeat`` are the forward/reverse, profile and cycle-to-cycle tables when
    they were computed, and ``tolerance_V`` the potential tolerance they were built with.
    ``contrast`` is :func:`colorlab.analysis.single_wavelength` for the same results, with the
    threshold ``same_T_percent``; ``wavelength_given`` says whether its wavelength was chosen
    by the user rather than found automatically. ``uncertainty`` is
    :func:`colorlab.analysis.uncertainty` for the same results; the settings it was computed
    with must be in ``record["uncertainty"]``. ``switching`` and ``progress`` are
    :func:`colorlab.analysis.switching` and :func:`colorlab.analysis.switching_progress`,
    computed with ``switch_fraction`` and ``settled_dE00``. With
    ``figures=False`` (or without matplotlib) the figures are left out. ``generated`` fixes
    the time stamp, e.g. for reproducible output in tests.
    """
    generated = generated or datetime.now(timezone.utc)
    name = record["input"].get("file") or "spectral series"
    title = title or f"Colorimetric analysis of {name}"
    counter = _Counter()
    any_colour = bool((results["status"] == "ok").any())
    contrast_summary = (single_wavelength_summary(contrast, results, same_T_percent,
                                                  settings.observer)
                        if contrast is not None else None)
    has_pairs = pairs is not None and not pairs.empty
    has_repeats = repeat is not None and cycle_variation_summary(repeat) is not None
    u_summary = None
    if uncertainty is not None and not uncertainty.empty:
        if not record.get("uncertainty"):
            raise ValueError("record has no uncertainty settings; pass uncertainty= to "
                             "settings_record")
        u_summary = uncertainty_summary(uncertainty, record["uncertainty"],
                                        pairs if has_pairs else None,
                                        repeat if has_repeats else None)
    switch_summary = (switching_summary(switching, switch_fraction, settled_dE00)
                      if switching is not None else None)
    uris = (_figures(series, results, settings, pairs, contrast,
                     uncertainty if u_summary else None,
                     progress if switch_summary else None, switch_fraction)
            if figures and any_colour else None)
    cited = ["cie15", "iso11664-3", "iso11664-4", "iso11664-6", "luo2001", "sharma2005",
             "iso9050", "colour", "vim"] + (["jcgm101", "cie198sp2"] if u_summary else []) \
        + (["hassab2018"] if switch_summary else [])
    refs = {k: i + 1 for i, k in enumerate(cited)}

    results_html = ["<h3>3.1 Colour coordinates</h3>",
                    _coordinates_table(results, settings, counter.next_table())]
    axis = _axis(results)
    axis_word = {"potential_V": "potential", "time_s": "time"}.get(axis, "measurement order")
    if uris:
        results_html.append(_figure(
            uris["spectra"], counter.next_figure(),
            f"Measured transmittance spectra coloured by {axis_word}; reverse-scan spectra are "
            "dashed and states without a computed colour are faded.",
            "Transmittance spectra of all states"))
        results_html.append(_figure(
            uris["ab_path"], counter.next_figure(),
            "Trajectory of the states in the <i>a</i>*-<i>b</i>* plane in measurement order. "
            "Markers are filled with the approximate sRGB colour of each state, the open circle "
            "marks the reference state, and reverse-scan segments are dashed.",
            "Colour trajectory in the a*-b* plane"))
        results_html.append(_figure(
            uris["xy_path"], counter.next_figure(),
            f"The same trajectory in the CIE <i>x</i>, <i>y</i> chromaticity diagram; + marks "
            f"the white point of illuminant {_e(settings.illuminant)}.",
            "Colour trajectory in the CIE xy chromaticity diagram"))
        lum = "<i>τ</i><sub>v</sub>" if settings.is_tau_v else "luminous transmittance <i>Y</i>/100"
        results_html.append(_figure(
            uris["lightness"], counter.next_figure(),
            f"Lightness <i>L</i>* (top) and {lum} (bottom) against {axis_word}.",
            "Lightness and luminous transmittance"))
    elif figures and any_colour:
        results_html.append('<p class="note">Figures were not included because matplotlib is not '
                            'installed (<code>python -m pip install "colorlab[figures]"</code>).</p>')
    sub = 1
    # The uncertainty section comes right after the coordinates, so its number is known.
    u_sub = 2 if u_summary else 0
    if u_summary:
        sub += 1
        results_html.append(f"<h3>3.{sub} Measurement uncertainty</h3>")
        results_html.append(_uncertainty_part(uncertainty, u_summary, settings, counter))
    if has_repeats:
        sub += 1
        repeat_sub = sub
        results_html.append(f"<h3>3.{sub} Cycle-to-cycle variation</h3>")
        results_html.append(_repeat_part(repeat, counter))
    if has_pairs:
        sub += 1
        results_html.append(f"<h3>3.{sub} Forward and reverse scans</h3>")
        results_html.append(_hysteresis_part(pairs, settings, counter,
                                             uris.get("hysteresis") if uris else None,
                                             tolerance_V, u_sub,
                                             repeat_sub if has_repeats else 0))
    if switch_summary:
        sub += 1
        results_html.append(f"<h3>3.{sub} Switching time</h3>")
        results_html.append(_switching_part(switching, switch_summary, settings, counter,
                                            uris.get("switching") if uris else None))
    if contrast_summary:
        sub += 1
        results_html.append(f"<h3>3.{sub} Single wavelength and colour</h3>")
        results_html.append(_single_wavelength_part(
            contrast, results, contrast_summary, counter,
            uris.get("single_wavelength") if uris else None))
    if check is not None:
        sub += 1
        results_html.append(f"<h3>3.{sub} Influence of the wavelength range</h3>")
        results_html.append(_profile_part(check, settings, counter))

    references = "".join(f"<li>{REFERENCES[k].format(version=_e(record['settings']['colour_science_version']))}</li>"
                         for k in cited)
    stamp = generated.astimezone(timezone.utc).strftime("%Y-%m-%d %H:%M UTC")  # locale-free
    return f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<meta name="generator" content="ColorLab {_e(__version__)}">
<title>{_e(title)}</title>
<style>{CSS}</style>
</head>
<body>
<main>
<h1>{_e(title)}</h1>
<div class="meta">Report generated by ColorLab {_e(__version__)} on {stamp}.<br>
{_e(settings.label())}; reference state {_e(record.get('reference_state') or '-')}.</div>
<div class="abstract">{_summary(results, settings, pairs, series, contrast_summary, u_summary,
                                switch_summary)}</div>
<h2>1. Data</h2>
{_data_section(series, results, record)}
<h2>2. Colorimetric method</h2>
{_method_section(settings, (_repeat_method(tolerance_V) if has_repeats else '')
                 + (_single_wavelength_method(contrast_summary, wavelength_given)
                    if contrast_summary else '')
                 + (_switching_method(switch_summary, settings, refs) if switch_summary else '')
                 + (_uncertainty_method(u_summary, refs) if u_summary else ''))}
<h2>3. Results</h2>
{''.join(results_html)}
<h2>4. Data quality</h2>
{_issues_section(series, counter)}
<h2>5. Reproducibility</h2>
{_reproducibility_section(record, settings)}
<h2>6. Limitations</h2>
{_limitations(has_repeats, u_summary is not None)}
<h2>References</h2>
<ol class="refs">{references}</ol>
</main>
</body>
</html>
"""


def write_report(path: str | Path, series: Series, settings: Settings, results: pd.DataFrame,
                 **kwargs) -> Path:
    """Write :func:`build_report` to ``path`` (UTF-8) and return the path."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(build_report(series, settings, results, **kwargs), encoding="utf-8")
    return path
