"""ColorLab local app: ``python -m streamlit run app/streamlit_app.py``."""

from __future__ import annotations

import io
import json
import zipfile
from dataclasses import asdict
from pathlib import Path

import numpy as np
import pandas as pd
import plotly.graph_objects as go
import streamlit as st

from colorlab.analysis import (LOW_EYE_SENSITIVITY, Uncertainty, compare, compute,
                               contrast_wavelength, cycle_variation, cycle_variation_summary,
                               experiment_axis, hysteresis_pairs, hysteresis_summary,
                               percent_of_peak, profile_check,
                               same_transmittance_pairs, single_wavelength,
                               single_wavelength_summary, switching, switching_progress,
                               switching_summary, uncertainty, uncertainty_summary)
from colorlab.core import ILLUMINANTS, OBSERVERS, PROFILES, Settings, spectral_locus, white_xy
from colorlab.export import settings_record
from colorlab.figures import FORMATS, build_all, render
from colorlab.importer import AXIS_COLUMNS, VALUE_COLUMNS, DataContractError, spectra_on
from colorlab.layouts import LAYOUTS, WideOptions, load_series, read_table, wide_to_long
from colorlab.report import build_report, within_phrase

EXAMPLES = Path(__file__).resolve().parent.parent / "examples"
LAYOUT_NAMES = {"long": "Long table", "shared": "Wide table, one wavelength column",
                "pairs": "Wide table, column pairs"}
PROFILE_NAMES = {"visible": "380-780 nm, 5 nm", "full": "360-830 nm, 1 nm"}
FONT = dict(family="Georgia, 'Times New Roman', serif", size=14, color="black")


def plain_table(frame: pd.DataFrame) -> None:
    """A table in plain black text (Markdown), for short tables."""
    def cell(value) -> str:
        if value is None or (isinstance(value, float) and np.isnan(value)):
            return ""
        return str(value).replace("*", r"\*").replace("|", "/")

    lines = ["| " + " | ".join(cell(c) for c in frame.columns) + " |",
             "|" + "|".join("---" for _ in frame.columns) + "|"]
    lines += ["| " + " | ".join(cell(v) for v in row) + " |" for row in frame.itertuples(index=False)]
    st.markdown("\n".join(lines))


def plot_style(fig: go.Figure, x_title: str, y_title: str, square: bool = False) -> go.Figure:
    fig.update_layout(template="simple_white", font=FONT, height=420, showlegend=False,
                      margin=dict(l=60, r=20, t=20, b=50), xaxis_title=x_title,
                      yaxis_title=y_title)
    if square:
        fig.update_yaxes(scaleanchor="x", scaleratio=1)
    return fig


st.set_page_config(page_title="ColorLab", layout="centered")
# hide the uploader's size hint, the only remaining small grey text
st.markdown("<style>[data-testid='stFileUploaderDropzoneInstructions']{display:none}</style>",
            unsafe_allow_html=True)
st.title("ColorLab")
st.markdown("Colour coordinates of electrochromic films from transmission spectra.")

# Data and settings
with st.sidebar:
    st.header("Data")
    upload = st.file_uploader("Data file (CSV or Excel)", type=["csv", "txt", "tsv", "xlsx", "xls"])
    examples = sorted(p.relative_to(EXAMPLES).as_posix() for p in EXAMPLES.rglob("*.csv"))
    example = st.selectbox("Example data", examples, disabled=upload is not None)
    name = upload.name if upload is not None else example
    raw = upload.getvalue() if upload is not None else (EXAMPLES / example).read_bytes()
    is_example = upload is None
    preset = ("pairs" if "pairs" in name else "shared") if name.startswith("wide/") else "long"
    layout = st.radio("Layout", LAYOUTS, index=LAYOUTS.index(preset), key=f"layout:{name}",
                      format_func=LAYOUT_NAMES.get)
    options = None
    if layout != "long":
        quantity = st.radio("Values", tuple(VALUE_COLUMNS), horizontal=True, key=f"q:{name}")
        unit = st.selectbox("Unit", ("Select", *VALUE_COLUMNS[quantity]),
                            index=1 if is_example else 0, key=f"u:{name}")
        axis = st.radio("Column headers", AXIS_COLUMNS, horizontal=True, key=f"ax:{name}",
                        format_func={"potential_V": "Potential", "time_s": "Time"}.get)
        infer = st.checkbox("Infer scan direction from potential order", value=is_example,
                            key=f"br:{name}", disabled=axis != "potential_V")
        optical_reference = st.text_input("Optical reference", "air" if is_example else "",
                                          key=f"or:{name}")
        geometry = st.text_input("Geometry", "direct" if is_example else "", key=f"g:{name}")
        if unit == "Select":
            st.markdown("Select the unit of the values.")
            st.stop()
        options = WideOptions(layout=layout, unit=unit, quantity=quantity, axis=axis,
                              infer_branches=infer and axis == "potential_V",
                              metadata={"optical_reference": optical_reference,
                                        "geometry": geometry})

    st.header("Settings")
    illuminant = st.radio("Illuminant", ILLUMINANTS, horizontal=True)
    observer = st.radio("Observer", tuple(OBSERVERS), horizontal=True, format_func=lambda k: f"{k}°")
    profile_key = st.radio("Wavelength range", tuple(PROFILES), format_func=PROFILE_NAMES.get)
    settings = Settings(illuminant, OBSERVERS[observer], PROFILES[profile_key])


@st.cache_data
def load(data: bytes, file_name: str, options_json: str | None, profile: str):
    opts = WideOptions(**json.loads(options_json)) if options_json else None
    return load_series(data, name=file_name, options=opts, profile=PROFILES[profile])


try:
    series = load(raw, name, json.dumps(asdict(options)) if options else None, profile_key)
except DataContractError as error:
    st.error(f"The file could not be read: {error}")
    st.stop()

computable = series.computable
if not computable:
    st.error("No state has a computable colour.")
    if profile_key == "full":
        st.markdown("The range 360-830 nm needs spectra measured over that range at 1 nm or "
                    "finer. Choose 380-780 nm for shorter or coarser spectra.")
    st.dataframe(pd.DataFrame([i.__dict__ for i in series.issues]), hide_index=True)
    st.stop()


def label(row) -> str:
    parts = [str(row["state_id"])]
    if pd.notna(row["potential_V"]):
        parts.append(f"{row['potential_V']:g} V")
    if pd.notna(row["time_s"]):
        parts.append(f"{row['time_s']:g} s")
    if row["branch"] != "unreported":
        parts.append(row["branch"])
    return f"{row['sequence']:g}: " + ", ".join(parts)


labels = {row["state_id"]: label(row) for _, row in series.states.iterrows()}
reference = st.sidebar.selectbox("Reference state", computable, format_func=labels.get)
results = compute(series, settings, reference=reference)
tau_name = "τv (%)" if settings.is_tau_v else "Y (%)"


def number(value, digits: int = 2) -> str:
    return "n/a" if pd.isna(value) else f"{value:.{digits}f}"


# Selected state
st.header("Selected state")
selected = st.select_slider("State", options=computable, format_func=labels.get)
row = results.loc[results["state_id"] == selected].iloc[0]

swatch, values = st.columns([1, 3])
swatch.markdown(f"<div style='height:120px;border:1px solid #000;"
                f"background:{row['srgb_hex']}'></div>", unsafe_allow_html=True)
wavelength = row["dominant_wavelength_nm"]
dominant = "n/a" if pd.isna(wavelength) else (
    f"{abs(wavelength):.1f} (complementary)" if wavelength < 0 else f"{wavelength:.1f}")
with values:
    plain_table(pd.DataFrame({
        "Quantity": ["L*", "a*", "b*", "x", "y", tau_name, "Dominant wavelength (nm)",
                     "Excitation purity", "ΔE00 to reference"],
        "Value": [number(row["L*"]), number(row["a*"]), number(row["b*"]), number(row["x"], 4),
                  number(row["y"], 4), number(100 * row["luminous_T"], 1), dominant,
                  number(row["excitation_purity"], 3), number(row["dE00"])],
    }))
notes = [i.message for i in series.issues_for(selected)]
if row["out_of_srgb_gamut"]:
    notes.append("The colour lies outside sRGB; the swatch is clipped, the values are not.")
for note in notes:
    st.markdown(f"Note: {note}")

# Plots
ok = (results["status"] == "ok").to_numpy()
order = [labels[s] for s in results["state_id"]]


def path(fig: go.Figure, x: str, y: str) -> None:
    """Measured states in order; a state without colour breaks the line."""
    xs = [v if good else None for v, good in zip(results[x], ok)]
    ys = [v if good else None for v, good in zip(results[y], ok)]
    fig.add_scatter(x=xs, y=ys, mode="lines+markers", text=order, hoverinfo="text",
                    line=dict(color="#555", width=1),
                    marker=dict(size=9, color=list(results["srgb_hex"].replace("", "#ffffff")),
                                line=dict(color="black", width=1)))
    fig.add_scatter(x=[row[x]], y=[row[y]], mode="markers", hoverinfo="skip",
                    marker=dict(size=16, color="rgba(0,0,0,0)", line=dict(color="black", width=2)))


st.header("Plots")
tab_spectrum, tab_ab, tab_xy, tab_l = st.tabs(["Spectrum", "a* and b*", "CIE xy", "L* and τv"])

spectrum = go.Figure()
spectrum.add_scatter(x=series.profile.wavelengths, y=100 * series.spectra[reference],
                     line=dict(color="#888", dash="dash", width=1.5), name="Reference")
measured = series.measured[selected]
spectrum.add_scatter(x=measured["wavelength_nm"], y=100 * measured["T"],
                     line=dict(color="black", width=2), name="Selected")
plot_style(spectrum, "Wavelength (nm)", "Transmittance (%)")
spectrum.update_layout(showlegend=True, legend=dict(x=0.99, xanchor="right", y=0.99))
tab_spectrum.plotly_chart(spectrum, width="stretch", theme=None)

ab = go.Figure()
path(ab, "a*", "b*")
tab_ab.plotly_chart(plot_style(ab, "a*", "b*", square=True), width="stretch", theme=None)

xy = go.Figure()
locus_wl, locus = spectral_locus(settings.observer)
keep = (locus_wl >= 380) & (locus_wl <= 700)
xy.add_scatter(x=np.r_[locus[keep, 0], locus[keep, 0][0]], y=np.r_[locus[keep, 1], locus[keep, 1][0]],
               mode="lines", line=dict(color="#999", width=1), hoverinfo="skip")
white = white_xy(settings)
xy.add_scatter(x=[white[0]], y=[white[1]], mode="markers", hoverinfo="skip",
               marker=dict(symbol="cross-thin", size=12, line=dict(color="black", width=1.5)))
path(xy, "x", "y")
points = np.vstack([results.loc[ok, ["x", "y"]].to_numpy(float), white])
centre = (points.max(0) + points.min(0)) / 2
half = max(float((points.max(0) - points.min(0)).max()) / 2 * 1.3, 0.01)
xy.update_xaxes(range=[centre[0] - half, centre[0] + half])
xy.update_yaxes(range=[centre[1] - half, centre[1] + half])
tab_xy.plotly_chart(plot_style(xy, "x", "y", square=True), width="stretch", theme=None)

lightness = go.Figure()
x_axis = experiment_axis(results) or "sequence"
lightness.add_scatter(x=results[x_axis], y=results["L*"], mode="lines+markers", text=order,
                      hoverinfo="text+y", line=dict(color="black", width=1.5), name="L*")
lightness.add_scatter(x=results[x_axis], y=100 * results["luminous_T"], mode="lines+markers",
                      text=order, hoverinfo="text+y", yaxis="y2",
                      line=dict(color="#777", width=1.5, dash="dash"), name=tau_name)
plot_style(lightness, {"potential_V": "Potential (V)", "time_s": "Time (s)"}.get(
    x_axis, "Measurement order"), "L*")
lightness.update_layout(showlegend=True, legend=dict(x=0.99, xanchor="right", y=0.99),
                        yaxis2=dict(title=tau_name, overlaying="y", side="right"),
                        margin=dict(r=60))
tab_l.plotly_chart(lightness, width="stretch", theme=None)

# Comparison
st.header("Comparison of two states")
first, second = st.columns(2)
state_a = first.selectbox("State A", computable, format_func=labels.get, key="pair_a")
state_b = second.selectbox("State B", computable, index=len(computable) - 1,
                           format_func=labels.get, key="pair_b")
try:
    pair = compare(results, state_a, state_b)
    plain_table(pd.DataFrame({
        "Quantity": ["ΔE00", "ΔE*ab", "ΔL*", "Δa*", "Δb*", f"Δ{tau_name}"],
        "B minus A": [number(pair["dE00"]), number(pair["dEab"]), number(pair["dL*"]),
                      number(pair["da*"]), number(pair["db*"]),
                      number(100 * pair["d_luminous_T"], 1)],
    }))
except ValueError as error:
    st.markdown(f"Not compared: {error}.")

# Forward and reverse scans
st.header("Forward and reverse scans")
pairs = hysteresis_pairs(results)
summary = hysteresis_summary(pairs)
repeat = cycle_variation(results)
repeat_summary = cycle_variation_summary(repeat)
if summary is None:
    st.markdown("The data contain no forward and reverse states at the same potential.")
else:
    text = (f"Largest ΔE00 between the scans is {summary['max_dE00']:.2f} at "
            f"{summary['at_potential_V']:g} V (cycle {summary['cycle']}); the mean over "
            f"{summary['pairs']} potentials is {summary['mean_dE00']:.2f}. Potentials are "
            "matched, not interpolated.")
    if summary["judged"]:
        text += (f" In {summary['exceeding']} of {summary['judged']} pairs the difference is "
                 "larger than the largest difference between repeated scans (same branch, "
                 "same potential, another cycle) at that potential.")
    else:
        text += (" Whether this exceeds the variation between cycles needs repeated "
                 "scans of the same film (two or more cycles).")
    st.markdown(text)
    columns = ["cycle", "potential_V", "forward_state", "reverse_state", "dE00", "dEab",
               "d_luminous_T"]
    names = ["Cycle", "Potential (V)", "Forward", "Reverse", "ΔE00", "ΔE*ab", f"Δ{tau_name}"]
    if summary["judged"]:
        columns += ["cycle_variation_dE00", "ratio_to_cycle_variation"]
        names += ["Between cycles", "Ratio"]
    table = pairs[columns].copy()
    table["d_luminous_T"] *= 100
    table.columns = names
    table["Potential (V)"] = table["Potential (V)"].map(lambda v: f"{v:g}")
    for column in table.columns[4:]:
        table[column] = table[column].map(number)
    if len(table) <= 30:
        plain_table(table)
    else:
        st.dataframe(table, hide_index=True)
if repeat_summary:
    with st.expander(f"Cycle-to-cycle variation: {repeat_summary['groups']} potentials and branches, "
                     f"largest ΔE00 between cycles {repeat_summary['max_dE00']:.2f}"):
        rep = repeat[["branch", "potential_V", "runs", "max_dE00", "mean_dE00"]].copy()
        rep.columns = ["Branch", "Potential (V)", "Runs", "Largest ΔE00", "Mean ΔE00"]
        rep["Potential (V)"] = rep["Potential (V)"].map(lambda v: f"{v:g}")
        for column in ("Largest ΔE00", "Mean ΔE00"):
            rep[column] = rep[column].map(number)
        if len(rep) <= 30:
            plain_table(rep)
        else:
            st.dataframe(rep, hide_index=True)

# Single wavelength and colour
st.header("Single wavelength and colour")
auto_nm = contrast_wavelength(series, results)
contrast, contrast_summary, wavelength_given, same_t = pd.DataFrame(), None, False, 1.0
if auto_nm is None:
    st.markdown("Needs at least two states that differ from the reference state.")
else:
    left, right = st.columns(2)
    wavelength = left.number_input("Wavelength (nm)", min_value=200.0, max_value=2500.0,
                                   value=auto_nm, step=1.0, format="%g",
                                   key=f"sw_nm:{name}:{reference}:{profile_key}")
    same_t = right.number_input("Same transmittance within (%T)", min_value=0.0,
                                max_value=20.0, value=1.0, step=0.5, format="%g", key="sw_same")
    wavelength_given = wavelength != auto_nm
    contrast = single_wavelength(series, results, wavelength)
    contrast_summary = single_wavelength_summary(contrast, results, same_t, settings.observer)
    if contrast_summary is None:
        st.markdown(f"No two compared states were measured at {wavelength:g} nm.")
    else:
        s = contrast_summary
        text = ("" if wavelength_given else
                f"{wavelength:g} nm is where the transmittance changes most from the "
                "reference state; enter the absorption maximum of your film to use it instead. ")
        text += (f"The eye's sensitivity at {wavelength:g} nm is "
                 f"{percent_of_peak(s['eye_sensitivity'])} of its peak. ")
        if not wavelength_given and s["eye_sensitivity"] < LOW_EYE_SENSITIVITY:
            text += ("The eye is almost blind there, so this contrast says little about the "
                     "visible change. ")
        text += (f"At {wavelength:g} nm the largest change is {s['max_abs_dT_percent']:.1f} %T "
                 f"(ΔE00 = {s['dE00_at_max_dT']:.2f}); the largest colour difference, "
                 f"ΔE00 = {s['max_dE00']:.2f}, comes with ΔT = {s['dT_at_max_dE00']:+.1f} %T. ")
        if s["same_T_pairs"]:
            text += (f"{s['same_T_pairs']} pairs of states have the same transmittance within "
                     f"{same_t:g} %T but differ in colour by up to ΔE00 = "
                     f"{s['same_T_max_dE00']:.2f}. ")
        else:
            text += f"No two states have the same transmittance within {same_t:g} %T. "
        text += (f"{s['ordered_differently']} of {s['order_pairs']} pairs of states are ordered "
                 "differently by the size of ΔT and by ΔE00.")
        st.markdown(text)
        shown = results.merge(contrast[["state_id", "dT_percent"]], on="state_id", how="left")
        has = shown["dT_percent"].notna()
        sw = go.Figure()
        sw.add_scatter(x=[v if good else None for v, good in zip(shown["dT_percent"], has)],
                       y=[v if good else None for v, good in zip(shown["dE00"], has)],
                       mode="lines+markers", text=order, hoverinfo="text",
                       line=dict(color="#555", width=1),
                       marker=dict(size=9, color=list(shown["srgb_hex"].replace("", "#ffffff")),
                                   line=dict(color="black", width=1)))
        st.plotly_chart(plot_style(sw, f"ΔT at {wavelength:g} nm (%T)", "ΔE00 from the reference"),
                        width="stretch", theme=None)
        same_pairs = same_transmittance_pairs(contrast, results, same_t)
        if len(same_pairs):
            with st.expander(f"Pairs with the same transmittance at {wavelength:g} nm, "
                             "largest colour difference first"):
                top = same_pairs.head(10)[["state_a", "T_a_percent", "state_b", "T_b_percent",
                                          "dE00"]].copy()
                top.columns = ["State A", "T A (%)", "State B", "T B (%)", "ΔE00"]
                for column in ("T A (%)", "T B (%)"):
                    top[column] = top[column].map(lambda v: number(v, 1))
                top["ΔE00"] = top["ΔE00"].map(number)
                plain_table(top)

# Switching time
steps, progress, switch_summary, fraction, settled = pd.DataFrame(), None, None, 0.9, 1.0
switch_nm = float(contrast["wavelength_nm"].iloc[0]) if len(contrast) else None
steps = switching(series, results, switch_nm)
if len(steps):
    st.header("Switching time")
    left, right = st.columns(2)
    fraction = left.number_input("Fraction of the full change (%)", min_value=50.0,
                                 max_value=99.0, value=90.0, step=5.0, format="%g",
                                 key="sw_fraction") / 100
    settled = right.number_input("Colour settled within ΔE00", min_value=0.1, max_value=10.0,
                                 value=1.0, step=0.1, format="%g", key="sw_settled")
    steps = switching(series, results, switch_nm, fraction, settled)
    progress = switching_progress(series, results, switch_nm)
    switch_summary = switching_summary(steps, fraction, settled)
    pct = f"{100 * fraction:g}"
    text = (f"Time to reach {pct} % of the change from the last state before each potential "
            "step to the last state of the step, counted from the first state of the step. "
            "No standard fixes the threshold, wavelength or end points, so they are stated.")
    for direction in ("colouring", "bleaching"):
        d = (switch_summary or {}).get(direction)
        if d:
            text += (f" {direction.capitalize()} (median of {d['steps']}): "
                     + (f"{d['t_T_s']:.1f} s at {switch_nm:g} nm, " if switch_nm else "")
                     + f"{d['t_luminous_s']:.1f} s by {tau_name.split(' ')[0]}, "
                     f"{d['t_dE00_s']:.1f} s by colour; within ΔE00 = {settled:g} of the end "
                     f"after {d['t_settled_s']:.1f} s.")
    st.markdown(text)
    curves = go.Figure()
    for column, label, colour, dash in (("progress_T", f"T at {switch_nm:g} nm" if switch_nm
                                         else "T", "#1a4f8a", "solid"),
                                        ("progress_luminous", tau_name.split(" ")[0], "#b07a1f",
                                         "dash"),
                                        ("progress_dE00", "colour", "#11625f", "solid")):
        for k, (step_no, step) in enumerate(progress.groupby("step", sort=False)):
            name = f"{label}, step {step_no} ({step['direction'].iloc[0]})"
            curves.add_scatter(x=step["t_s"], y=100 * step[column], mode="lines", name=label,
                               legendgroup=label, showlegend=k == 0, hovertext=name,
                               hoverinfo="text+x+y", line=dict(color=colour, dash=dash, width=1.5))
    curves.add_hline(y=100 * fraction, line=dict(color="#999", dash="dot", width=1))
    plot_style(curves, "Time since the potential step (s)", "Progress (%)")
    curves.update_layout(showlegend=True, legend=dict(x=0.99, xanchor="right", y=0.05,
                                                     yanchor="bottom"))
    st.plotly_chart(curves, width="stretch", theme=None)
    with st.expander(f"Every step ({len(steps)})"):
        shown = steps[["cycle", "from_potential_V", "potential_V", "direction", "t_T_s",
                       "t_luminous_s", "t_dE00_s", "t_settled_s", "dE00_last_interval"]].copy()
        shown.insert(1, "Step", [f"{a:g} → {b:g} V" for a, b in
                                 zip(shown.pop("from_potential_V"), shown.pop("potential_V"))])
        shown.columns = ["Cycle", "Step", "Direction", f"t{pct} T (s)",
                         f"t{pct} {tau_name.split(' ')[0]} (s)", f"t{pct} colour (s)",
                         "Settled (s)", "Last ΔE00"]
        for column in shown.columns[3:]:
            shown[column] = shown[column].map(
                lambda v, digits=1 if "(s)" in column else 2: number(v, digits))
        plain_table(shown)

# Measurement uncertainty
st.header("Measurement uncertainty")


@st.cache_data(show_spinner="Running Monte Carlo trials...")
def monte_carlo(data: bytes, file_name: str, options_json: str | None, profile: str,
                illuminant: str, observer: str, reference: str, u_json: str) -> pd.DataFrame:
    s = Settings(illuminant, OBSERVERS[observer], PROFILES[profile])
    ser = load(data, file_name, options_json, profile)
    return uncertainty(ser, compute(ser, s, reference=reference), s,
                       Uncertainty(**json.loads(u_json)))


st.markdown("Enter the standard uncertainties of your spectrophotometer and method (for "
            "example from its specification or from repeated blank scans). They are "
            "propagated to the colour by Monte Carlo trials (JCGM 101:2008). Nothing is "
            "assumed: with all values at zero no uncertainty is computed.")
u1, u2, u3, u4 = st.columns(4)
u_values = dict(
    noise_percent=u1.number_input("Noise (%T)", min_value=0.0, max_value=10.0, value=0.0,
                                  step=0.05, format="%g", key="u_noise",
                                  help="Random, independent at every wavelength"),
    offset_percent=u2.number_input("Offset (%T)", min_value=0.0, max_value=10.0, value=0.0,
                                   step=0.05, format="%g", key="u_offset",
                                   help="Shifts a whole spectrum, e.g. zero level or stray light"),
    scale_percent=u3.number_input("Scale (% of T)", min_value=0.0, max_value=10.0, value=0.0,
                                  step=0.1, format="%g", key="u_scale",
                                  help="Scales a whole spectrum, e.g. drift of the 100 % line"),
    wavelength_nm=u4.number_input("Wavelength (nm)", min_value=0.0, max_value=5.0, value=0.0,
                                  step=0.05, format="%g", key="u_wl",
                                  help="Shift of the wavelength scale, the same for all spectra"))
u_given = Uncertainty(**u_values, trials=st.select_slider(
    "Monte Carlo trials", options=(1_000, 2_000, 5_000, 10_000, 20_000), value=10_000,
    key="u_trials"))
u_table, u_summary = None, None
if u_given.active:
    u_table = monte_carlo(raw, name, json.dumps(asdict(options)) if options else None,
                          profile_key, illuminant, observer, reference,
                          json.dumps(asdict(u_given)))
    u_summary = uncertainty_summary(u_table, u_given, pairs, repeat)
    text = (f"Over {u_summary['states']} states u(L*) is at most {u_summary['max_u_L*']:.3f} "
            f"and u({tau_name.split(' ')[0]}) at most "
            f"{100 * u_summary['max_u_luminous_T']:.2f} %. Two measurements of the same state "
            f"would differ by up to ΔE00 = {u_summary['same_state_dE00_95_max']:.2f} (95th "
            "percentile) from this uncertainty alone.")
    if "pairs_judged" in u_summary:
        text += " " + within_phrase(u_summary["pairs_within"], u_summary["pairs_judged"],
                                    "forward/reverse differences").capitalize() + "."
    if "repeat_groups" in u_summary:
        text += " " + within_phrase(u_summary["repeat_within"], u_summary["repeat_groups"],
                                    "groups of repeated scans").capitalize() + "."
    st.markdown(text)
    with st.expander("Uncertainty of every state"):
        shown = u_table[["state_id", "L*", "u_L*", "a*", "u_a*", "b*", "u_b*", "dE00",
                         "same_state_dE00_95"]].copy()
        shown.columns = ["State", "L*", "u(L*)", "a*", "u(a*)", "b*", "u(b*)", "ΔE00",
                         "Same state"]
        for column in shown.columns[1:]:
            shown[column] = shown[column].map(
                lambda v, c=column: number(v, 3 if c.startswith("u(") else 2))
        shown.insert(8, "95 % interval", [
            "" if pd.isna(lo) else f"{lo:.2f} to {hi:.2f}"
            for lo, hi in zip(u_table["dE00_low"], u_table["dE00_high"])])
        st.caption("Same state: ΔE00 between two simulated measurements of the state, not "
                   "exceeded in 95 % of the trials.")
        if len(shown) <= 30:
            plain_table(shown)
        else:
            st.dataframe(shown, hide_index=True)

full_capable, _ = spectra_on(series, PROFILES["full"])
if full_capable:
    st.header("Wavelength range check")
    check = profile_check(series, settings)
    st.markdown(f"Largest ΔE00 between 360-830 nm (1 nm) and 380-780 nm (5 nm): "
                f"{check['dE00_full_vs_visible'].max():.4f}.")

# Results and downloads
st.header("Results")
summary_table = pd.DataFrame({
    "No.": results["sequence"].map(lambda v: f"{v:g}"), "State": results["state_id"],
    "Potential (V)": results["potential_V"].map(lambda v: "" if pd.isna(v) else f"{v:g}"),
    "Branch": results["branch"].replace("unreported", ""),
    "L*": results["L*"].map(number), "a*": results["a*"].map(number),
    "b*": results["b*"].map(number), tau_name: (100 * results["luminous_T"]).map(
        lambda v: number(v, 1)), "ΔE00": results["dE00"].map(number)})
if results["potential_V"].isna().all():
    summary_table["Potential (V)"] = results["time_s"].map(lambda v: "" if pd.isna(v) else f"{v:g}")
    summary_table = summary_table.rename(columns={"Potential (V)": "Time (s)"})
if (summary_table["Branch"] == "").all():
    summary_table = summary_table.drop(columns="Branch")
if len(summary_table) <= 30:
    plain_table(summary_table)
else:
    st.dataframe(summary_table, hide_index=True)
if series.issues:
    st.subheader("Data checks")
    st.dataframe(pd.DataFrame([i.__dict__ for i in series.issues]), hide_index=True)

record = settings_record(series, settings, results, input_bytes=raw,
                         import_options=asdict(options) if options else None,
                         uncertainty=u_given.to_dict() if u_given.active else None)
record["input"]["file"] = name
st.subheader("Download")
d1, d2, d3, d4, d5, d6 = st.columns(6)
d1.download_button("coordinates.csv", results.to_csv(index=False, float_format="%.6f"),
                   file_name="coordinates.csv", mime="text/csv")
d2.download_button("settings.json", json.dumps(record, indent=2, default=str),
                   file_name="settings.json", mime="application/json")
if not contrast.empty:
    d3.download_button("single_wavelength.csv", contrast.to_csv(index=False, float_format="%.6f"),
                       file_name="single_wavelength.csv", mime="text/csv")
if u_table is not None:
    d4.download_button("uncertainty.csv", u_table.to_csv(index=False, float_format="%.6f"),
                       file_name="uncertainty.csv", mime="text/csv")
if len(steps):
    d5.download_button("switching.csv", steps.to_csv(index=False, float_format="%.6f"),
                       file_name="switching.csv", mime="text/csv")
if options:
    d6.download_button("series_long.csv",
                       wide_to_long(read_table(raw, name), options).to_csv(index=False),
                       file_name="series_long.csv", mime="text/csv")

if st.button("Prepare report", key="report_on"):
    check = profile_check(series, settings) if full_capable else None
    report = build_report(series, settings, results, record=record, pairs=pairs, check=check,
                          repeat=repeat, contrast=contrast if not contrast.empty else None,
                          same_T_percent=same_t, wavelength_given=wavelength_given,
                          uncertainty=u_table, switching=steps if len(steps) else None,
                          progress=progress, switch_fraction=fraction, settled_dE00=settled)
    st.download_button("report.html", report, file_name="colorlab_report.html",
                       mime="text/html")

fmt = st.radio("Figure format", FORMATS, horizontal=True, key="fig_fmt")
if st.button("Prepare figures", key="fig_on"):
    try:
        rendered = {n: render(f, fmt) for n, f in build_all(
            series, results, settings, pairs, contrast if not contrast.empty else None,
            u_table, progress, fraction).items()}
    except ImportError as error:
        st.error(str(error))
        rendered = {}
    if rendered:
        archive = io.BytesIO()
        with zipfile.ZipFile(archive, "w", zipfile.ZIP_DEFLATED) as zf:
            for n, data in rendered.items():
                zf.writestr(f"{n}.{fmt}", data)
        st.download_button(f"Figures ({fmt}, zip)", archive.getvalue(),
                           file_name=f"colorlab_figures_{fmt}.zip", mime="application/zip")
