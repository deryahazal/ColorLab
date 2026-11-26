"""ColorLab local app: ``py -m streamlit run app/streamlit_app.py``."""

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

from colorlab import __version__
from colorlab.analysis import (compare, compute, hysteresis_pairs, hysteresis_summary,
                               profile_check)
from colorlab.figures import FORMATS, build_all, render
from colorlab.core import ILLUMINANTS, OBSERVERS, PROFILES, Settings, spectral_locus, white_xy
from colorlab.export import settings_record
from colorlab.importer import AXIS_COLUMNS, VALUE_COLUMNS, DataContractError, spectra_on
from colorlab.layouts import (EXCEL_SUFFIXES, LAYOUTS, WideOptions, load_series, read_table,
                              wide_to_long)

EXAMPLES = Path(__file__).resolve().parent.parent / "examples"
LAYOUT_HELP = {"long": "long (one row per state and wavelength)",
               "shared": "wide: one wavelength column",
               "pairs": "wide: wavelength/value column pairs"}

st.set_page_config(page_title="ColorLab", layout="wide")
st.title("ColorLab")
st.caption(f"Colour trajectories from transmission spectra · v{__version__}")

with st.sidebar:
    st.header("Data")
    upload = st.file_uploader("CSV or Excel file", type=["csv", "txt", "tsv", "xlsx", "xls"])
    example_files = sorted(str(p.relative_to(EXAMPLES).as_posix()) for p in EXAMPLES.rglob("*.csv"))
    example = st.selectbox("…or an example", example_files, disabled=upload is not None)
    name = upload.name if upload is not None else example
    raw = upload.getvalue() if upload is not None else (EXAMPLES / example).read_bytes()

    # Examples come with the right import settings; uploads start from "long".
    preset = ("pairs" if "pairs" in name else "shared") if name.startswith("wide/") else "long"
    is_example = upload is None
    layout = st.radio("File layout", LAYOUTS, index=LAYOUTS.index(preset), key=f"layout:{name}",
                      format_func=LAYOUT_HELP.get)
    options = None
    if layout != "long":
        quantity = st.radio("Values are", tuple(VALUE_COLUMNS), horizontal=True, key=f"q:{name}")
        units = VALUE_COLUMNS[quantity]
        unit = st.selectbox("Unit (never guessed)", ("— choose —", *units),
                            index=1 if is_example else 0, key=f"u:{name}")
        axis = st.radio("Column headers hold", AXIS_COLUMNS, horizontal=True, key=f"ax:{name}",
                        format_func={"potential_V": "potential", "time_s": "time"}.get)
        infer = st.checkbox("Derive forward/reverse branches from the potential order",
                            value=is_example, key=f"br:{name}", disabled=axis != "potential_V")
        optical_reference = st.text_input("Optical reference", "air" if is_example else "",
                                          key=f"or:{name}", help="air = absolute transmittance")
        geometry = st.text_input("Geometry", "direct" if is_example else "", key=f"g:{name}")
        if unit.startswith("—"):
            st.info("Choose the unit of the values to continue.")
            st.stop()
        options = WideOptions(layout=layout, unit=unit, quantity=quantity, axis=axis,
                              infer_branches=infer and axis == "potential_V",
                              metadata={"optical_reference": optical_reference,
                                        "geometry": geometry})
    illuminant = st.radio("Illuminant", ILLUMINANTS, horizontal=True)
    observer = st.radio("Observer", tuple(OBSERVERS), horizontal=True,
                        format_func=lambda k: f"{k}° (CIE {'1931' if k == '2' else '1964'})")
    profile_key = st.radio("Profile", tuple(PROFILES), horizontal=True,
                           format_func={"visible": "380–780 nm, 5 nm",
                                        "full": "360–830 nm, 1 nm"}.get,
                           help="The full profile needs spectra measured over 360–830 nm at "
                                "1 nm or finer.")
    settings = Settings(illuminant, OBSERVERS[observer], PROFILES[profile_key])
    st.caption(settings.label())


@st.cache_data
def load(data: bytes, file_name: str, options_json: str | None, profile: str):
    opts = None
    if options_json:
        opts = WideOptions(**json.loads(options_json))
    return load_series(data, name=file_name, options=opts, profile=PROFILES[profile])


options_json = json.dumps(asdict(options)) if options else None
try:
    series = load(raw, name, options_json, profile_key)
except DataContractError as error:
    st.error(f"This file could not be read with the chosen layout: {error}")
    if layout == "long" and not name.lower().endswith(EXCEL_SUFFIXES + (".csv",)):
        st.caption("Tip: instrument exports are usually a wide layout.")
    st.stop()

computable = series.computable
if not computable:
    st.error("No state has a computable colour. The measured spectra and the reasons are shown "
             "below; missing spectral regions are shaded, never extrapolated.")
    if profile_key == "full":
        st.info("The full profile needs 360–830 nm measured at 1 nm or finer. For coarser or "
                "shorter spectra choose the 380–780 nm, 5 nm profile.")
    raw_fig = go.Figure()
    for sid, m in series.measured.items():
        raw_fig.add_scatter(x=m["wavelength_nm"], y=m["T"] * 100, name=sid, mode="lines")
    profile = series.profile
    lows = [m["wavelength_nm"].min() for m in series.measured.values()]
    highs = [m["wavelength_nm"].max() for m in series.measured.values()]
    if lows and max(lows) > profile.start:
        raw_fig.add_vrect(x0=profile.start, x1=max(lows), fillcolor="#c0392b", opacity=0.15,
                          line_width=0, annotation_text="not measured")
    if highs and min(highs) < profile.end:
        raw_fig.add_vrect(x0=min(highs), x1=profile.end, fillcolor="#c0392b", opacity=0.15,
                          line_width=0, annotation_text="not measured")
    raw_fig.update_layout(xaxis_title="Wavelength (nm)", yaxis_title="Transmittance (%)",
                          xaxis_range=[profile.start - 10, profile.end + 10], height=380)
    st.plotly_chart(raw_fig, width="stretch")
    st.dataframe(pd.DataFrame([i.__dict__ for i in series.issues]), width="stretch",
                 hide_index=True)
    st.stop()


def label(row) -> str:
    parts = [f"#{row['sequence']:g}", str(row["state_id"])]
    if pd.notna(row["potential_V"]):
        parts.append(f"{row['potential_V']:+.3g} V")
    if pd.notna(row["time_s"]):
        parts.append(f"{row['time_s']:g} s")
    if row["branch"] != "unreported":
        parts.append(row["branch"])
    return " · ".join(parts)


def wavelength_text(value: float) -> str:
    if pd.isna(value):
        return "— (neutral)"
    return f"{abs(value):.1f} nm" + (" (complementary, purple)" if value < 0 else "")


labels = {row["state_id"]: label(row) for _, row in series.states.iterrows()}
reference = st.sidebar.selectbox("Reference state", computable, format_func=labels.get)
results = compute(series, settings, reference=reference)

selected = st.select_slider("Measured state (in measurement order)", options=computable,
                            format_func=labels.get)
row = results.loc[results["state_id"] == selected].iloc[0]

left, right = st.columns([1, 3])
with left:
    st.markdown(f"<div style='height:96px;border-radius:6px;border:1px solid #7a8a90;"
                f"background:{row['srgb_hex']}'></div>", unsafe_allow_html=True)
    if row["out_of_srgb_gamut"]:
        st.caption("Outside sRGB: the swatch is clipped, the numbers are not.")
    else:
        st.caption("Approximate sRGB swatch (screen only)")
with right:
    c1, c2, c3 = st.columns(3)
    c4, c5, _ = st.columns(3)
    c1.metric("L*", f"{row['L*']:.2f}")
    c2.metric("a*", f"{row['a*']:+.2f}")
    c3.metric("b*", f"{row['b*']:+.2f}")
    tau_label = "τv" if settings.is_tau_v else f"Y ({illuminant}, {observer}°)"
    c4.metric(tau_label, f"{100 * row['luminous_T']:.1f} %",
              None if pd.isna(row["d_luminous_T"]) else f"{100 * row['d_luminous_T']:+.1f} pp",
              delta_color="off")
    c5.metric("ΔE00 vs reference", "—" if pd.isna(row["dE00"]) else f"{row['dE00']:.2f}")
    st.caption(f"x = {row['x']:.4f}, y = {row['y']:.4f} · dominant wavelength "
               f"{wavelength_text(row['dominant_wavelength_nm'])} · excitation purity "
               f"{row['excitation_purity']:.3f}")
    for issue in series.issues_for(selected):
        st.warning(issue.message)
    if row["note"]:
        st.info(row["note"])

text = [labels[s] for s in results["state_id"]]
ok = results["status"] == "ok"


def path_points(col_x: str, col_y: str):
    """None breaks the line at states without colour, so no line is drawn across them."""
    return ([v if good else None for v, good in zip(results[col_x], ok)],
            [v if good else None for v, good in zip(results[col_y], ok)])


def trajectory(fig: go.Figure, col_x: str, col_y: str) -> None:
    xs, ys = path_points(col_x, col_y)
    fig.add_scatter(x=xs, y=ys, mode="lines+markers", text=text, hoverinfo="text",
                    marker=dict(symbol="arrow", angleref="previous", size=11, color="#5d7f83"),
                    line=dict(color="#9fb6b8"), name="path")
    fig.add_scatter(x=[row[col_x]], y=[row[col_y]], mode="markers", name="selected",
                    marker=dict(size=16, color=row["srgb_hex"], line=dict(width=2, color="#162f39")))


wl = series.profile.wavelengths
spectrum = go.Figure()
spectrum.add_scatter(x=wl, y=series.spectra[reference] * 100, name="reference",
                     line=dict(dash="dash", color="#7b8f95"))
measured = series.measured[selected]
spectrum.add_scatter(x=measured["wavelength_nm"], y=measured["T"] * 100, name="selected (measured)",
                     line=dict(color="#086a6a", width=3))
spectrum.update_layout(xaxis_title="Wavelength (nm)", yaxis_title="Transmittance (%)",
                       height=380, margin=dict(t=30, b=10))

lab_fig = go.Figure()
trajectory(lab_fig, "a*", "b*")
lab_fig.update_layout(xaxis_title="a*", yaxis_title="b*", height=380, margin=dict(t=30, b=10))
lab_fig.update_yaxes(scaleanchor="x", scaleratio=1)

xy_fig = go.Figure()
locus_wl, locus = spectral_locus(settings.observer)
visible = (locus_wl >= 380) & (locus_wl <= 700)
xy_fig.add_scatter(x=np.r_[locus[visible, 0], locus[visible, 0][0]],
                   y=np.r_[locus[visible, 1], locus[visible, 1][0]], mode="lines",
                   line=dict(color="#8a9aa0", width=1), name="spectral locus", hoverinfo="skip")
ticks = np.isin(locus_wl, [460, 480, 490, 500, 520, 540, 560, 580, 600, 620])
xy_fig.add_scatter(x=locus[ticks, 0], y=locus[ticks, 1], mode="markers+text",
                   text=[f"{w:g}" for w in locus_wl[ticks]], textposition="middle left",
                   marker=dict(size=4, color="#8a9aa0"), showlegend=False, hoverinfo="skip")
w = white_xy(settings)
xy_fig.add_scatter(x=[w[0]], y=[w[1]], mode="markers", name=f"white ({illuminant})",
                   marker=dict(symbol="x", size=10, color="#444"))
trajectory(xy_fig, "x", "y")
zoom = st.session_state.get("xy_zoom", True)
if zoom:
    pts = results.loc[ok, ["x", "y"]].to_numpy(float)
    pts = np.vstack([pts, w])
    centre = (pts.max(0) + pts.min(0)) / 2
    half = max(float((pts.max(0) - pts.min(0)).max()) / 2 * 1.3, 0.01)
    xy_fig.update_xaxes(range=[centre[0] - half, centre[0] + half])
    xy_fig.update_yaxes(range=[centre[1] - half, centre[1] + half])
else:
    xy_fig.update_xaxes(range=[0, 0.8])
    xy_fig.update_yaxes(range=[0, 0.9])
xy_fig.update_yaxes(scaleanchor="x", scaleratio=1)
xy_fig.update_layout(xaxis_title="x", yaxis_title="y", height=380, margin=dict(t=30, b=10))

order_fig = go.Figure()
order_fig.add_scatter(x=results["sequence"], y=results["L*"], mode="lines+markers", text=text,
                      hoverinfo="text+y", line=dict(color="#086a6a"), name="L*")
order_fig.add_scatter(x=results["sequence"], y=100 * results["luminous_T"], mode="lines+markers",
                      text=text, hoverinfo="text+y", line=dict(color="#b07a1f", dash="dot"),
                      name=f"{tau_label} (%)", yaxis="y2")
order_fig.add_vline(x=row["sequence"], line_dash="dot")
order_fig.update_layout(xaxis_title="Measurement order", yaxis_title="L*", height=300,
                        yaxis2=dict(title=f"{tau_label} (%)", overlaying="y", side="right"),
                        margin=dict(t=30, b=10), legend=dict(orientation="h"))

a, b = st.columns(2)
a.plotly_chart(spectrum, width="stretch")
with b:
    tab_lab, tab_xy = st.tabs(["a*–b*", "CIE 1931 xy"])
    tab_lab.plotly_chart(lab_fig, width="stretch")
    with tab_xy:
        st.plotly_chart(xy_fig, width="stretch")
        st.checkbox("Zoom to the data", value=True, key="xy_zoom")
st.plotly_chart(order_fig, width="stretch")

st.subheader("Compare two states")
p1, p2 = st.columns(2)
state_a = p1.selectbox("State A", computable, format_func=labels.get, key="pair_a")
state_b = p2.selectbox("State B", computable, index=len(computable) - 1, format_func=labels.get,
                       key="pair_b")
try:
    pair = compare(results, state_a, state_b)
    st.markdown(f"ΔE00 = **{pair['dE00']:.2f}** · ΔE\\*ab = {pair['dEab']:.2f} · "
                f"ΔL\\* = {pair['dL*']:+.2f} · Δa\\* = {pair['da*']:+.2f} · "
                f"Δb\\* = {pair['db*']:+.2f} · Δ{tau_label} = {100 * pair['d_luminous_T']:+.1f} pp "
                f"(optical reference: {pair['optical_reference']}, geometry: {pair['geometry']})")
except ValueError as error:
    st.warning(str(error))

pairs = hysteresis_pairs(results)
summary = hysteresis_summary(pairs)
st.subheader("Forward vs reverse at the same potential")
if summary is None:
    st.caption("No pairs: this needs forward and reverse states measured at the same potential "
               "('branch' in the file, or derive it from the potential order for wide tables).")
else:
    h1, h2 = st.columns([1, 2])
    h1.metric("Largest ΔE00", f"{summary['max_dE00']:.2f}",
              f"at {summary['at_potential_V']:g} V, cycle {summary['cycle']}", delta_color="off")
    h1.metric("Mean ΔE00", f"{summary['mean_dE00']:.2f}", f"{summary['pairs']} pairs",
              delta_color="off")
    hyst_fig = go.Figure()
    for cycle, group in pairs.dropna(subset=["dE00"]).groupby("cycle", sort=False):
        group = group.sort_values("potential_V")
        hyst_fig.add_scatter(x=group["potential_V"], y=group["dE00"], mode="lines+markers",
                             name=f"cycle {cycle}",
                             text=[f"{f} ↔ {r}" for f, r in zip(group["forward_state"],
                                                                group["reverse_state"])])
    hyst_fig.update_layout(xaxis_title="Potential (V)", yaxis_title="ΔE00 (reverse vs forward)",
                           height=260, margin=dict(t=20, b=10), yaxis_rangemode="tozero")
    h2.plotly_chart(hyst_fig, width="stretch")
    st.caption("Potentials are matched within 1 mV and never interpolated; a turning point "
               "measured on one branch only has no pair. Differences are reverse − forward.")
    st.dataframe(pairs, width="stretch", hide_index=True)

with st.expander("Publication figures (SVG / PDF / PNG)"):
    st.caption("Single-column width (3.35 in), editable text in SVG, 600 dpi PNG. Markers use "
               "each state's sRGB colour; reverse branches are dashed.")
    fmt = st.radio("Format", FORMATS, horizontal=True, key="fig_fmt")
    if st.toggle("Prepare figures", key="fig_on"):
        try:
            rendered = {n: render(f, fmt) for n, f in
                        build_all(series, results, settings, pairs).items()}
        except ImportError as error:
            st.error(str(error))
            rendered = {}
        if rendered:
            archive = io.BytesIO()
            with zipfile.ZipFile(archive, "w", zipfile.ZIP_DEFLATED) as zf:
                for n, data in rendered.items():
                    zf.writestr(f"{n}.{fmt}", data)
            st.download_button(f"All figures (.zip, {fmt})", archive.getvalue(),
                               file_name=f"colorlab_figures_{fmt}.zip", mime="application/zip")
            cols = st.columns(len(rendered))
            for col, (n, data) in zip(cols, rendered.items()):
                col.download_button(n, data, file_name=f"{n}.{fmt}", key=f"dl_{n}")
            if fmt == "png":
                st.image(rendered["ab_path"], width=360)

full_capable, _ = spectra_on(series, PROFILES["full"])
if full_capable:
    with st.expander("Profile check: full (360–830 nm, 1 nm) vs visible (380–780 nm, 5 nm)"):
        check = profile_check(series, settings)
        worst = check["dE00_full_vs_visible"].max()
        st.metric("Largest ΔE00 between the profiles", f"{worst:.4f}")
        st.caption("Same illuminant and observer; only the wavelength range and step differ. "
                   "A small value means the visible profile is enough for this measurement.")
        st.dataframe(check, width="stretch", hide_index=True)

st.subheader("All states")
st.dataframe(results, width="stretch", hide_index=True)
if series.issues:
    st.subheader("Data-quality notes")
    st.dataframe(pd.DataFrame([i.__dict__ for i in series.issues]), width="stretch",
                 hide_index=True)

record = settings_record(series, settings, results, input_bytes=raw,
                         import_options=asdict(options) if options else None)
record["input"]["file"] = name
d1, d2, d3 = st.columns(3)
d1.download_button("coordinates.csv", results.to_csv(index=False, float_format="%.6f"),
                   file_name="coordinates.csv", mime="text/csv")
d2.download_button("settings.json", json.dumps(record, indent=2, default=str),
                   file_name="settings.json", mime="application/json")
if options:
    converted = wide_to_long(read_table(raw, name), options)
    d3.download_button("series as long CSV", converted.to_csv(index=False),
                       file_name="series_long.csv", mime="text/csv",
                       help="the converted table in the data-contract format")
