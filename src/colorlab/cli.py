"""Command line: ``colorlab analyze series.csv --out results/``."""

from __future__ import annotations

import argparse
import sys
from dataclasses import asdict
from pathlib import Path

from .analysis import (LOW_EYE_SENSITIVITY, Uncertainty, compare, compute, cycle_variation,
                       cycle_variation_summary, hysteresis_pairs, hysteresis_summary,
                       percent_of_peak, profile_check, single_wavelength,
                       single_wavelength_summary, switching, switching_progress,
                       switching_summary, uncertainty, uncertainty_summary)
from .core import ILLUMINANTS, OBSERVERS, PROFILES, Settings
from .export import settings_record, write_outputs
from .importer import AXIS_COLUMNS, VALUE_COLUMNS, DataContractError
from .layouts import LAYOUTS, WideOptions, load_series, read_table, wide_to_long
from .synthetic import write_examples


def _add_input_options(p: argparse.ArgumentParser) -> None:
    p.add_argument("file", help="CSV or Excel file")
    p.add_argument("--layout", choices=LAYOUTS, default="long",
                   help="long (data contract), shared (one wavelength column) or pairs "
                        "(wavelength/value column pairs)")
    p.add_argument("--unit", choices=sorted({u for us in VALUE_COLUMNS.values() for u in us}),
                   help="unit of the values in a wide table (required for wide layouts)")
    p.add_argument("--quantity", choices=tuple(VALUE_COLUMNS), default="transmittance")
    p.add_argument("--axis", choices=AXIS_COLUMNS, default="potential_V",
                   help="what the column headers of a wide table hold")
    p.add_argument("--infer-branches", action="store_true",
                   help="derive forward/reverse branches and cycles from the order of potentials")
    p.add_argument("--optical-reference", default="", help="e.g. air, 'bare ITO' (wide tables)")
    p.add_argument("--geometry", default="", help="e.g. direct, total (wide tables)")
    p.add_argument("--potential-reference", default="", help="e.g. Ag/AgCl (wide tables)")
    p.add_argument("--sheet", default=0, help="Excel sheet name or index")


def _wide_options(args) -> WideOptions | None:
    if args.layout == "long":
        return None
    return WideOptions(layout=args.layout, unit=args.unit or "", quantity=args.quantity,
                       axis=args.axis, infer_branches=args.infer_branches,
                       metadata={"optical_reference": args.optical_reference,
                                 "geometry": args.geometry,
                                 "potential_reference": args.potential_reference})


def _sheet(value):
    return int(value) if str(value).isdigit() else value


def _print_single_wavelength(s: dict, given: bool) -> None:
    how = "given" if given else "largest transmittance change from the reference"
    print()
    print(f"single wavelength vs colour at {s['wavelength_nm']:g} nm ({how}; eye sensitivity "
          f"{percent_of_peak(s['eye_sensitivity'])} of its peak):")
    if not given and s["eye_sensitivity"] < LOW_EYE_SENSITIVITY:
        print(f"note: the eye is almost blind at {s['wavelength_nm']:g} nm, so the contrast there "
              "says little about the visible change; give the absorption maximum of the film "
              "in the visible with --wavelength")
    print(f"largest |dT| = {s['max_abs_dT_percent']:.1f} %T ({s['max_dT_state']}, "
          f"dE00 = {s['dE00_at_max_dT']:.2f}); largest dE00 = {s['max_dE00']:.2f} "
          f"({s['max_dE00_state']}, dT = {s['dT_at_max_dE00']:+.1f} %T)")
    if s["same_T_pairs"]:
        print(f"{s['same_T_pairs']} pairs of states have the same T within {s['same_T_percent']:g} "
              f"%T but differ in colour by up to dE00 = {s['same_T_max_dE00']:.2f} "
              f"({s['same_T_state_a']} vs {s['same_T_state_b']})")
    else:
        print(f"no two states have the same T within {s['same_T_percent']:g} %T")
    print(f"{s['ordered_differently']} of {s['order_pairs']} pairs of states are ordered "
          "differently by |dT| and by dE00")


def _print_uncertainty(table, s: dict) -> None:
    print()
    print(f"measurement uncertainty (Monte Carlo, {s['trials']} trials, seed {s['seed']}; "
          f"noise {s['noise_percent']:g} %T, offset {s['offset_percent']:g} %T, "
          f"scale {s['scale_percent']:g} %, wavelength {s['wavelength_nm']:g} nm):")
    print(table[["state_id", "u_L*", "u_a*", "u_b*", "dE00", "dE00_low", "dE00_high",
                 "same_state_dE00_95"]].to_string(index=False, float_format=lambda v: f"{v:.3f}"))
    print(f"two measurements of one state differ by up to dE00 = "
          f"{s['same_state_dE00_95_max']:.2f} (95th percentile, {s['same_state_dE00_95_state']})")
    if "pairs_judged" in s:
        print(f"{s['pairs_within']} of {s['pairs_judged']} forward/reverse differences are within "
              "that")
    if "repeat_groups" in s:
        print(f"{s['repeat_within']} of {s['repeat_groups']} groups of repeated scans differ by no "
              "more than that")


def _print_reference_note(results, given: bool) -> None:
    """Say so when the default reference is not the first state of the series, because the
    states before it were not computed: colour differences then start from a later state."""
    if given or results.empty:
        return
    reference = results["reference_state"].iloc[0]
    first = results.sort_values("sequence")["state_id"].iloc[0]
    if not reference or reference == first:
        return
    skipped = results.loc[results["sequence"] < results.loc[
        results["state_id"] == reference, "sequence"].iloc[0], "state_id"].tolist()
    print(f"note: the reference is {reference}, the first computed state; "
          f"{', '.join(skipped)} {'was' if len(skipped) == 1 else 'were'} not computed, so "
          "colour differences start from a later state (choose one with --reference)")


def _print_switching(table, s: dict) -> None:
    print()
    print(f"switching time (t{100 * s['fraction']:g}: {100 * s['fraction']:g} % of the change "
          "from the last state before the step to the last state of the step):")
    print(table[["cycle", "from_potential_V", "potential_V", "direction", "t_T_s",
                 "t_luminous_s", "t_dE00_s", "t_settled_s"]].to_string(
        index=False, float_format=lambda v: f"{v:.2f}"))
    for direction in ("colouring", "bleaching"):
        if direction in s:
            d = s[direction]
            print(f"{direction} (median of {d['steps']}): {d['t_T_s']:.2f} s at "
                  f"{s['wavelength_nm']:g} nm, {d['t_luminous_s']:.2f} s by luminous "
                  f"transmittance, {d['t_dE00_s']:.2f} s by colour; colour within dE00 = "
                  f"{s['settled_dE00']:g} of the end after {d['t_settled_s']:.2f} s")


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(prog="colorlab", description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)

    a = sub.add_parser("analyze", help="compute XYZ, CIELAB and colour differences")
    _add_input_options(a)
    a.add_argument("--illuminant", choices=ILLUMINANTS, default="D65")
    a.add_argument("--observer", choices=tuple(OBSERVERS), default="2",
                   help="CIE 1931 2° or CIE 1964 10° standard observer")
    a.add_argument("--profile", choices=tuple(PROFILES), default="visible",
                   help="visible: 380-780 nm, 5 nm (default); full: 360-830 nm, 1 nm")
    a.add_argument("--profile-check", action="store_true",
                   help="compare the full and visible profiles for states measured densely "
                        "enough (writes profile_check.csv with --out)")
    a.add_argument("--reference", help="state_id used as reference (default: first computed state)")
    a.add_argument("--compare", nargs=2, metavar=("STATE_A", "STATE_B"),
                   help="also print the difference between two states")
    a.add_argument("--out", help="folder for coordinates.csv, hysteresis.csv, issues.csv and "
                                 "settings.json")
    a.add_argument("--figures", metavar="FORMATS",
                   help="also write publication figures to OUT/figures, e.g. svg,png or pdf "
                        "(needs matplotlib)")
    a.add_argument("--report", action="store_true",
                   help="also write OUT/report.html, a single-file report with methods, results, "
                        "data-quality notes and figures (figures need matplotlib)")
    a.add_argument("--tolerance-V", type=float, default=1e-3,
                   help="potential tolerance for pairing forward and reverse states")
    a.add_argument("--wavelength", type=float, metavar="NM",
                   help="wavelength for the single-wavelength contrast, e.g. the absorption "
                        "maximum of the film (default: where the transmittance changes most "
                        "from the reference within 380-780 nm)")
    a.add_argument("--same-t", type=float, default=1.0, metavar="PERCENT",
                   help="states whose transmittance at that wavelength differs by at most this "
                        "many percentage points count as having the same transmittance")

    sw = a.add_argument_group(
        "switching time", "for potential steps measured over time (potential_V and time_s): "
        "the time to reach a fraction of the full change, at the single wavelength, by "
        "luminous transmittance and by colour. Writes switching.csv and "
        "switching_progress.csv with --out")
    sw.add_argument("--switch-fraction", type=float, default=0.9, metavar="F",
                    help="fraction of the full change, 0.9 gives t90 (default)")
    sw.add_argument("--settled-de", type=float, default=1.0, metavar="DE00",
                    help="the colour counts as settled once it stays within this dE00 of the "
                         "end state (default 1)")
    u = a.add_argument_group(
        "measurement uncertainty", "standard uncertainties of the measured transmittance, "
        "propagated to the colour by Monte Carlo (JCGM 101:2008); give the values of your "
        "instrument and method. Writes uncertainty.csv with --out")
    u.add_argument("--u-noise", type=float, default=0.0, metavar="PERCENT",
                   help="random noise, independent at every wavelength (percentage points)")
    u.add_argument("--u-offset", type=float, default=0.0, metavar="PERCENT",
                   help="offset of a whole spectrum, e.g. zero level or stray light "
                        "(percentage points)")
    u.add_argument("--u-scale", type=float, default=0.0, metavar="PERCENT",
                   help="relative scale error of a whole spectrum, e.g. drift of the 100 %% "
                        "line (percent of T)")
    u.add_argument("--u-wavelength", type=float, default=0.0, metavar="NM",
                   help="shift of the wavelength scale, the same for every spectrum (nm)")
    u.add_argument("--mc-trials", type=int, default=10_000, metavar="N",
                   help="number of Monte Carlo trials (default 10000)")
    u.add_argument("--mc-seed", type=int, default=0, metavar="N",
                   help="random seed, for reproducible results (default 0)")

    c = sub.add_parser("convert", help="convert a wide table to the long data-contract CSV")
    _add_input_options(c)
    c.add_argument("--output", required=True, help="long-format CSV to write")

    e = sub.add_parser("examples", help="write the synthetic example series")
    e.add_argument("folder", nargs="?", default="examples")

    args = parser.parse_args(argv)
    if args.command == "examples":
        for path in write_examples(args.folder):
            print(path)
        return 0

    try:
        if args.command == "convert":
            options = _wide_options(args)
            if options is None:
                raise DataContractError("convert needs --layout shared or --layout pairs")
            wide_to_long(read_table(args.file, sheet=_sheet(args.sheet)), options).to_csv(
                args.output, index=False)
            print(f"wrote {args.output}")
            return 0
        settings = Settings(args.illuminant, OBSERVERS[args.observer], PROFILES[args.profile])
        if not 0 < args.switch_fraction < 1:
            raise DataContractError("--switch-fraction must lie between 0 and 1")
        if not args.settled_de > 0:
            raise DataContractError("--settled-de must be positive")
        try:
            u_given = Uncertainty(args.u_noise, args.u_offset, args.u_scale, args.u_wavelength,
                                  args.mc_trials, args.mc_seed)
        except ValueError as error:
            raise DataContractError(str(error)) from None
        series = load_series(args.file, options=_wide_options(args), sheet=_sheet(args.sheet),
                             profile=settings.profile)
    except DataContractError as error:
        print(f"error: {error}", file=sys.stderr)
        return 2

    results = compute(series, settings, reference=args.reference)
    print(f"# {settings.label()}")
    columns = ["sequence", "state_id", "potential_V", "time_s", "branch", "status",
               "L*", "a*", "b*", "x", "y", "luminous_T", "dE00"]
    print(results[columns].to_string(index=False, float_format=lambda v: f"{v:.3f}"))
    _print_reference_note(results, given=args.reference is not None)
    for issue in series.issues:
        print(f"{issue.level}: [{issue.state_id or '-'}] {issue.message}", file=sys.stderr)
    pairs = hysteresis_pairs(results, args.tolerance_V)
    summary = hysteresis_summary(pairs)
    repeat = cycle_variation(results, args.tolerance_V)
    repeat_summary = cycle_variation_summary(repeat)
    if repeat_summary:
        print()
        print("cycle-to-cycle variation (same branch and potential, another cycle or replicate):")
        print(repeat[["branch", "potential_V", "runs", "max_dE00", "mean_dE00"]].to_string(
            index=False, float_format=lambda v: f"{v:.3f}"))
        print(f"largest dE00 between repeats = {repeat_summary['max_dE00']:.2f} at "
              f"{repeat_summary['at_potential_V']:g} V ({repeat_summary['branch']})")
    if summary:
        print()
        print("forward vs reverse at the same potential (reverse - forward):")
        columns = ["cycle", "potential_V", "forward_state", "reverse_state", "dE00", "dEab",
                   "d_luminous_T"]
        if summary["judged"]:
            columns += ["cycle_variation_dE00", "ratio_to_cycle_variation"]
        print(pairs[columns].to_string(index=False, float_format=lambda v: f"{v:.3f}"))
        print(f"largest dE00 = {summary['max_dE00']:.2f} at {summary['at_potential_V']:g} V "
              f"(cycle {summary['cycle']}); mean {summary['mean_dE00']:.2f} over "
              f"{summary['pairs']} pairs")
        if summary["judged"]:
            print(f"{summary['exceeding']} of {summary['judged']} pairs differ by more than the "
                  "largest difference between repeats at their potential")
        else:
            print("cycle-to-cycle variation not assessed: the film was scanned only once")
    contrast = single_wavelength(series, results, args.wavelength)
    contrast_summary = single_wavelength_summary(contrast, results, args.same_t,
                                                 settings.observer)
    if contrast_summary:
        _print_single_wavelength(contrast_summary, given=args.wavelength is not None)
    elif args.wavelength is not None:
        print(f"\nsingle wavelength: no transmittance at {args.wavelength:g} nm for two or more "
              "compared states")
    switch_nm = (float(contrast["wavelength_nm"].iloc[0]) if len(contrast)
                 else args.wavelength)
    steps = switching(series, results, switch_nm, args.switch_fraction, args.settled_de,
                      args.tolerance_V)
    progress = switching_progress(series, results, switch_nm, args.tolerance_V)
    steps_summary = switching_summary(steps, args.switch_fraction, args.settled_de)
    if steps_summary:
        _print_switching(steps, steps_summary)
    u_table = (uncertainty(series, results, settings, u_given) if u_given.active
               else None)
    u_summary = (uncertainty_summary(u_table, u_given, pairs, repeat)
                 if u_table is not None else None)
    if u_summary:
        _print_uncertainty(u_table, u_summary)
    u_record = u_given.to_dict() if u_given.active else None
    check = profile_check(series, settings) if args.profile_check else None
    if check is not None:
        print()
        print("full (360-830 nm, 1 nm) vs visible (380-780 nm, 5 nm) profile:")
        if check["dE00_full_vs_visible"].notna().any():
            print(check[["state_id", "L*_full", "L*_visible", "dE00_full_vs_visible"]].dropna()
                  .to_string(index=False, float_format=lambda v: f"{v:.4f}"))
            print(f"largest dE00 between profiles = {check['dE00_full_vs_visible'].max():.4f}")
        else:
            print("no state was measured over 360-830 nm at 1 nm or finer")
    if args.compare:
        print(compare(results, *args.compare))
    for flag, given in (("--figures", args.figures), ("--report", args.report)):
        if given and not args.out:
            print(f"error: {flag} needs --out", file=sys.stderr)
            return 2
    if args.out:
        options = _wide_options(args)
        for path in write_outputs(args.out, series, settings, results, input_path=args.file,
                                  import_options=asdict(options) if options else None,
                                  uncertainty=u_record):
            print(f"wrote {path}")
        if check is not None:
            path = Path(args.out) / "profile_check.csv"
            check.to_csv(path, index=False, float_format="%.6f")
            print(f"wrote {path}")
        if not pairs.empty:
            path = Path(args.out) / "hysteresis.csv"
            pairs.to_csv(path, index=False, float_format="%.6f")
            print(f"wrote {path}")
        if not contrast.empty:
            path = Path(args.out) / "single_wavelength.csv"
            contrast.to_csv(path, index=False, float_format="%.6f")
            print(f"wrote {path}")
        if not steps.empty:
            for name, table in (("switching.csv", steps), ("switching_progress.csv", progress)):
                path = Path(args.out) / name
                table.to_csv(path, index=False, float_format="%.6f")
                print(f"wrote {path}")
        if u_table is not None and not u_table.empty:
            path = Path(args.out) / "uncertainty.csv"
            u_table.to_csv(path, index=False, float_format="%.6f")
            print(f"wrote {path}")
        if not repeat.empty:
            path = Path(args.out) / "cycle_variation.csv"
            repeat.to_csv(path, index=False, float_format="%.6f")
            print(f"wrote {path}")
        if args.figures:
            from .figures import write_all
            formats = tuple(f.strip().lower() for f in args.figures.split(",") if f.strip())
            for path in write_all(Path(args.out) / "figures", series, results, settings, pairs,
                                  formats, contrast=contrast, uncertainty=u_table,
                                  progress=progress, fraction=args.switch_fraction):
                print(f"wrote {path}")
        if args.report:
            from .report import write_report
            record = settings_record(series, settings, results, input_path=args.file,
                                     import_options=asdict(options) if options else None,
                                     uncertainty=u_record)
            path = write_report(Path(args.out) / "report.html", series, settings, results,
                                record=record, pairs=pairs, check=check, repeat=repeat,
                                contrast=contrast, same_T_percent=args.same_t,
                                uncertainty=u_table, switching=steps,
                                progress=progress, switch_fraction=args.switch_fraction,
                                settled_dE00=args.settled_de,
                                wavelength_given=args.wavelength is not None,
                                tolerance_V=args.tolerance_V)
            print(f"wrote {path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
