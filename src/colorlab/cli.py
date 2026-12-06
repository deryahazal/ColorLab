"""Command line: ``colorlab analyze series.csv --out results/``."""

from __future__ import annotations

import argparse
import sys
from dataclasses import asdict
from pathlib import Path

from .analysis import (compare, compute, hysteresis_pairs, hysteresis_summary, profile_check,
                       cycle_variation, cycle_variation_summary)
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
                                  import_options=asdict(options) if options else None):
            print(f"wrote {path}")
        if check is not None:
            path = Path(args.out) / "profile_check.csv"
            check.to_csv(path, index=False, float_format="%.6f")
            print(f"wrote {path}")
        if not pairs.empty:
            path = Path(args.out) / "hysteresis.csv"
            pairs.to_csv(path, index=False, float_format="%.6f")
            print(f"wrote {path}")
        if not repeat.empty:
            path = Path(args.out) / "cycle_variation.csv"
            repeat.to_csv(path, index=False, float_format="%.6f")
            print(f"wrote {path}")
        if args.figures:
            from .figures import write_all
            formats = tuple(f.strip().lower() for f in args.figures.split(",") if f.strip())
            for path in write_all(Path(args.out) / "figures", series, results, settings, pairs,
                                  formats):
                print(f"wrote {path}")
        if args.report:
            from .report import write_report
            record = settings_record(series, settings, results, input_path=args.file,
                                     import_options=asdict(options) if options else None)
            path = write_report(Path(args.out) / "report.html", series, settings, results,
                                record=record, pairs=pairs, check=check, repeat=repeat,
                                tolerance_V=args.tolerance_V)
            print(f"wrote {path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
