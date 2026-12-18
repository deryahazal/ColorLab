"""Write results so that a colleague can see, and repeat, what was computed."""

from __future__ import annotations

import hashlib
import json
from dataclasses import asdict
from pathlib import Path

import pandas as pd

from . import __version__
from .core import Settings
from .importer import Series


def file_sha256(path: str | Path) -> str:
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 16), b""):
            digest.update(chunk)
    return digest.hexdigest()


def settings_record(series: Series, settings: Settings, results: pd.DataFrame,
                    input_path: str | Path | None = None,
                    input_bytes: bytes | None = None, import_options: dict | None = None,
                    uncertainty: dict | None = None) -> dict:
    record = {
        "colorlab_version": __version__,
        "input": {"file": Path(input_path).name if input_path else None,
                  "sha256": (file_sha256(input_path) if input_path else
                             hashlib.sha256(input_bytes).hexdigest() if input_bytes else None),
                  "quantity": series.quantity,
                  "absorbance_conversion": "T = 10**(-A), decadic absorbance as declared"
                  if series.quantity == "absorbance" else None,
                  "import_options": import_options or {"layout": "long"}},
        "settings": settings.to_dict(),
        "reference_state": results["reference_state"].iloc[0] if len(results) else None,
        "states": {"total": int(len(results)), "computed": int((results["status"] == "ok").sum())},
        "issues": [asdict(i) for i in series.issues],
    }
    if uncertainty:
        record["uncertainty"] = uncertainty
    return record


def write_outputs(out_dir: str | Path, series: Series, settings: Settings,
                  results: pd.DataFrame, input_path: str | Path | None = None,
                  import_options: dict | None = None,
                  uncertainty: dict | None = None) -> list[Path]:
    """Write coordinates.csv, issues.csv and settings.json. Never touches the input file."""
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    paths = [out / "coordinates.csv", out / "issues.csv", out / "settings.json"]
    results.to_csv(paths[0], index=False, float_format="%.6f")
    pd.DataFrame([asdict(i) for i in series.issues],
                 columns=["level", "code", "message", "state_id", "rows"]).to_csv(paths[1], index=False)
    record = settings_record(series, settings, results, input_path, import_options=import_options,
                             uncertainty=uncertainty)
    paths[2].write_text(json.dumps(record, indent=2, default=str), encoding="utf-8")
    return paths
