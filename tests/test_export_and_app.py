import json
from pathlib import Path

import pytest

from colorlab.analysis import compute
from colorlab.cli import main
from colorlab.core import Settings
from colorlab.export import write_outputs
from colorlab.importer import read_series
from colorlab.synthetic import same_at_550, write_examples

ROOT = Path(__file__).resolve().parent.parent


def test_outputs_are_reproducible_and_track_the_input(tmp_path):
    csv = tmp_path / "series.csv"
    same_at_550().to_csv(csv, index=False)
    before = csv.read_bytes()

    def run(out):
        series = read_series(csv)
        write_outputs(out, series, Settings(), compute(series), input_path=csv)
        return (out / "coordinates.csv").read_text(), json.loads((out / "settings.json").read_text())

    coords_1, settings_1 = run(tmp_path / "run1")
    coords_2, settings_2 = run(tmp_path / "run2")
    assert coords_1 == coords_2 and settings_1 == settings_2
    assert csv.read_bytes() == before  # the input file is never modified

    df = same_at_550()
    df.loc[0, "transmittance"] += 0.1
    df.to_csv(csv, index=False)
    coords_3, settings_3 = run(tmp_path / "run3")
    assert settings_3["input"]["sha256"] != settings_1["input"]["sha256"]
    assert coords_3 != coords_1
    assert settings_1["settings"]["illuminant"] == "D65"
    assert settings_1["settings"]["colour_science_version"]


def test_cli_analyze(tmp_path, capsys):
    write_examples(tmp_path)
    assert main(["analyze", str(tmp_path / "same_at_550nm.csv"), "--out", str(tmp_path / "o")]) == 0
    assert "18.82" in capsys.readouterr().out
    assert (tmp_path / "o" / "settings.json").exists()


def test_committed_examples_are_current(tmp_path):
    write_examples(tmp_path)
    generated = list(tmp_path.rglob("*.csv"))
    assert len(generated) == 7
    for path in generated:
        name = path.relative_to(tmp_path).as_posix()
        committed = ROOT / "examples" / name
        assert committed.exists(), f"run `python -m colorlab examples` to create {name}"
        assert committed.read_text(encoding="utf-8") == path.read_text(encoding="utf-8"), \
            f"examples/{name} is stale"


def test_streamlit_app_runs():
    testing = pytest.importorskip("streamlit.testing.v1")
    pytest.importorskip("plotly")
    app = testing.AppTest.from_file(str(ROOT / "app" / "streamlit_app.py"), default_timeout=60)
    app.run()
    assert not app.exception
    assert app.title[0].value == "ColorLab"
    assert app.sidebar.selectbox[0].value == "hysteresis_scan.csv"
    assert any("Whether this exceeds" in m.value for m in app.markdown)


def test_streamlit_app_shows_cycle_variation():
    testing = pytest.importorskip("streamlit.testing.v1")
    pytest.importorskip("plotly")
    app = testing.AppTest.from_file(str(ROOT / "app" / "streamlit_app.py"), default_timeout=60)
    app.run()
    app.sidebar.selectbox[0].select("hysteresis_scan_3cycles.csv").run()
    assert not app.exception
    assert any("In 12 of 12 pairs" in m.value for m in app.markdown)
    assert any(e.label.startswith("Cycle-to-cycle variation: 9 potentials") for e in app.expander)


def test_readme_animation_script_runs(tmp_path):
    pytest.importorskip("matplotlib")
    import importlib.util

    spec = importlib.util.spec_from_file_location("make_animation", ROOT / "docs" / "make_animation.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    from PIL import Image

    with Image.open(module.main(tmp_path / "scan.gif")) as gif:
        assert gif.n_frames == 33 and gif.info["loop"] == 0
