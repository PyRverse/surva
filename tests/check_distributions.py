"""Inspect a local build and exercise each artifact in its own clean environment."""

import argparse
import hashlib
import json
import os
import re
import subprocess
import tarfile
import tempfile
import tomllib
import venv
import zipfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
PROJECT = tomllib.loads((ROOT / "pyproject.toml").read_text())["project"]
VERSION = PROJECT["version"]
BASE = f"surva-{VERSION}"
LICENSES = {"LICENSE", "NOTICE.md", "LICENSES/Artistic-2.0.txt", "LICENSES/GPL-2.0.txt"}
LOCAL_PATH = re.compile(
    rb"(?i)(?:/(?:Users|home|private/tmp|tmp|var/folders)/|[a-z]:[\\/]Users[\\/])"
)


def expected_files(wheel: bool) -> dict[str, Path | None]:
    """Map archive names to source files. Only build metadata is generated."""
    modules = list((ROOT / "src/surva").rglob("*.py"))
    if wheel:
        info = f"{BASE}.dist-info"
        return {
            **{p.relative_to(ROOT / "src").as_posix(): p for p in modules},
            **{f"{info}/licenses/{name}": ROOT / name for name in LICENSES},
            **{f"{info}/{name}": None for name in ("METADATA", "WHEEL", "RECORD")},
        }

    # Only the documented synthetic data belong in the source distribution.
    report = json.loads((ROOT / "docs/validation-results.json").read_text())
    names = LICENSES | {
        ".gitattributes",
        ".gitignore",
        ".github/workflows/release.yml",
        ".github/workflows/tests.yml",
        "CHANGELOG.md",
        "CITATION.cff",
        "CONTRIBUTING.md",
        "README.md",
        "pyproject.toml",
        "docs/validation-results.json",
        "reference/stress.R",
        "reference/stress.py",
        "reference/stress_spectrum.R",
        "reference/stress_spectrum.py",
        "docs/stress-spectrum.csv",
        "reference/trace_low.py",
        "reference/ties.R",
        "reference/ties.py",
        "reference/projection_controls.py",
        "docs/ties.csv",
        "docs/ties-rounds.csv",
        "docs/ties-controls.json",
        "tests/fixtures/ties.json",
        "docs/low-trace.csv",
        "docs/stress.csv",
        "docs/stress-0.1.0rc2.csv",
        "examples/quickstart.py",
        "reference/generate.R",
        "reference/check_bladder.R",
        "reference/check_inputs.py",
        "reference/measure.py",
        "reference/automatic.R",
        "reference/measure_automatic.py",
        "docs/automatic-results.json",
        "reference/bladder.R",
        "reference/bladder.py",
        "docs/bladder-results.json",
        "reference/combat.R",
        "reference/combat_bladder.R",
        "reference/combat_bladder.py",
        "reference/combat_speed.R",
        "reference/combat_speed.py",
        "reference/combat_underflow.R",
        "tests/fixtures/combat_underflow.json",
        "docs/combat-results.json",
        "reference/smoothing.R",
        "reference/smoothing.py",
        "reference/speed.py",
        "docs/rerun-2026-12-23.json",
        "docs/bioc-3.24-results.json",
        "docs/public-data-results.json",
        "docs/real-effects-results.json",
        "docs/real-effects-iterations.json",
        "docs/real-effects-96.json",
        "docs/real-effects-rerun.json",
        "docs/real-effects-iterations-rerun.json",
        "docs/real-effects-96-rerun.json",
        "docs/negative-density-results.json",
        "docs/constructed-density-results.json",
        "docs/zero-weights-results.json",
        "docs/bioc-3.24-rerun.json",
        "docs/combatseq-rerun.json",
        "docs/public-data-rerun.json",
        "reference/negative_density.R",
        "reference/negative_density.py",
        "reference/zero_weights.R",
        "reference/zero_weights.py",
        "reference/edger_dispersions.R",
        "tests/fixtures/negative_density.json",
        "reference/bioc324.py",
        "reference/public_data.R",
        "reference/public_data.py",
        "reference/real_effects.R",
        "reference/real_effects.py",
        "reference/real_effects_iterations.py",
        "reference/real_effects_96.py",
        "reference/edger_constant.R",
        "docs/stress-2026-12-23.csv",
        "docs/ties-2026-12-23.csv",
        "tests/fixtures/smoothing.json",
        "reference/fsva.R",
        "reference/fsva_bladder.R",
        "reference/fsva_bladder.py",
        "tests/fixtures/fsva.json",
        "docs/fsva-results.json",
        "reference/false_positives.R",
        "reference/false_positives.py",
        "docs/false-positives-results.json",
        "docs/false-positives-rerun.json",
        "docs/false-positives-orders.json",
        "reference/false_positives_orders.R",
        "reference/false_positives_orders.py",
        "reference/combatseq.R",
        "reference/combatseq_record.R",
        "reference/combatseq_griffith.R",
        "reference/combatseq_second.R",
        "reference/combatseq_compare.py",
        "reference/combatseq_speed.R",
        "reference/combatseq_speed.py",
        "docs/combatseq-results.json",
        "docs/combatseq-results-2.json",
    }
    automatic = json.loads((ROOT / "docs/automatic-results.json").read_text())
    combat = json.loads((ROOT / "docs/combat-results.json").read_text())
    combatseq = json.loads((ROOT / "docs/combatseq-results-2.json").read_text())
    digests = {
        **report["fixture_sha256"], **automatic["fixture_sha256"], **combat["fixture_sha256"],
        **combatseq["fixture_sha256"]
    }
    for name, digest in digests.items():
        fixture = f"tests/fixtures/{name}"
        if hashlib.sha256((ROOT / fixture).read_bytes()).hexdigest() != digest:
            raise ValueError(f"Fixture differs from the validation report: {name}")
        names.add(fixture)
    files = [ROOT / name for name in names] + modules
    files.extend(ROOT.glob("docs/*.md"))
    files.extend(ROOT.glob("tests/*.py"))
    return {
        f"{BASE}/PKG-INFO": None,
        **{f"{BASE}/{p.relative_to(ROOT).as_posix()}": p for p in files},
    }


def check_contents(contents: dict[str, bytes], expected: dict[str, Path | None]) -> None:
    if contents.keys() != expected.keys():
        missing = sorted(expected.keys() - contents.keys())
        extra = sorted(contents.keys() - expected.keys())
        raise ValueError(f"Missing files: {missing}, unexpected files: {extra}")
    for name, source in expected.items():
        data = contents[name]
        if LOCAL_PATH.search(data) or bytes(ROOT) in data:
            raise ValueError(f"Machine-specific path in {name}")
        if source is not None and data != source.read_bytes():
            raise ValueError(f"Content differs from checkout: {name}")


def inspect_archive(path: Path) -> None:
    wheel = path.suffix == ".whl"
    if wheel:
        with zipfile.ZipFile(path) as archive:
            contents = {item.filename: archive.read(item) for item in archive.infolist()}
            if len(contents) != len(archive.infolist()):
                raise ValueError("Duplicate wheel entry")
    else:
        with tarfile.open(path) as archive:
            contents = {}
            for item in archive:
                if not item.isfile() or item.name in contents:
                    raise ValueError(f"Unexpected archive entry: {item.name}")
                contents[item.name] = archive.extractfile(item).read()
    check_contents(contents, expected_files(wheel))
    print(f"Verified {len(contents)} files in {path.name}", flush=True)


def smoke_test(path: Path, pins: list[str]) -> None:
    with tempfile.TemporaryDirectory() as tmp:
        env = Path(tmp) / "env"
        venv.create(env, with_pip=True)
        python = env / ("Scripts/python.exe" if os.name == "nt" else "bin/python")
        subprocess.run([python, "-Im", "pip", "install", path, *pins], cwd=tmp, check=True)
        subprocess.run([python, "-Im", "pip", "check"], cwd=tmp, check=True)
        subprocess.run([python, "-I", ROOT / "tests/installed.py", VERSION], cwd=tmp, check=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--minimum", action="store_true", help="Pin the declared dependency floors")
    args = parser.parse_args()
    pins = []
    if args.minimum:
        for requirement in PROJECT["dependencies"]:
            floor = re.fullmatch(r"([\w.-]+)>=([\d.]+)(?:,<\d+)?", requirement)
            if not floor:
                raise ValueError(f"Expected a simple dependency floor: {requirement}")
            pins.append(f"{floor[1]}=={floor[2]}")
    for suffix in ("-py3-none-any.whl", ".tar.gz"):
        artifact = ROOT / "dist" / (BASE + suffix)
        inspect_archive(artifact)
        smoke_test(artifact, pins)
