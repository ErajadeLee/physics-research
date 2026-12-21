"""Build the standalone Physics Research skill without model runs or local settings."""
import argparse
from hashlib import sha256
from pathlib import Path
import sys
import zipfile


ROOT = Path(__file__).resolve().parents[1]
SKILL = ROOT / "skills" / "physics-research"
SUITE = "scripts/suite/"
sys.path.insert(0, str(ROOT))
from physics_dispatch.release import MODULES, VERSION

DEFAULT = ROOT / "dist" / f"PhysicsResearch-Codex-{VERSION}.zip"


def files():
    for name in ("SKILL.md", "agents/openai.yaml", "scripts/physics.ps1", "scripts/physics.py"):
        yield name, SKILL / name
    for name in ("run_physics.ps1", "requirements.txt", "LICENSING.md", "THIRD_PARTY.md", "AGENTS.md",
                 "model_analysis/requirements-spectrum.txt", "benchmarks/suite_v019/study.py"):
        yield SUITE + name, ROOT / name
    for name in MODULES:
        for path in sorted((ROOT / name).rglob("*"), key=lambda p: p.as_posix()):
            rel = path.relative_to(ROOT)
            if not path.is_file() or path.is_symlink() or {"_build", "__pycache__"}.intersection(rel.parts):
                continue
            if path.name == "BundledFiniteGroups.json":
                continue
            if (path.suffix in (".py", ".md", ".c", ".h") or
                    rel.as_posix() == "physics_core/data/StandardModel.json" or
                    (path.suffix == ".json" and rel.parts[1] == "examples")):
                yield SUITE + rel.as_posix(), path


def build(target):
    rows = list(files())
    if len(rows) != len({name.casefold() for name, _ in rows}):
        raise ValueError("Duplicate archive entries.")
    for _, source in rows:
        if not source.resolve(strict=True).is_relative_to(ROOT):
            raise ValueError("File outside project.")
    target.parent.mkdir(parents=True, exist_ok=True)
    with zipfile.ZipFile(target, "x") as archive:
        for name, source in rows:
            meta = zipfile.ZipInfo("physics-research/" + name, (2026, 1, 1, 0, 0, 0))
            meta.create_system = 3
            meta.external_attr = 0o100644 << 16
            data = source.read_bytes().replace(b"\r\n", b"\n")
            archive.writestr(meta, data, compress_type=zipfile.ZIP_DEFLATED)
    with zipfile.ZipFile(target) as archive:
        invalid = archive.testzip()
        if invalid:
            raise ValueError("Bad archive member " + invalid)
    return dict(path=str(target.resolve()), files=len(rows), bytes=target.stat().st_size,
                sha256=sha256(target.read_bytes()).hexdigest())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=DEFAULT, help="Use a new archive path.")
    print(build(parser.parse_args().out))
