"""Check the local Git index, wheel, skill and optional source archive."""
import argparse
from hashlib import sha256
import json
from pathlib import Path, PurePosixPath
import re
import subprocess
import sys
from zipfile import ZipFile

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from tools.package_physics_skill import MODULES, VERSION, files
from physics_core.finite import CATALOG_SHA256


def require(ok, message):
    if not ok:
        raise ValueError(message)


def git(*args):
    return subprocess.check_output(["git", *args], cwd=ROOT)


def safe(name, data):
    path = PurePosixPath(name)
    forbidden = {".git", ".codex", ".agents", ".env", "dependencies", "research", "runs",
                 "__pycache__", "_build", ".venv", "releases", "uvbuilder-main", "bundledfinitegroups.json"}
    require(not path.is_absolute() and ".." not in path.parts and "\\" not in name and ":" not in name,
            f"Unexpected path {name}")
    require(not forbidden.intersection(name.lower().split("/")), f"Local data in {name}")
    require(path.suffix.lower() not in {".pyc", ".dll", ".so", ".pyd", ".exe", ".zip", ".whl", ".log"},
            f"Build output in {name}")
    require(sha256(data).hexdigest() != CATALOG_SHA256, f"External data in {name}")
    if path.suffix.lower() == ".json":
        require(b"UVBuilderFiniteGroupBundle-v1" not in data, f"Third-party catalog in {name}")


def check_index():
    require(Path(git("rev-parse", "--show-toplevel").decode().strip()).resolve() == ROOT,
            "Run from a dedicated repository.")
    git("diff", "--exit-code", "--quiet")
    tracked = set(git("ls-files", "--cached", "-z").decode("utf8").split("\0")) - {""}
    roots = set(MODULES) | {".github", "tools", "tests", "skills", "benchmarks", "docs", "examples"}
    top_files = {"AGENTS.md", "LICENSING.md", "THIRD_PARTY.md", "README.md", "README.zh-CN.md",
                 "CONTRIBUTING.md", ".gitattributes", ".gitignore", "run_physics.ps1",
                 "pyproject.toml", "requirements.txt"}
    require(top_files <= tracked, "Stage the distribution documents and project files first.")
    for name in tracked:
        source = ROOT / name
        require(name in top_files or name.split("/")[0] in roots, f"Check project boundary: {name}")
        require(source.is_file() and not source.is_symlink() and source.resolve().is_relative_to(ROOT),
                f"Unexpected Git entry {name}")
        content = source.read_bytes()
        safe(name, content)
        if name.endswith(".md"):
            for link in re.findall(r"\]\(([^)\s]+)\)", content.decode("utf8")):
                if not link.startswith(("http:", "https:", "#", "mailto:")):
                    target = (source.parent / link.split("#")[0]).resolve()
                    require(target.is_relative_to(ROOT) and target.relative_to(ROOT).as_posix() in tracked,
                            f"Broken link {link} in {name}")
    return tracked


def inspect(path, expected, metadata=None, *, source=False):
    with ZipFile(path) as z:
        names = z.namelist()
        require(z.testzip() is None and len(names) == len(set(n.casefold() for n in names)), f"Bad ZIP {path}")
        directories = {str(p) + "/" for n in expected for p in PurePosixPath(n).parents} if source else set()
        for name in names:
            data = z.read(name)
            safe(name, data)
            if name in directories and not data:
                continue
            if metadata and name.startswith(metadata):
                continue
            require(name in expected, f"Unreviewed archive entry {name}")
            require(data.replace(b"\r\n", b"\n") == expected[name].read_bytes().replace(b"\r\n", b"\n"),
                    f"Stale archive entry {name}")
        require(set(expected) <= set(names), f"Missing files in {path.name}: {set(expected) - set(names)}")
        if metadata:
            require(f"Version: {VERSION}" in z.read(metadata + "METADATA").decode("utf8"), "Wrong version")
    return dict(file=path.name, files=sum(not n.endswith("/") for n in names),
                sha256=sha256(path.read_bytes()).hexdigest())


def check(directory):
    tracked = check_index()
    payload = dict(files())
    for file in payload.values():
        require(file.relative_to(ROOT).as_posix() in tracked, f"Untracked input {file.name}")
    skill = {"physics-research/" + key: file for key, file in payload.items()}
    wheel = {file.relative_to(ROOT).as_posix(): file for file in payload.values()
             if file.relative_to(ROOT).parts[0] in MODULES}
    prefix = f"physics_research_suite-{VERSION}"
    for doc in ("LICENSING.md", "THIRD_PARTY.md"):
        wheel[f"{prefix}.data/data/share/physics-research/{doc}"] = ROOT / doc
    result = dict(status="checked", tracked=len(tracked),
                  skill=inspect(directory / f"PhysicsResearch-Codex-{VERSION}.zip", skill),
                  wheel=inspect(directory / f"{prefix}-py3-none-any.whl", wheel, prefix + ".dist-info/"))
    archive = directory / f"PhysicsResearch-{VERSION}-source.zip"
    if archive.exists():
        sources = {"physics-research/" + name: ROOT / name for name in tracked}
        result["source"] = inspect(archive, sources, source=True)
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--dist", type=Path, default=ROOT / "dist")
    print(json.dumps(check(parser.parse_args().dist), indent=2))
