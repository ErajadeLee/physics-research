# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Check the local Git index, wheel, skill and optional source archive."""
import argparse
from email.parser import BytesHeaderParser
from hashlib import sha256
import json
from pathlib import Path, PurePosixPath
import posixpath
import re
import subprocess
import sys
from zipfile import ZipFile

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from tools.package_physics_skill import CATALOG, EXAMPLES, MODULES, SUITE, VERSION, files
from tools.skill_vendor import VENDOR, verify_vendor
from physics_core.finite import CATALOG_SHA256

SNAPSHOT_NOTICE = "LicenseRef-UVBuilder-Snapshot.txt"
LICENSE_EXPRESSION = "Apache-2.0 AND LicenseRef-UVBuilder-Snapshot"
LICENSE_FILES = {"LICENSE", "NOTICE", "LICENSING.md", "THIRD_PARTY.md", SNAPSHOT_NOTICE}
# https://www.apache.org/licenses/LICENSE-2.0.txt with LF line endings.
LICENSE_SHA256 = "cfc7749b96f63bd31c3c42b5c471bf756814053e847c10f3eb003417bc523d30"
AUTHOR = "Shi-Yu Li"


def require(ok, message):
    if not ok:
        raise ValueError(message)


def git(*args):
    return subprocess.check_output(["git", *args], cwd=ROOT)


def safe(name, data, catalog_path=CATALOG):
    path = PurePosixPath(name)
    forbidden = {".git", ".codex", ".agents", ".env", "dependencies", "research", "runs",
                 "__pycache__", "_build", ".venv", "releases", "uvbuilder-main", "bundledfinitegroups.json"}
    require(not path.is_absolute() and ".." not in path.parts and "\\" not in name and ":" not in name,
            f"Unexpected path {name}")
    if name == catalog_path:
        require(sha256(data).hexdigest() == CATALOG_SHA256, f"UVBuilder catalog SHA-256 mismatch in {name}")
        return
    require(not forbidden.intersection(name.lower().split("/")), f"Local data in {name}")
    require(path.suffix.lower() not in {".pyc", ".dll", ".so", ".pyd", ".exe", ".zip", ".whl", ".log"},
            f"Build output in {name}")
    require(sha256(data).hexdigest() != CATALOG_SHA256, f"Duplicate catalog in {name}")
    if path.suffix.lower() == ".json":
        require(b"UVBuilderFiniteGroupBundle-v1" not in data, f"Third-party catalog in {name}")


def check_index(*, worktree=False):
    require(Path(git("rev-parse", "--show-toplevel").decode().strip()).resolve() == ROOT,
            "Run from a dedicated repository.")
    options = ["--cached"]
    if worktree:
        options.extend(("--others", "--exclude-standard"))
    else:
        git("diff", "--exit-code", "--quiet")
    tracked = set(git("ls-files", *options, "-z").decode("utf8").split("\0")) - {""}
    roots = set(MODULES) | {".github", "tools", "tests", "skills", "benchmarks", "docs", "examples"}
    top_files = {*LICENSE_FILES, "CITATION.cff", "AGENTS.md", "README.md", "README.zh-CN.md",
                 "CONTRIBUTING.md", ".gitattributes", ".gitignore", "run_physics.ps1",
                 "pyproject.toml", "requirements.txt"}
    require(top_files <= tracked, "Stage the distribution documents and project files first.")
    require({CATALOG, "physics_core/data/PROVENANCE.md"} <= tracked, "Missing UVBuilder data or provenance.")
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
    license_text = (ROOT / "LICENSE").read_bytes().replace(b"\r\n", b"\n")
    require(sha256(license_text).hexdigest() == LICENSE_SHA256, "Expected the Apache License 2.0 text")
    require(f"Copyright 2026 {AUTHOR}" in (ROOT / "NOTICE").read_text(encoding="utf8").splitlines(),
            "Check copyright attribution in NOTICE")
    require(CATALOG_SHA256 in (ROOT / SNAPSHOT_NOTICE).read_text(encoding="utf8"),
            "Snapshot terms must identify the bundled catalog")
    for name in ("README.md", "README.zh-CN.md", "skills/physics-research/README.md", "CITATION.cff"):
        require(VERSION in (ROOT / name).read_text(encoding="utf8"), f"Stale version in {name}")
    return tracked


def check_metadata(data):
    headers = BytesHeaderParser().parsebytes(data)
    for key, value in (("Name", "physics-research-suite"), ("Version", VERSION), ("Author", AUTHOR),
                       ("Requires-Python", ">=3.10"), ("License-Expression", LICENSE_EXPRESSION)):
        require(headers.get_all(key) == [value], f"Expected wheel metadata {key}: {value}")
    require(sorted(headers.get_all("License-File", [])) == sorted(LICENSE_FILES),
            "Wrong License-File declarations in wheel metadata")
    # These three requirements are simple bounds. Build backends may reorder them.
    def bounds(text):
        match = re.fullmatch(r"([a-z]+)([<>=,.0-9]+)", text.replace(" ", ""))
        require(match, f"Unexpected dependency specification {text}")
        return match[1], sorted(match[2].split(","))

    required = (ROOT / "requirements.txt").read_text(encoding="utf8").splitlines()
    require(sorted(map(bounds, headers.get_all("Requires-Dist", []))) ==
            sorted(bounds(row) for row in required if row.strip()), "Unexpected wheel dependencies")
    description = data.replace(b"\r\n", b"\n").partition(b"\n\n")[2].decode("utf8")
    require(description.strip() == (ROOT / "README.md").read_text(encoding="utf8").strip(),
            "Wheel description differs from README.md")


def inspect(path, expected, metadata=None, *, source=False, catalog_path=CATALOG, skill=False):
    with ZipFile(path) as z:
        names = z.namelist()
        members = set(names)
        require(z.testzip() is None and len(names) == len(set(n.casefold() for n in names)), f"Bad ZIP {path}")
        directories = {str(p) + "/" for n in expected for p in PurePosixPath(n).parents} if source else set()
        vendor = {}
        prefix = "physics-research/" + VENDOR
        for name in names:
            data = z.read(name)
            safe(name, data, catalog_path)
            if skill and name.startswith(prefix):
                vendor[name[len(prefix):]] = data
                continue
            if name in directories and not data:
                continue
            if metadata and name.startswith(metadata) and not name.startswith(metadata + "licenses/"):
                continue
            require(name in expected, f"Unreviewed archive entry {name}")
            if name.endswith(".md"):
                for link in re.findall(r"\]\(([^)\s]+)\)", data.decode("utf8")):
                    if not link.startswith(("http:", "https:", "#", "mailto:")):
                        target = posixpath.normpath(posixpath.join(posixpath.dirname(name), link.split("#")[0]))
                        require(target in members, f"Broken archive link {link} in {name}")
            require(data.replace(b"\r\n", b"\n") == expected[name].read_bytes().replace(b"\r\n", b"\n"),
                    f"Stale archive entry {name}")
        require(set(expected) <= set(names), f"Missing files in {path.name}: {set(expected) - set(names)}")
        if skill:
            verify_vendor(vendor)
        if metadata:
            check_metadata(z.read(metadata + "METADATA"))
    return dict(file=path.name, files=sum(not n.endswith("/") for n in names),
                sha256=sha256(path.read_bytes()).hexdigest())


def check(directory, *, worktree=False):
    tracked = check_index(worktree=worktree)
    payload = dict(files())
    for file in payload.values():
        require(file.relative_to(ROOT).as_posix() in tracked, f"Untracked input {file.name}")
    skill = {"physics-research/" + key: file for key, file in payload.items()}
    for item in ("README.md", "SKILL.md", "agents/openai.yaml", "scripts/physics.py",
                 "scripts/physics.ps1", "scripts/physics.sh", *(SUITE + "examples/" + n for n in EXAMPLES)):
        require(item in payload, f"Missing skill entry point or guide: {item}")
    for item in (CATALOG, "physics_core/data/PROVENANCE.md"):
        require(payload.get(SUITE + item) == ROOT / item, f"Missing packaged resource {item}")
    for doc in (*LICENSE_FILES, "CITATION.cff"):
        require(payload.get("scripts/suite/" + doc) == ROOT / doc, f"Missing skill document {doc}")
    wheel = {file.relative_to(ROOT).as_posix(): file for file in payload.values()
             if file.relative_to(ROOT).parts[0] in MODULES}
    prefix = f"physics_research_suite-{VERSION}"
    for doc in LICENSE_FILES:
        wheel[f"{prefix}.dist-info/licenses/{doc}"] = ROOT / doc
    wheel[f"{prefix}.data/data/share/physics-research/CITATION.cff"] = ROOT / "CITATION.cff"
    for name in EXAMPLES:
        wheel[f"{prefix}.data/data/share/physics-research/examples/{name}"] = ROOT / "examples" / name
    result = dict(status="checked", comparison="worktree" if worktree else "index", files=len(tracked),
                  skill=inspect(directory / f"PhysicsResearch-Codex-{VERSION}.zip", skill, skill=True,
                                catalog_path="physics-research/" + SUITE + CATALOG),
                  wheel=inspect(directory / f"{prefix}-py3-none-any.whl", wheel, prefix + ".dist-info/"))
    archive = directory / f"PhysicsResearch-{VERSION}-source.zip"
    if archive.exists():
        sources = {"physics-research/" + name: ROOT / name for name in tracked}
        result["source"] = inspect(archive, sources, source=True, catalog_path="physics-research/" + CATALOG)
    if not worktree:
        result["tracked"] = len(tracked)
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--dist", type=Path, default=ROOT / "dist")
    parser.add_argument("--worktree", action="store_true",
                        help="Preview all project files including non-ignored additions without staging them.")
    args = parser.parse_args()
    print(json.dumps(check(args.dist, worktree=args.worktree), indent=2))
