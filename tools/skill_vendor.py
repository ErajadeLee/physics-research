# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Select and verify the two pure-Python libraries included only in the skill."""
from hashlib import sha256
from importlib.metadata import distribution, PackageNotFoundError
from pathlib import Path


VENDOR = "scripts/vendor/"
# Reference digests were computed from the original wheels in skill-requirements.txt.
# Keep the package trees, data, notices and import metadata, excluding installation
# records, console entry points and files outside the two libraries.
LIBRARIES = {
    "sympy": ("1.14.0", "30b391affb57a73331fdfc7346fc8efe7e120f730d169fe52989adcb3d32cb5f",
              ("licenses/AUTHORS", "licenses/LICENSE")),
    "mpmath": ("1.3.0", "b354dd3114c34e09c2a970eec0c3232c942d58b603ace266b613f36727d283de",
               ("LICENSE",)),
}
SETUP = ("In the build environment run python -m pip install --only-binary=:all: "
         "--no-deps --require-hashes -r tools/skill-requirements.txt")


def verify_vendor(entries):
    """Accept only the exact reviewed relative paths and bytes, including licenses."""
    remaining = set(entries)
    for name, (version, expected, notices) in LIBRARIES.items():
        info = f"{name}-{version}.dist-info/"
        paths = {p for p in remaining if p.startswith((name + "/", info))}
        if not all(info + leaf in paths for leaf in notices):
            raise ValueError(f"Missing bundled {name} notices.")
        digest = sha256()
        for path in sorted(paths):
            digest.update(path.encode("utf8") + b"\0" + sha256(entries[path]).digest())
        if digest.hexdigest() != expected:
            raise ValueError(f"Unexpected bundled {name} {version} content. {SETUP}")
        remaining.difference_update(paths)
    if remaining:
        raise ValueError(f"Unexpected vendor entry {min(remaining)}")


def vendor_files():
    """Read once and verify before creating an output file. Never run pip here."""
    entries = {}
    for name, (version, _, notices) in LIBRARIES.items():
        try:
            dist = distribution(name)
        except PackageNotFoundError as exc:
            raise ValueError(f"Missing build dependency {name}. {SETUP}") from exc
        if dist.version != version:
            raise ValueError(f"Expected {name} {version} for the skill. {SETUP}")
        base = Path(dist.locate_file("")).resolve()
        info = base / f"{name}-{version}.dist-info"
        paths = [info / leaf for leaf in ("METADATA", "WHEEL", "top_level.txt", *notices)]
        paths.extend(p for p in (base / name).rglob("*")
                     if "__pycache__" not in p.parts and p.suffix != ".pyc" and p.is_file())
        for path in paths:
            if not path.is_file() or path.is_symlink() or not path.resolve().is_relative_to(base):
                raise ValueError(f"Invalid build dependency file {path.name}. {SETUP}")
            entries[path.relative_to(base).as_posix()] = path.read_bytes()
    verify_vendor(entries)
    return {VENDOR + path: entries[path] for path in sorted(entries)}
