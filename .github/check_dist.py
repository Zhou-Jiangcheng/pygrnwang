"""Require one source archive and a tested wheel for every supported target."""
import os
from pathlib import Path
import runpy
import sys
import tarfile
import tomllib
from zipfile import ZipFile

from packaging.utils import parse_wheel_filename


def require(ok, detail):
    if not ok:
        raise SystemExit(detail)


def main(directory):
    root = Path(__file__).resolve().parents[1]
    project = tomllib.loads((root / "pyproject.toml").read_text(encoding="utf-8"))["project"]
    version = project["version"]
    require(project["name"] == "pygrnwz", "Unexpected project name")
    package_version = runpy.run_path(str(root / "pygrnwz/__init__.py"))["__version__"]
    require(version == package_version, "Python and distribution versions differ")
    if os.getenv("GITHUB_REF_TYPE") == "tag":
        require(os.getenv("GITHUB_REF_NAME") == f"v{version}", "Tag and version differ")

    prefix = f"pygrnwz-{version}"
    source = directory / f"{prefix}.tar.gz"
    targets = ("win_amd64", "manylinux", "macosx")
    expected = {(f"cp3{i}", target) for i in range(9, 15) for target in targets}
    solvers = {"edstat2027", "qseis2027", "qssp2027"}
    resources = {"exec/TauP.jar", "java/PygrnwzTauPBatch.java", "java/LICENSE.TauP"}
    with tarfile.open(source) as archive:
        names = set(archive.getnames())
        for item in ("pyproject.toml", "THIRD_PARTY_NOTICES.md", "CHANGELOG.md",
                     "docs/index.md", "docs/zh/index.md"):
            require(f"{prefix}/{item}" in names, f"Missing {item} in source archive")
        require(not any(p.endswith((".exe", ".bin")) for p in names), "Binary in source archive")

    found = set()
    for path in directory.glob("*.whl"):
        name, release, _, tags = parse_wheel_filename(path.name)
        require(name == "pygrnwz" and str(release) == version, path.name)
        tag = next(iter(tags))
        system = next((s for s in targets if tag.platform.startswith(s)), None)
        require(system is not None, path.name)
        if system != "win_amd64":
            arch = "x86_64" if system == "manylinux" else "arm64"
            require(tag.platform.endswith("_" + arch), path.name)
        key = (tag.interpreter, system)
        require(key not in found and key in expected, path.name)
        found.add(key)
        ext = ".exe" if system == "win_amd64" else ".bin"
        with ZipFile(path) as archive:
            names = set(archive.namelist())
            binaries = {f"pygrnwz/exec/{s}{ext}" for s in solvers}
            require({p for p in names if p.endswith((".exe", ".bin"))} == binaries, path.name)
            for item in resources:
                require(f"pygrnwz/{item}" in names, f"Missing {item} in {path.name}")
            for solver in solvers:
                base = f"pygrnwz/fortran_src_codes/{solver}_src/"
                require(base + "LICENSE" in names and base + "Makefile" in names, base)
    require(found == expected, f"Missing wheels: {expected - found}")
    require(len(list(directory.iterdir())) == len(found) + 1, "Unexpected release files")
    print(f"Verified {source.name} and {len(found)} wheels")


if __name__ == "__main__":
    main(Path(sys.argv[1]))
