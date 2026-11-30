#!/usr/bin/env python3
"""Verify the pinned manuscript and exact scientific inputs with Python 3.10+."""

import argparse
import hashlib
import io
import json
import os
from pathlib import Path, PurePosixPath
import re
import subprocess
import sys
import tarfile
import tempfile


# Independent pins for the archives that supply executable code.
ARCHIVES = {
    "core-replay-v04-five.tar.gz": (
        "core-replay-v04-five",
        "7622299f8a896e81a12d6fbf86746619bf48346d906b79b9cb06e7efca8825fa",
    ),
    "core-lean-supplement-v04.tar.gz": (
        "core-lean-supplement",
        "a8c58e3bdb9260a852d2afbc50216e0938003eb7843f8cd5ebddd667866c4207",
    ),
}
REUSE = ("REUSE.md", "LICENSES/CC-BY-4.0.txt", "LICENSES/MIT.txt")
ROOT = Path(__file__).resolve().parent
VERSION = "v0.8.5"
PAPER = f"paper/quantum-switch-record-survival-{VERSION}.pdf"
PAPER_SHA256 = "3ba9b7831a4d02fbb81127ea44d30ac3631b52e3361ad93fe7c4023baee79c8e"

REPLAYS = (
    ("Dryad conditional fits", "data", ("replay.py", "--self-test"), "RESULT.json"),
    ("Lossless-Bob sharp certificate and fixtures", "theorem", ("replay_exact.py",), None),
    ("Matched clean record masks", "matched", ("verify.py",), None),
    ("One-box finite-sample horizon", "finite", ("replay.py",), "EXPECTED-OUTPUT.txt"),
    ("Noisy four-map ablation", "deletion", ("replay.py",), None),
)


def sha256(data):
    return hashlib.sha256(data).hexdigest()


def manifest_records(data, label):
    records = {}
    for number, line in enumerate(data.decode("ascii").splitlines(), 1):
        match = re.fullmatch(r"([0-9a-f]{64})  (.+)", line)
        if not match:
            raise ValueError(f"{label}:{number}: invalid SHA-256 entry")
        digest, name = match.groups()
        if name in records:
            raise ValueError(f"{label}:{number}: duplicate entry {name}")
        records[name] = digest
    return records


def verify_manifest(records, files, label):
    if records.keys() != files.keys():
        missing = sorted(files.keys() - records.keys())
        extra = sorted(records.keys() - files.keys())
        raise ValueError(f"{label}: manifest coverage differs (unlisted {missing}; absent {extra})")
    for name, digest in records.items():
        if sha256(files[name]) != digest:
            raise ValueError(f"{label}: checksum mismatch for {name}")


def load_package():
    files = {}
    for path in ROOT.rglob("*"):
        if path.is_symlink():
            raise ValueError(f"symlink in package: {path.relative_to(ROOT)}")
        if path.is_file() and path != ROOT / "SHA256SUMS":
            files[path.relative_to(ROOT).as_posix()] = path.read_bytes()
        elif not (path.is_file() or path.is_dir()):
            raise ValueError(f"nonregular package member: {path.relative_to(ROOT)}")
    verify_manifest(manifest_records((ROOT / "SHA256SUMS").read_bytes(), "package"), files, "package")
    if json.loads(files["paper/PAPER.json"]) != {"sha256": PAPER_SHA256, "version": VERSION}:
        raise ValueError("paper metadata differs from the embedded version and digest")
    if sha256(files[PAPER]) != PAPER_SHA256:
        raise ValueError(f"paper digest differs from the pinned {VERSION} manuscript")
    archives = {name: files[f"archives/{name}"] for name in (*ARCHIVES, *REUSE)}
    for name, (_, expected) in ARCHIVES.items():
        if sha256(archives[name]) != expected:
            raise ValueError(f"{name}: archive does not match the frozen pin")
    return archives


def unpack(archive_bytes, root, destination, candidate):
    files = {}
    with tarfile.open(fileobj=io.BytesIO(archive_bytes), mode="r:gz") as archive:
        for member in archive:
            path = PurePosixPath(member.name)
            if (
                member.type not in (tarfile.REGTYPE, tarfile.AREGTYPE)
                or path.is_absolute()
                or len(path.parts) < 2
                or path.parts[0] != root
                or path.as_posix() != member.name
                or ".." in path.parts
                or "\\" in member.name
            ):
                raise ValueError(f"{root}: unsafe archive member {member.name!r}")
            name = PurePosixPath(*path.parts[1:]).as_posix()
            if name in files:
                raise ValueError(f"{root}: duplicate archive member {name}")
            with archive.extractfile(member) as payload:
                files[name] = payload.read()

    manifest = files["SHA256SUMS"]
    members = {name: data for name, data in files.items() if name != "SHA256SUMS"}
    verify_manifest(manifest_records(manifest, root), members, root)
    for name in REUSE:
        if files[name] != candidate[name]:
            raise ValueError(f"{root}: reuse notice or license differs for {name}")
    for name, data in files.items():
        path = destination / name
        path.parent.mkdir(parents=True, exist_ok=True)
        with path.open("xb") as stream:
            stream.write(data)
    print(f"PASS {root}: {len(files)} files match the pinned archive and its manifest", flush=True)


def run_python(args, directory, env, expected=None, *, local_imports=False):
    flags = ["-S", "-B", "-W", "error"]
    if not local_imports:
        flags.insert(0, "-I")
    result = subprocess.run(
        [sys.executable, *flags, *args],
        cwd=directory, env=env, stdin=subprocess.DEVNULL, check=True,
        stdout=subprocess.PIPE if expected else None,
    )
    if expected and result.stdout != (directory / expected).read_bytes():
        raise ValueError(f"{directory.name}: replay output differs from {expected}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--lean", type=Path, help="native Lean 4.24.0 bin/lean")
    parser.add_argument("--mathlib", type=Path, help="prepared Mathlib root at the archived commit")
    parser.add_argument("--theorem-extra", type=Path, action="append", default=[], help="extra theorem import directory")
    parser.add_argument("--supplement-extra", type=Path, action="append", default=[], help="extra Lean supplement import directory")
    args = parser.parse_args()
    if bool(args.lean) != bool(args.mathlib) or ((args.theorem_extra or args.supplement_extra) and not args.lean):
        parser.error("supply --lean and --mathlib together to enable optional Lean checks")

    try:
        candidate = load_package()
        print(f"PASS pinned {VERSION} paper, package manifest and both frozen archive pins", flush=True)
        with tempfile.TemporaryDirectory(prefix="qs-review-verify-") as work:
            work = Path(work)
            for name, (root, _) in ARCHIVES.items():
                unpack(candidate[name], root, work / root, candidate)
            replay = work / ARCHIVES["core-replay-v04-five.tar.gz"][0]
            supplement = work / ARCHIVES["core-lean-supplement-v04.tar.gz"][0]
            env = {"PATH": os.defpath, "LC_ALL": "C", "TMPDIR": str(work)}
            for label, directory, command, expected in REPLAYS:
                run_python(command, replay / directory, env, expected)
                print(f"PASS {label}", flush=True)
            for panel in ("symmetric", "asymmetric"):
                directory = ROOT / "panels" / panel
                run_python((f"{panel}.py", str(directory / "artifacts")), ROOT / "checks", env,
                           directory / "RESULT.json", local_imports=True)
                print(f"PASS {panel} panel: four exact caps and byte-identical result", flush=True)
            run_python(("shared_score.py", str(ROOT / "panels")), ROOT / "checks", env,
                       local_imports=True)
            run_python(("bell.py", str(ROOT / "bell"), str(replay)), ROOT / "checks", env)
            if args.lean:
                lean = str(args.lean.resolve(strict=True))
                mathlib = str(args.mathlib.resolve(strict=True))
                theorem_extra = [str(path.resolve(strict=True)) for path in args.theorem_extra]
                supplement_extra = [str(path.resolve(strict=True)) for path in args.supplement_extra]
                lean_env = {
                    **env, "QS_CORE_LEAN": lean, "QS_CORE_MATHLIB": mathlib,
                    "QS_CORE_MATHLIB_EXTRA": os.pathsep.join(theorem_extra),
                }
                subprocess.run(
                    ["bash", "./replay.sh"], cwd=replay / "theorem", env=lean_env,
                    stdin=subprocess.DEVNULL, check=True,
                )
                extra_args = [arg for path in supplement_extra for arg in ("--extra", path)]
                run_python(("replay.py", "--lean", lean, "--mathlib", mathlib, *extra_args), supplement, env)
                print("PASS both optional Lean developments", flush=True)
            else:
                print("SKIP Lean (supply --lean and --mathlib for the formal checks)", flush=True)
    except (OSError, ValueError, KeyError, tarfile.TarError, subprocess.CalledProcessError) as error:
        print(f"FAIL {error}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
