#!/usr/bin/env python3
"""Synchronize explicitly registered release metadata after Commitizen chooses the version.

Never computes a version, changes a dependency from another repository, creates a
tag, or publishes a package. Only touches files listed in release-sync.json.
"""
import json
import os
import re
import subprocess
from pathlib import Path

ROOT = Path.cwd()
SPEC = json.loads((ROOT / "scripts/release-sync.json").read_text())
OLD = os.environ["CZ_PRE_CURRENT_VERSION"]
NEW = os.environ["CZ_PRE_NEW_VERSION"]
SEMVER = r"\d+\.\d+\.\d+"
changed = set()


def read(path):
    return Path(path).read_text(encoding="utf-8")


def write(path, value):
    p = Path(path)
    if not p.exists() or read(path) != value:
        p.write_text(value, encoding="utf-8")
        changed.add(path)


def replace_field(spec):
    path = spec["path"]
    text = read(path)
    pattern = re.compile(spec["pattern"], re.M)
    matches = list(pattern.finditer(text))
    if len(matches) != 1:
        raise SystemExit(f"{path}: expected exactly one matching version field, got {len(matches)}")
    match = matches[0]
    value = match.group("version")
    kind = spec.get("kind", "semver")
    def encode(version):
        if kind in {"major", "minor", "patch", "major_minor"}:
            parts = version.split(".")
            return ".".join(parts[:2]) if kind == "major_minor" else parts[{"major": 0, "minor": 1, "patch": 2}[kind]]
        if kind == "abi":
            major, minor, patch = map(int, version.split("."))
            if minor > 99 or patch > 99:
                raise SystemExit("ABI version component exceeds two digits")
            return str(major * 10000 + minor * 100 + patch)
        if kind == "abi_expression":
            major, minor, patch = version.split(".")
            return f"{major} * 10000 + {minor} * 100 + {patch}"
        if kind == "abi_expression_compact":
            major, minor, patch = version.split(".")
            return f"{major}*10000 + {minor}*100 + {patch}"
        return version
    allowed = {encode(OLD), encode(NEW), *spec.get("legacy_values", [])}
    if value not in allowed:
        raise SystemExit(f"{path}: unexpected version {value!r} (expected {encode(OLD)!r})")
    start, end = match.span("version")
    write(path, text[:start] + encode(NEW) + text[end:])


def update_cargo_lock(spec):
    path = spec["path"]
    text = read(path)
    names = set(spec["packages"])
    parts = re.split(r"(?=^\[\[package\]\]\s*$)", text, flags=re.M)
    seen = set()
    previous = {}
    for i, block in enumerate(parts):
        name = re.search(r'^name = "([^"]+)"$', block, re.M)
        if not name or name.group(1) not in names or re.search(r'^source = ', block, re.M):
            continue
        name = name.group(1)
        if name in seen:
            raise SystemExit(f"{path}: duplicate local package {name}")
        seen.add(name)
        version = re.search(r'^version = "(' + SEMVER + r')"\s*$', block, re.M)
        if not version:
            raise SystemExit(f"{path}: invalid local package version for {name}")
        previous[name] = version.group(1)
        start, end = version.span(1)
        parts[i] = block[:start] + NEW + block[end:]
    if seen != names:
        raise SystemExit(f"{path}: missing local packages {sorted(names - seen)}")
    result = "".join(parts)
    for name, old in previous.items():
        result = result.replace(f'"{name} {old}"', f'"{name} {NEW}"')
    write(path, result)


def preserve_history():
    path = "CHANGELOG.md"
    generated = read(path)
    heading = re.compile(r"^## \[" + re.escape(NEW) + r"\][^\n]*$", re.M)
    match = heading.search(generated)
    if match is None:
        raise SystemExit("Commitizen did not generate the new version heading")
    previous = subprocess.run(["git", "show", "HEAD:CHANGELOG.md"], text=True, capture_output=True)
    if previous.returncode:
        # No earlier changelog exists; keep the Commitizen-generated file.
        return
    old = previous.stdout
    if heading.search(old):
        raise SystemExit("New version already present in changelog")
    first = re.search(r"^## \[\d+\.\d+\.\d+", old, re.M)
    if not first:
        raise SystemExit("No published changelog heading found; review migration")
    following = re.search(r"^## ", generated[match.end():], re.M)
    end = match.end() + following.start() if following else len(generated)
    entry = generated[match.start():end].rstrip()
    write(path, old[:first.start()] + entry + "\n\n" + old[first.start():])


for field in SPEC.get("fields", []):
    replace_field(field)
for lock in SPEC.get("cargo_locks", []):
    update_cargo_lock(lock)
preserve_history()
if changed:
    subprocess.run(["git", "add", "--", *sorted(changed)], check=True)
