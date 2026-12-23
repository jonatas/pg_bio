#!/usr/bin/env python3
"""Atomically bump pg_bio SemVer across Cargo.toml, pgbio-py, CITATION.cff, and scaffold SQL upgrade."""

from __future__ import annotations

import datetime as dt
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
SEMVER_RE = re.compile(r"^\d+\.\d+\.\d+(?:-[0-9A-Za-z.-]+)?$")


def replace_once(path: Path, pattern: str, replacement: str) -> str:
    text = path.read_text()
    new_text, count = re.subn(pattern, replacement, text, count=1, flags=re.MULTILINE)
    if count != 1:
        raise RuntimeError(f"Expected 1 match for {pattern!r} in {path}, got {count}")
    path.write_text(new_text)
    return text


def main() -> None:
    if len(sys.argv) != 2 or not SEMVER_RE.match(sys.argv[1]):
        print("Usage: bump_version.py <X.Y.Z[-pre]>", file=sys.stderr)
        sys.exit(2)
    new_ver = sys.argv[1]
    today = dt.date.today().isoformat()

    cargo_path = ROOT / "Cargo.toml"
    old_match = re.search(r'^version = "([^"]+)"', cargo_path.read_text(), flags=re.MULTILINE)
    if not old_match:
        raise RuntimeError("Could not find package version in Cargo.toml")
    old_ver = old_match.group(1)
    if old_ver == new_ver:
        print(f"Already at version {new_ver}")
        return

    replace_once(cargo_path, r'^version = "[^"]+"', f'version = "{new_ver}"')
    replace_once(ROOT / "pgbio-py" / "pyproject.toml", r'^version = "[^"]+"', f'version = "{new_ver}"')
    replace_once(ROOT / "CITATION.cff", r'^version: "[^"]+"', f'version: "{new_ver}"')
    replace_once(ROOT / "CITATION.cff", r'^date-released: "[^"]+"', f'date-released: "{today}"')

    sql_path = ROOT / "sql" / f"pg_bio--{old_ver}--{new_ver}.sql"
    sql_path.parent.mkdir(parents=True, exist_ok=True)
    if not sql_path.exists():
        sql_path.write_text(
            f"-- Upgrade migration for pg_bio {old_ver} -> {new_ver} (PostgreSQL 19)\n"
            f"-- Generated {today} by scripts/bump_version.py\n"
            f"-- Add idempotent DDL below for ALTER EXTENSION pg_bio UPDATE TO '{new_ver}';\n"
        )

    print(f"Bumped pg_bio {old_ver} -> {new_ver}")
    print(f"  Updated: Cargo.toml, pgbio-py/pyproject.toml, CITATION.cff")
    print(f"  Scaffolded: {sql_path.relative_to(ROOT)}")


if __name__ == "__main__":
    main()
