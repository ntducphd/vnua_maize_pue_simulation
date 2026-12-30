#!/usr/bin/env python
"""SHA-256 of every deposited result, figure and input table.

    python scripts/checksums.py            # check against checksums/outputs.sha256
    python scripts/checksums.py --write    # rewrite that file

Text files are hashed after their line endings are normalised to LF, so a checkout on Windows
and one on Linux give the same digest. The PDF figures are left out, because a PDF carries the
date it was written; the PNG files are included and depend on the font that is installed.
"""
import argparse
import hashlib
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
LEDGER = ROOT / "checksums" / "outputs.sha256"
TEXT = {".csv", ".json", ".txt", ".log"}
PATTERNS = [
    "data/*.csv",
    "results/*.json",
    "results/*.csv",
    "results/hybrids/*.csv",
    "results/hybrids_elite/*.csv",
    "results/gain/*.csv",
    "results/technow/*.csv",
    "figures/*.png",
]


def digest(path: Path) -> str:
    raw = path.read_bytes()
    if path.suffix.lower() in TEXT:
        raw = raw.replace(b"\r\n", b"\n")
    return hashlib.sha256(raw).hexdigest()


def collect() -> list[tuple[str, str]]:
    out = []
    for pattern in PATTERNS:
        for path in sorted(ROOT.glob(pattern)):
            out.append((path.relative_to(ROOT).as_posix(), digest(path)))
    return out


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--write", action="store_true", help="rewrite the ledger")
    args = ap.parse_args()

    found = collect()
    if args.write:
        LEDGER.parent.mkdir(parents=True, exist_ok=True)
        lines = [f"{h}  {name}" for name, h in found]
        LEDGER.write_text("\n".join(lines) + "\n", encoding="utf8", newline="\n")
        print(f"wrote {LEDGER.relative_to(ROOT).as_posix()}: {len(found)} files")
        return 0

    if not LEDGER.exists():
        print(f"no ledger at {LEDGER}", file=sys.stderr)
        return 1
    stored = {}
    for line in LEDGER.read_text(encoding="utf8").splitlines():
        if line.strip():
            h, name = line.split("  ", 1)
            stored[name] = h
    now = dict(found)

    bad = [n for n in sorted(set(stored) & set(now)) if stored[n] != now[n]]
    missing = sorted(set(stored) - set(now))
    extra = sorted(set(now) - set(stored))
    for n in bad:
        print(f"DIFFERS  {n}")
    for n in missing:
        print(f"MISSING  {n}")
    for n in extra:
        print(f"NOT IN LEDGER  {n}")
    if bad or missing:
        print(f"{len(stored)} files in the ledger, {len(bad)} differ, {len(missing)} missing")
        return 1
    print(f"all {len(stored)} files match the ledger"
          + (f"; {len(extra)} new file(s) not in it" if extra else ""))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
