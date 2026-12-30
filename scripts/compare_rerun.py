#!/usr/bin/env python
"""Compare a fresh run of the R loops with the deposited replicates.

    python scripts/compare_rerun.py results_full

Each file of the new tree is matched with the file of the same name under results/. Numeric
cells are compared as numbers and the largest absolute difference is reported; text cells must
agree exactly. A difference of zero means the run reproduced bit for bit.

The columns that hold wall-clock seconds are left out, because they belong to the machine that
ran the replicate and not to its result.
"""
import csv
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
TIMING = {"seconds", "seconds_founders", "seconds_total"}


def read(path):
    with path.open(newline="", encoding="utf8") as fh:
        rows = list(csv.reader(fh))
    return rows[0], rows[1:]


def main() -> int:
    new_root = ROOT / (sys.argv[1] if len(sys.argv) > 1 else "results_full")
    if not new_root.is_dir():
        print(f"no such tree: {new_root}", file=sys.stderr)
        return 1
    worst, worst_at, problems, checked = 0.0, "", [], 0
    for new in sorted(new_root.rglob("*.csv")):
        old = ROOT / "results" / new.relative_to(new_root)
        if not old.exists():
            problems.append(f"no deposited file for {new.relative_to(ROOT).as_posix()}")
            continue
        h_new, r_new = read(new)
        h_old, r_old = read(old)
        checked += 1
        if h_new != h_old:
            problems.append(f"{old.name}: the columns differ")
            continue
        if len(r_new) != len(r_old):
            problems.append(f"{old.name}: {len(r_new)} rows against {len(r_old)}")
            continue
        for i, (a, b) in enumerate(zip(r_new, r_old), start=2):
            for col, (x, y) in enumerate(zip(a, b)):
                if x == y or h_old[col] in TIMING:
                    continue
                try:
                    d = abs(float(x) - float(y))
                except ValueError:
                    problems.append(f"{old.name} row {i} column {h_old[col]}: {x!r} against {y!r}")
                    continue
                if d > worst:
                    worst, worst_at = d, f"{old.name} row {i} column {h_old[col]}"
    for p in problems:
        print("PROBLEM", p)
    print(f"{checked} files compared; largest numeric difference {worst:.3g}"
          + (f" at {worst_at}" if worst_at else ""))
    return 1 if problems else 0


if __name__ == "__main__":
    raise SystemExit(main())
