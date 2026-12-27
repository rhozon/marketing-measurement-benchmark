"""Write the raw exports of a world directory (spec 6.1).

Usage (from the repo root):
    python -X utf8 scripts/make_raw.py --world <dir> --out <dir> [--seed S] [--no-truth]

`--world` is a directory written by `World.write` (panel.parquet, campaigns.parquet,
world.json). The exports go to `--out`, with the defect-free reference copy in
`<out>/../_oracle/` (labels, oracle channel mapping, defect log) unless `--no-truth`. The
defect log is printed as a count by defect and source. With `--no-truth` those counts are all
that is left of it: no file says which rows were spoiled (the same world and seed give it again).
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from mixraw.raw import load_world, write_raw  # noqa: E402


def main(argv: list[str] | None = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--world", required=True, type=Path)
    ap.add_argument("--out", required=True, type=Path)
    ap.add_argument("--seed", type=int, default=20261216)
    ap.add_argument("--no-truth", action="store_true")
    a = ap.parse_args(argv)
    log = write_raw(load_world(a.world), a.out, a.seed, careful_truth=not a.no_truth)
    print(log.groupby(["defect", "source"]).size().to_string())


if __name__ == "__main__":
    main()
