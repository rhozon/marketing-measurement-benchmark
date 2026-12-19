"""Embed the campaign names of the raw exports and write `campaign_emb.parquet` (Task 8).

Usage (from the repo root):
    python -X utf8 scripts/embed_campaigns.py [--raw <dir>] [--out <parquet>]

Columns: campaign_id, name, platform, e000 to e383 (unit-length e5 embedding of the cleaned name,
separators turned into spaces). The oracle is not read. Default paths are under $MIX_DATA.
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from mixclass import embed_names  # noqa: E402
from mixclass.campaigns import campaign_table  # noqa: E402
from mixsim import MIX_DATA  # noqa: E402


def write_embeddings(raw: Path, out: Path) -> pd.DataFrame:
    t = campaign_table(raw)
    e = embed_names([n.replace("_", " ") for n in t.name])
    cols = pd.DataFrame(e, columns=[f"e{i:03d}" for i in range(e.shape[1])])
    df = pd.concat([t, cols], axis=1)
    out.parent.mkdir(parents=True, exist_ok=True)
    df.to_parquet(out, index=False)
    return df


def main(argv: list[str] | None = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--raw", type=Path, default=MIX_DATA / "world-v1" / "a" / "raw")
    ap.add_argument("--out", type=Path, default=MIX_DATA / "world-v1" / "a" / "campaign_emb.parquet")
    a = ap.parse_args(argv)
    df = write_embeddings(a.raw, a.out)
    print(f"{len(df)} campaigns, {df.shape[1] - 3} dims -> {a.out}")


if __name__ == "__main__":
    main()
