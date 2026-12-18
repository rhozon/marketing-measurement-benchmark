"""Design world of the geo tests of world-v1 (Task 5, ruling R5).

Usage (from the repo root):
    python -X utf8 -m scripts.design_world [--out DIR]

Simulates scenario a with the canonical seed 20261216 and no intervention (no
geo test running) and writes its observed panel cut to the weeks before
2024-01-01, under $MIX_DATA/design/ by default:
- panel.parquet: the observed UF-week panel, 2022-01-03 to 2023-12-25;
- controls.parquet: public data by UF and week, the PMC demand anchor and
  calendar events of scripts/pilot_world.py plus each UF's population and
  internet share (IBGE), which r/design_tests.R groups the UFs by;
- world.json: scenario, seed and the cut.
No row from 2024 on is written, so the design never sees a test week. The
canonical world of Task 6 uses the same seed, and its weeks before the first
test are the same as these (common random numbers).
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import pandas as pd

from mixsim import MIX_DATA
from mixsim.anchors import ROOT, load_ufs
from mixsim.interventions import Interventions
from mixsim.world import load_config, simulate
from scripts.pilot_world import controls

CONFIG = ROOT / "configs" / "world.yaml"
SCENARIO = "a"
DESIGN_SEED = 20261216
PRE_END = "2024-01-01"     # first week the design may not see


def design_panel(cfg: dict, seed: int) -> tuple[pd.DataFrame, pd.DataFrame]:
    """The observed panel and the public controls of the no-test world, weeks
    before PRE_END only."""
    panel = simulate(cfg, seed, Interventions()).observed().panel
    panel = panel[panel.week < pd.Timestamp(PRE_END)].reset_index(drop=True)
    ctrl = controls(cfg)
    ctrl = ctrl[ctrl.week < pd.Timestamp(PRE_END)]
    ufs = load_ufs()[["uf", "pop", "internet_share"]]
    ctrl = ctrl.merge(ufs, on="uf", how="left", validate="m:1").reset_index(drop=True)
    return panel, ctrl


def main(argv: list[str] | None = None) -> None:
    ap = argparse.ArgumentParser(description="Design world of the geo tests (no test, before 2024)")
    ap.add_argument("--out", type=Path, default=MIX_DATA / "design")
    a = ap.parse_args(argv)
    a.out.mkdir(parents=True, exist_ok=True)
    cfg = load_config(CONFIG, SCENARIO)
    panel, ctrl = design_panel(cfg, DESIGN_SEED)
    panel.to_parquet(a.out / "panel.parquet", index=False)
    ctrl.to_parquet(a.out / "controls.parquet", index=False)
    meta = {"scenario": SCENARIO, "seed": DESIGN_SEED, "interventions": "none", "weeks_before": PRE_END,
            "first_week": str(panel.week.min().date()), "last_week": str(panel.week.max().date())}
    (a.out / "world.json").write_text(json.dumps(meta, indent=2), encoding="utf-8")
    print(f"design world: {panel.uf.nunique()} UFs, {panel.week.nunique()} weeks, "
          f"{meta['first_week']} to {meta['last_week']}, written to {a.out}")


if __name__ == "__main__":
    main()
