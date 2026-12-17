"""Worlds and truth for the pilot gate (spec 9 step 1, ruling R13).

Usage (from the repo root):
    python -X utf8 -m scripts.pilot_world --reps 20 [--seed 31000] [--jobs 4]

Each rep is one seed of the pilot world, written three times under
$MIX_DATA/pilot/rep_NN/: `base` (no test, the history the MMMs fit), and one
world per geo test, `T1_search_brand_off` and `T2_social_off`. Every world
directory holds the observed panel.parquet and campaigns.parquet, a
controls.parquet with public data only (the PMC 2759 demand anchor and
calendar event weeks) and world.json (scenario, seed, geo tests) for
scripts/eval_plans.py. A rep is finished when its truth_rep.json exists, so a
crash loses no finished rep. pilot_truth.json gathers the truth over reps.

Test design, chosen before any estimate was seen. Both tests switch a channel
off (scale 0) in the same 6 UFs and the same 6 weeks:
- UFs CE and PB (Northeast), PA (North), GO (Center-West), ES (Southeast) and
  SC (South): one or two per region, mid-size (ranks 8 to 15 of 27 by online
  population, together 20% of it), none of the six largest (SP, MG, RJ, BA, PR,
  RS), so 21 UFs of every size remain as donors.
- Weeks 2024-07-15 to 2024-08-19 (six Mondays): inside the 2024 fit window, far
  from Black Friday and Christmas, after the Mother's Day and RS flood months,
  with no calendar event in the six weeks or the week after, and 132 weeks of
  history before the test.
"""
from __future__ import annotations

import argparse
import json
from dataclasses import asdict
from pathlib import Path

import numpy as np
import pandas as pd
from joblib import Parallel, delayed

from mixsim import MIX_DATA
from mixsim.anchors import ROOT, load_calendar, load_pmc, load_ufs
from mixsim.demand import anchor_demand
from mixsim.interventions import GeoTest, Interventions
from mixsim.truth import geo_lift_one, iroas_one, oracle_plan, rep_seeds, summarise
from mixsim.world import load_config, simulate

CONFIG = ROOT / "configs" / "world.yaml"
SCENARIO = "pilot"
TEST_UFS = ["CE", "PB", "PA", "GO", "ES", "SC"]
TEST_WEEKS = ("2024-07-15", "2024-08-19")
TESTS = [
    GeoTest("T1_search_brand_off", "search_brand", TEST_UFS, *TEST_WEEKS, scale=0.0),
    GeoTest("T2_social_off", "social", TEST_UFS, *TEST_WEEKS, scale=0.0),
]
IROAS_WINDOW = ("2024-01-01", "2024-12-30")
CURRENT_YEAR = 2024       # the optimizers start from this year's spend
EVENTS_WITH_PRE_WEEK = ("black_friday", "christmas")


def controls(cfg: dict) -> pd.DataFrame:
    """Public data by UF and week: pmc_demand (population x internet share x
    weekly PMC 2759 index / 100) and event dummies (ev_<event> for the week of
    the date, ev_<event>_pre for the week before Black Friday and Christmas)."""
    ufs = load_ufs()
    weeks = pd.date_range(cfg["grid"]["start"], cfg["grid"]["end"], freq="7D")
    pmc = anchor_demand(ufs, weeks, load_pmc())
    out = pd.DataFrame({
        "uf": np.repeat(ufs.uf.to_numpy(), len(weeks)),
        "week": np.tile(weeks.to_numpy(), len(ufs)),
        "pmc_demand": pmc.reshape(-1),
    })
    cal = load_calendar()
    idx = ((cal.date - weeks[0]).dt.days // 7).to_numpy()
    for event in sorted(cal.event.unique()):
        hit = np.zeros(len(weeks))
        for i in idx[(cal.event == event).to_numpy()]:
            if 0 <= i < len(weeks):
                hit[i] = 1.0
        out[f"ev_{event}"] = np.tile(hit, len(ufs))
        if event in EVENTS_WITH_PRE_WEEK:
            out[f"ev_{event}_pre"] = np.tile(np.append(hit[1:], 0.0), len(ufs))
    keep = out.uf.isin(cfg["ufs"]) & out.week.between(pd.Timestamp(cfg["start"]), pd.Timestamp(cfg["end"]))
    return out[keep].reset_index(drop=True)


def write_world(outdir: Path, cfg: dict, seed: int, tests: list[GeoTest], ctrl: pd.DataFrame) -> pd.DataFrame:
    """Simulate and write one world; returns its observed panel."""
    world = simulate(cfg, seed, Interventions(geo_tests=tests))
    world.write(outdir)
    ctrl.to_parquet(outdir / "controls.parquet", index=False)
    meta = {"scenario": cfg["scenario"], "seed": seed, "geo_tests": [asdict(t) for t in tests]}
    (outdir / "world.json").write_text(json.dumps(meta, indent=2), encoding="utf-8")
    return world.panel


def run_rep(root: Path, r: int, seed: int) -> dict:
    """Write the three worlds of one rep and its truth; skip a finished rep."""
    rep_dir = root / f"rep_{r:02d}"
    done = rep_dir / "truth_rep.json"
    if done.exists():
        return json.loads(done.read_text(encoding="utf-8"))
    cfg = load_config(CONFIG, SCENARIO)
    ctrl = controls(cfg)
    panel = write_world(rep_dir / "base", cfg, seed, [], ctrl)
    for test in TESTS:
        write_world(rep_dir / test.test_id, cfg, seed, [test], ctrl)
    year = panel.week.dt.year == CURRENT_YEAR
    current = {c: float(panel.loc[year, f"spend_{c}"].sum()) for c in cfg["active"]}
    oracle = oracle_plan(cfg, seed, current)
    truth = {
        "rep": r,
        "seed": seed,
        "iroas": {c: iroas_one(cfg, seed, c, IROAS_WINDOW) for c in cfg["active"]},
        "geo_lift": {t.test_id: geo_lift_one(cfg, seed, t) for t in TESTS},
        "current": current,
        "oracle": oracle,
    }
    plans = {"world": str(rep_dir / "base"), "year": 2025, "plans": [{"name": "oracle", "spend": oracle}]}
    (rep_dir / "oracle.json").write_text(json.dumps(plans, indent=2), encoding="utf-8")
    done.write_text(json.dumps(truth, indent=2), encoding="utf-8")
    return truth


def main(argv: list[str] | None = None) -> None:
    ap = argparse.ArgumentParser(description="Worlds and truth for the pilot gate")
    ap.add_argument("--reps", type=int, default=20)
    ap.add_argument("--seed", type=int, default=31000)
    ap.add_argument("--jobs", type=int, default=4)
    ap.add_argument("--out", type=Path, default=MIX_DATA / "pilot")
    a = ap.parse_args(argv)
    a.out.mkdir(parents=True, exist_ok=True)
    cfg = load_config(CONFIG, SCENARIO)
    seeds = rep_seeds(a.seed, a.reps)
    design = {
        "scenario": SCENARIO,
        "seeds": seeds,
        "tests": [asdict(t) for t in TESTS],
        "iroas_window": list(IROAS_WINDOW),
        "current_year": CURRENT_YEAR,
        "fit_end": cfg["fit_end"],
    }
    (a.out / "design.json").write_text(json.dumps(design, indent=2), encoding="utf-8")
    reps = Parallel(n_jobs=a.jobs)(delayed(run_rep)(a.out, r, s) for r, s in enumerate(seeds))
    truth = {
        "design": design,
        "iroas": {c: asdict(summarise([x["iroas"][c] for x in reps])) for c in cfg["active"]},
        "geo_lift": {t.test_id: asdict(summarise([x["geo_lift"][t.test_id] for x in reps])) for t in TESTS},
        "reps": reps,
    }
    (a.out / "pilot_truth.json").write_text(json.dumps(truth, indent=2), encoding="utf-8")
    for c, t in truth["iroas"].items():
        print(f"iROAS {c}: {t['value']:.3f} (mcse {t['mcse']:.4f})")
    for k, t in truth["geo_lift"].items():
        print(f"lift {k}: R$ {t['value']:,.0f} (mcse {t['mcse']:,.0f})")


if __name__ == "__main__":
    main()
