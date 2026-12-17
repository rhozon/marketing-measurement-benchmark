"""Evaluate 2025 budget plans against the generator: the true incremental sales
of each plan (expected 2025 sales with the plan minus with every channel off in
2025), with common random numbers.

Usage (from the repo root):
    python -X utf8 -m scripts.eval_plans --world <dir or scenario> --plans plans.json --out truth.json
                                         [--seed S] [--reps N]

plans.json: {"world": str, "year": 2025, "plans": [{"name": str, "spend": {channel: R$ total 2025}}]}
truth.json: [{"plan": str, "incr_sales": float, "mcse": float, "spend_total": float}]

`--world` is a world directory, whose world.json names the scenario, the seed
and any geo tests of that world, or a scenario name, evaluated on `--reps`
worlds with seeds S, S + 1, ... On one world the truth is exact given its draws
and `mcse` is 0; over reps `incr_sales` and `spend_total` are means and `mcse`
is the Monte Carlo error of `incr_sales`. `spend_total` is the realised 2025
spend: brand search lands near, not on, its plan.
"""
from __future__ import annotations

import argparse
import json
import math
from pathlib import Path

import numpy as np

from mixsim.anchors import ROOT
from mixsim.interventions import GeoTest, Interventions
from mixsim.truth import PLAN_YEAR, PlanEvaluator, rep_seeds
from mixsim.world import load_config

CONFIG = ROOT / "configs" / "world.yaml"


def worlds(world: str, seed: int, reps: int) -> tuple[dict, list[tuple[int, Interventions]]]:
    """Config and (seed, interventions) of each world to evaluate on."""
    path = Path(world)
    if path.is_dir():
        meta = json.loads((path / "world.json").read_text(encoding="utf-8"))
        iv = Interventions(geo_tests=[GeoTest(**t) for t in meta.get("geo_tests", [])])
        return load_config(CONFIG, meta["scenario"]), [(int(meta["seed"]), iv)]
    return load_config(CONFIG, world), [(s, Interventions()) for s in rep_seeds(seed, reps)]


def evaluate(cfg: dict, runs: list[tuple[int, Interventions]], plans: list[dict]) -> list[dict]:
    """truth.json records, one per plan."""
    unknown = {c for p in plans for c in p["spend"]} - set(cfg["active"])
    if unknown:
        raise ValueError(f"plans name channels not in this world: {sorted(unknown)}")
    incr = np.zeros((len(plans), len(runs)))
    spend = np.zeros((len(plans), len(runs)))
    for j, (seed, iv) in enumerate(runs):
        ev = PlanEvaluator(cfg, seed, iv)
        for i, plan in enumerate(plans):
            incr[i, j] = ev.incremental(plan["spend"])
            spend[i, j] = ev.spend_total(plan["spend"])
    n = len(runs)
    return [
        {
            "plan": plan["name"],
            "incr_sales": float(incr[i].mean()),
            "mcse": float(incr[i].std(ddof=1) / math.sqrt(n)) if n > 1 else 0.0,
            "spend_total": float(spend[i].mean()),
        }
        for i, plan in enumerate(plans)
    ]


def main(argv: list[str] | None = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--world", required=True, help="world directory or scenario name")
    ap.add_argument("--plans", required=True, type=Path)
    ap.add_argument("--out", required=True, type=Path)
    ap.add_argument("--seed", type=int, default=20261216, help="first seed (scenario mode)")
    ap.add_argument("--reps", type=int, default=1, help="worlds to average (scenario mode)")
    a = ap.parse_args(argv)
    doc = json.loads(a.plans.read_text(encoding="utf-8"))
    if int(doc["year"]) != PLAN_YEAR:
        raise ValueError(f"plans are for {PLAN_YEAR} only, got {doc['year']}")
    cfg, runs = worlds(a.world, a.seed, a.reps)
    out = evaluate(cfg, runs, doc["plans"])
    a.out.write_text(json.dumps(out, indent=2), encoding="utf-8")


if __name__ == "__main__":
    main()
