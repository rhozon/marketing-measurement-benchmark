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
spend: brand search and affiliates land near, not on, their plan.

Brand search cap (ruling R43): a brand search plan scales the share of brand
queries that show the paid ad, which starts at `coverage` (0.80) and cannot
pass 1, so no plan may exceed `plan_cap` = nominal 2025 budget / coverage
(1.25x). A plan above it raises ValueError here, naming the channel, the
requested scale and the cap, before the generator runs; it is never clamped.

`plan_bounds` is the one constraint set of 2025 plans, used by E6 of the
truth, the Task 11 optimizers and the Task 15 app: every channel within
+-30% of its 2025 plan, tv at least tv_min (0, ruling R41, so its floor is
the -30% bound, R$ 26.21 mi), brand search at most `plan_cap`.
"""
from __future__ import annotations

import argparse
import json
import math
from pathlib import Path

import numpy as np

from mixsim.anchors import ROOT
from mixsim.interventions import GeoTest, Interventions
from mixsim.truth import PLAN_YEAR, PlanEvaluator, plan_cap, rep_seeds, team_plan_2025
from mixsim.world import load_config

CONFIG = ROOT / "configs" / "world.yaml"
MAX_CHANGE = 0.30   # each channel within +-30% of its 2025 plan
TV_MIN = 0.0        # R$, ruling R41: no tv floor beyond the -30% bound
CAP_TOL = 1e-9      # relative slack on the brand search cap (float round-off)


def plan_bounds(cfg: dict, current: dict[str, float] | None = None, max_change: float = MAX_CHANGE,
                tv_min: float = TV_MIN) -> dict[str, dict[str, float]]:
    """The constraint set of 2025 plans (rulings R41, R43), in R$ of
    Interventions.plan_2025, by channel: {"current", "lower", "upper"}.
    `current` defaults to the team's 2025 plan (2024 budget x 2025 growth);
    lower = max((1 - max_change) x current, tv_min for tv), upper =
    (1 + max_change) x current, and at most `plan_cap` (brand search: 1.25x
    its nominal 2025 budget). Plain floats, ready for json.dumps."""
    current = team_plan_2025(cfg) if current is None else dict(current)
    out = {}
    for c in cfg["active"]:
        cur = float(current[c])
        lo = (1.0 - max_change) * cur
        if c == "tv":
            lo = max(lo, float(tv_min))
        hi = min((1.0 + max_change) * cur, plan_cap(cfg, c))
        if lo > hi:
            raise ValueError(f"{c}: lower bound R$ {lo:,.0f} is above the upper bound R$ {hi:,.0f}")
        out[c] = {"current": cur, "lower": float(lo), "upper": float(hi)}
    return out


def check_plans(cfg: dict, plans: list[dict]) -> None:
    """Refuse a plan beyond a channel's cap (brand search, ruling R43) before
    the generator runs; never clamp."""
    nominal = team_plan_2025(cfg)
    for plan in plans:
        for c, x in plan["spend"].items():
            cap = plan_cap(cfg, c)
            if math.isfinite(cap) and x > cap * (1.0 + CAP_TOL):
                raise ValueError(
                    f"plan {plan['name']!r}: {c} R$ {x:,.0f} is {x / nominal[c]:.4g}x its nominal 2025 budget "
                    f"R$ {nominal[c]:,.0f}; the cap is {cap / nominal[c]:.4g}x (R$ {cap:,.0f}), since the paid ad "
                    f"cannot show on more than every brand query")


def worlds(world: str, seed: int, reps: int) -> tuple[dict, list[tuple[int, Interventions]]]:
    """Config and (seed, interventions) of each world to evaluate on."""
    path = Path(world)
    if path.is_dir():
        meta = json.loads((path / "world.json").read_text(encoding="utf-8"))
        iv = Interventions(geo_tests=[GeoTest(**t) for t in meta.get("geo_tests", [])])
        return load_config(CONFIG, meta["scenario"]), [(int(meta["seed"]), iv)]
    return load_config(CONFIG, world), [(s, Interventions()) for s in rep_seeds(seed, reps)]


def evaluate(cfg: dict, runs: list[tuple[int, Interventions]], plans: list[dict]) -> list[dict]:
    """truth.json records, one per plan. Plans beyond the brand search cap
    raise ValueError before any world runs (see the module docstring)."""
    unknown = {c for p in plans for c in p["spend"]} - set(cfg["active"])
    if unknown:
        raise ValueError(f"plans name channels not in this world: {sorted(unknown)}")
    check_plans(cfg, plans)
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
