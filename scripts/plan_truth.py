"""Task 11 bridge to the generator, through mixsim's existing API (nothing
under mixsim/ or configs/ changes, ruling R44):

    python -X utf8 -m scripts.plan_truth bounds  --out bounds.json
    python -X utf8 -m scripts.plan_truth eval    --plans plans.json --out truth.json [--reps 20]
    python -X utf8 -m scripts.plan_truth e7      --plans plans.json --out e7.json [--reps 20] [--jobs 4]
    python -X utf8 -m scripts.plan_truth checkin --channel tv --ufs "AL AM ..." --start 2025-01-06
                                                 --end 2025-02-24 --out <dir>

bounds: the constraint set of 2025 plans (scripts/eval_plans.py plan_bounds,
rulings R41 and R43) and the team's 2025 plan, for the R optimizers.

eval: true incremental 2025 sales of each plan (plans.json in the format of
scripts/eval_plans.py) averaged over the same reps and base as E6 of the
truth (world-v1: seeds 20261216 to 20261235, the three 2024 geo tests on),
with common random numbers, by scripts/eval_plans.py's evaluate; realised
spend beside it (ruling R26). Regret against E6 is then like for like.

e7: expected national sales of each 2025 week under each plan (mixsim's
truth_e7, the E7 of the truth for plans other than current and oracle).

checkin: the canonical world-v1 (seed 20261216, the three 2024 tests) with one
more geo test, a switch-off of `channel` in `ufs` from `start` to `end`
(common random numbers: same seed), written as a world directory
(panel.parquet, controls.parquet, world.json) that R reads with read_panel.
"""
from __future__ import annotations

import argparse
import json
from dataclasses import asdict
from pathlib import Path

from mixsim.interventions import GeoTest, Interventions, load_experiments
from mixsim.truth import rep_seeds, team_plan_2025, truth_e7
from mixsim.world import load_config, simulate
from scripts.eval_plans import CONFIG, evaluate, plan_bounds
from scripts.pilot_world import controls
from scripts.truth import WORLDS, records

WORLD = "world-v1"


def _cfg() -> dict:
    return load_config(CONFIG, WORLDS[WORLD]["scenario"])


def _plans(path: Path) -> list[dict]:
    doc = json.loads(path.read_text(encoding="utf-8"))
    if int(doc["year"]) != 2025:
        raise ValueError(f"plans are for 2025 only, got {doc['year']}")
    return doc["plans"]


def cmd_bounds(a) -> None:
    cfg = _cfg()
    out = {"bounds": plan_bounds(cfg), "current": team_plan_2025(cfg)}
    a.out.write_text(json.dumps(out, indent=2), encoding="utf-8")


def cmd_eval(a) -> None:
    cfg = _cfg()
    base = Interventions(geo_tests=load_experiments(WORLDS[WORLD]["experiments"]))
    runs = [(s, base) for s in rep_seeds(WORLDS[WORLD]["seed"], a.reps)]
    out = evaluate(cfg, runs, _plans(a.plans))
    a.out.write_text(json.dumps(out, indent=2), encoding="utf-8")


def cmd_e7(a) -> None:
    cfg = _cfg()
    base = Interventions(geo_tests=load_experiments(WORLDS[WORLD]["experiments"]))
    plans = {p["name"]: p["spend"] for p in _plans(a.plans)}
    table = truth_e7(cfg, WORLDS[WORLD]["seed"], a.reps, plans, base=base, n_jobs=a.jobs)
    a.out.write_text(json.dumps(records("E7", table), indent=1, allow_nan=False), encoding="utf-8")


def cmd_checkin(a) -> None:
    cfg = _cfg()
    tests = load_experiments(WORLDS[WORLD]["experiments"])
    extra = GeoTest(test_id=a.test_id, channel=a.channel, ufs=a.ufs.split(), start=a.start, end=a.end, scale=0.0)
    iv = Interventions(geo_tests=tests + [extra])
    world = simulate(cfg, WORLDS[WORLD]["seed"], iv)
    a.out.mkdir(parents=True, exist_ok=True)
    world.write(a.out)
    controls(cfg).to_parquet(a.out / "controls.parquet", index=False)
    meta = {"world": f"{WORLD} check-in {a.test_id}", "scenario": cfg["scenario"], "seed": WORLDS[WORLD]["seed"],
            "geo_tests": [asdict(t) for t in iv.geo_tests]}
    (a.out / "world.json").write_text(json.dumps(meta, indent=2), encoding="utf-8")


def main(argv: list[str] | None = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    b = sub.add_parser("bounds")
    b.add_argument("--out", required=True, type=Path)
    e = sub.add_parser("eval")
    e.add_argument("--plans", required=True, type=Path)
    e.add_argument("--out", required=True, type=Path)
    e.add_argument("--reps", type=int, default=20)
    s = sub.add_parser("e7")
    s.add_argument("--plans", required=True, type=Path)
    s.add_argument("--out", required=True, type=Path)
    s.add_argument("--reps", type=int, default=20)
    s.add_argument("--jobs", type=int, default=4)
    c = sub.add_parser("checkin")
    c.add_argument("--test-id", dest="test_id", required=True)
    c.add_argument("--channel", required=True)
    c.add_argument("--ufs", required=True, help="treated UFs separated by spaces")
    c.add_argument("--start", required=True)
    c.add_argument("--end", required=True)
    c.add_argument("--out", required=True, type=Path)
    a = ap.parse_args(argv)
    {"bounds": cmd_bounds, "eval": cmd_eval, "e7": cmd_e7, "checkin": cmd_checkin}[a.cmd](a)


if __name__ == "__main__":
    main()
