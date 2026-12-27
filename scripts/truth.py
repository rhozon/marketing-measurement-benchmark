"""Truth by intervention of a frozen world (spec 3.6): the canonical
observed world, E1 to E7 and the manifest.

Usage (from the repo root):
    python -X utf8 -m scripts.truth --world world-v1 [--reps 20] [--jobs 6] [--skip-world] [--resume]

For world-v1 it writes:
- the canonical observed world, simulate(cfg_a, seed=20261216,
  Interventions(geo_tests=load_experiments(), journeys=True)), to
  $MIX_DATA/world-v1/a/rep_0: panel, campaigns, journeys and the oracle
  journeys_full (World.write), controls.parquet (public data) and world.json
  (scenario, seed, geo tests; scripts/eval_plans.py reads it). Every
  single-world result (marts, classification, attribution, geo, MMM) uses this world.
- results/truth/world-v1/E1.json ... E7.json: truth records with the keys
  estimand, quantity, channel, test_id, horizon, plan, mult, week, value, mcse,
  rep0, note (null where a key does not apply). `value` is the mean over
  --reps worlds (seeds 20261216, 20261217, ...) and `mcse` its Monte Carlo
  standard error; `rep0` is the canonical world's own value. A ratio below the
  R$ 1,000 spend floor is null with note "spend too small".
- results/truth/world-v1/manifest.json: sha256 of mixsim/*.py,
  configs/world.yaml and configs/experiments.yaml (LF line endings, as
  committed), the conventions, the canonical world's folder (relative to
  $MIX_DATA, so no local path is committed) and panel digest, E6's starts
  and the runtimes.
Each estimand's file is written as soon as it is done; --resume keeps the
files already written (E7 reads the oracle plan from E6.json), and refuses to
when the generator, the configs or --reps are not the ones the manifest
records, since the files would then mix two versions. --skip-world keeps the
manifest's record of the canonical world as well as the world itself.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import platform
import time
from dataclasses import asdict
from datetime import date
from pathlib import Path

import numpy as np
import pandas as pd
import scipy

from mixsim import MIX_DATA
from mixsim.anchors import ROOT
from mixsim.interventions import EXPERIMENTS, Interventions, load_experiments
from mixsim.truth import (
    HORIZONS,
    PLAN_YEAR,
    SPEND_FLOOR,
    TOO_SMALL,
    TRUTH_YEAR,
    journey_weeks,
    team_plan_2025,
    truth_e1,
    truth_e2,
    truth_e3,
    truth_e4,
    truth_e5,
    truth_e6,
    truth_e7,
)
from mixsim.world import expected_panel, load_config, simulate
from scripts.pilot_world import controls

CONFIG = ROOT / "configs" / "world.yaml"
WORLDS = {"world-v1": {"scenario": "a", "seed": 20261216, "experiments": EXPERIMENTS}}
KEYS = ["estimand", "quantity", "channel", "test_id", "horizon", "plan", "mult", "week", "value", "mcse", "rep0",
        "note"]
TV_MIN = 0.0     # no tv floor beyond the +-30% rule
# (quantity, value column, mcse column, rep0 column, note column) of each estimand's table
LAYOUT = {
    "E1": [("iroas", "iroas", "mcse", "rep0", "note"), ("incr_sales", "incr_sales", "incr_sales_mcse", None, None),
           ("spend", "spend", None, None, None)],
    "E2": [("mroas", "mroas", "mcse", "rep0", "note"), ("d_sales", "d_sales", None, None, None),
           ("d_spend", "d_spend", None, None, None)],
    "E3": [("incr_sales", "incr_sales", "mcse", "rep0", "note"), ("spend", "spend", None, None, None)],
    "E4": [("lift_sales", "lift_sales", "mcse", "rep0", None), ("lift_pct", "lift_pct", "lift_pct_mcse", None, None),
           ("spend_changed", "spend_changed", None, None, None), ("iroas", "iroas", "iroas_mcse", None, "note")],
    "E5": [("incr_purchases", "incr_purchases", "mcse", "rep0", None),
           ("incr_sales", "incr_sales", "incr_sales_mcse", None, None)],
    "E7": [("sales", "sales", "mcse", "rep0", None)],
}


def _num(x):
    """JSON number or null (NaN and None become null)."""
    if x is None:
        return None
    x = float(x)
    return None if math.isnan(x) else x


def records(estimand: str, table: pd.DataFrame) -> list[dict]:
    """A truth table as records with the KEYS, one per row and quantity."""
    out = []
    for row in table.to_dict("records"):
        for quantity, value, mcse, rep0, note in LAYOUT[estimand]:
            rec = dict.fromkeys(KEYS)
            rec.update(estimand=estimand, quantity=quantity, value=_num(row[value]),
                       mcse=_num(row[mcse]) if mcse else None, rep0=_num(row[rep0]) if rep0 else None,
                       note=row[note] if note else None)
            for k in ("channel", "test_id", "horizon", "plan"):
                if k in row:
                    rec[k] = row[k]
            if "mult" in row:
                rec["mult"] = float(row["mult"])
            if "week" in row:
                rec["week"] = str(pd.Timestamp(row["week"]).date())
            out.append(rec)
    return out


def e6_records(r: dict) -> list[dict]:
    """E6 as records: plan spend (Interventions.plan_2025 units), bounds and
    realised spend by channel for the oracle and the current plan, incremental
    sales of each, the paired gain, and tv's floor."""
    out = []

    def rec(**kw):
        d = dict.fromkeys(KEYS)
        d.update(estimand="E6", horizon=str(PLAN_YEAR), **kw)
        out.append(d)

    for name, plan, real in (("oracle", r["plan"], r["spend_realized"]),
                             ("current", r["current"], r["current_spend_realized"])):
        for c in plan:
            note = None
            if c == "tv" and name == "oracle":
                note = "at the tv floor" if r["tv_at_floor"] else "above the tv floor"
            rec(quantity="plan_spend", channel=c, plan=name, value=plan[c], note=note)
            rec(quantity="spend_realized", channel=c, plan=name, value=real[c])
        rec(quantity="incr_sales", plan=name, value=r["incr_sales" if name == "oracle" else "current_incr_sales"],
            mcse=r["mcse" if name == "oracle" else "current_mcse"])
    for c in r["plan"]:
        rec(quantity="lower", channel=c, value=r["lower"][c])
        rec(quantity="upper", channel=c, value=r["upper"][c])
    rec(quantity="gain", plan="oracle", value=r["gain"], mcse=r["gain_mcse"],
        note="oracle minus current, paired over the same worlds")
    rec(quantity="tv_floor", channel="tv", value=r["tv_floor"],
        note=f"0.70 x current tv plan (ruling R41, tv_min {r['tv_min']:g}); tv_at_floor {str(r['tv_at_floor']).lower()}")
    return out


def sha256_lf(path: Path) -> str:
    """sha256 of a text file with LF line endings, as git commits it."""
    return hashlib.sha256(path.read_bytes().replace(b"\r\n", b"\n")).hexdigest()


def code_hashes() -> dict[str, str]:
    files = sorted((ROOT / "mixsim").glob("*.py")) + [CONFIG, EXPERIMENTS]
    return {p.relative_to(ROOT).as_posix(): sha256_lf(p) for p in files}


def panel_digest(frame: pd.DataFrame) -> str:
    """sha256 over column names and raw column values, in column order."""
    h = hashlib.sha256()
    for col in frame.columns:
        h.update(col.encode())
        v = frame[col].to_numpy()
        if v.dtype == object:
            h.update("\x1f".join(map(str, v)).encode())
        else:
            h.update(np.ascontiguousarray(v).tobytes())
    return h.hexdigest()


def data_relative(path: Path) -> str:
    """The path relative to $MIX_DATA, with forward slashes, so the committed manifest holds no
    local folder; a path outside $MIX_DATA is kept as given."""
    try:
        return Path(path).resolve().relative_to(Path(MIX_DATA).resolve()).as_posix()
    except ValueError:
        return Path(path).as_posix()


def write_world(outdir: Path, name: str, cfg: dict, seed: int, iv: Interventions) -> dict:
    """Simulate and write the canonical world; returns what the manifest records."""
    t0 = time.perf_counter()
    world = simulate(cfg, seed, iv)
    world.write(outdir)
    controls(cfg).to_parquet(outdir / "controls.parquet", index=False)
    meta = {"world": name, "scenario": cfg["scenario"], "seed": seed,
            "geo_tests": [asdict(t) for t in iv.geo_tests], "journey_people": iv.journey_people}
    (outdir / "world.json").write_text(json.dumps(meta, indent=2), encoding="utf-8")
    obs = world.observed()
    return {"path": data_relative(outdir), "seed": seed, "journey_people": iv.journey_people,
            "panel_rows": len(obs.panel), "panel_digest": panel_digest(obs.panel),
            "journey_rows_observed": obs.journeys.num_rows, "journey_rows_full": world.journeys.num_rows,
            "seconds": round(time.perf_counter() - t0, 1)}


def seconds_per_world(cfg: dict, seed: int, iv: Interventions, n: int = 3) -> float:
    t0 = time.perf_counter()
    for i in range(n):
        expected_panel(cfg, seed + i, iv)
    return (time.perf_counter() - t0) / n


def start_manifest(out: Path, resume: bool, n_rep: int, keep_world: bool) -> dict:
    """What a run keeps of the manifest already in `out`: all of it on resume, only the record of
    the canonical world when that world is not rewritten (`keep_world`). Raises ValueError when
    resume would keep estimand files made by other code, configs or reps."""
    path = out / "manifest.json"
    old = json.loads(path.read_text(encoding="utf-8")) if path.exists() else {}
    if resume:
        kept = sorted(p.name for p in out.glob("E[1-7].json"))
        same = old.get("sha256") == code_hashes() and old.get("n_rep") == n_rep
        if kept and not same:
            raise ValueError(f"--resume would keep {', '.join(kept)} of {out}, made by other code, configs or "
                             "--reps than this run's (manifest.json, sha256 and n_rep): run without --resume")
        return old
    return {"canonical_world": old["canonical_world"]} if keep_world and "canonical_world" in old else {}


def main(argv: list[str] | None = None) -> None:
    ap = argparse.ArgumentParser(description="Truth by intervention E1 to E7 of a frozen world")
    ap.add_argument("--world", required=True, choices=sorted(WORLDS))
    ap.add_argument("--reps", type=int, default=20)
    ap.add_argument("--jobs", type=int, default=6)
    ap.add_argument("--skip-world", action="store_true", help="do not rewrite the canonical world")
    ap.add_argument("--resume", action="store_true", help="keep estimand files already written")
    ap.add_argument("--out", type=Path, default=None)
    a = ap.parse_args(argv)
    spec = WORLDS[a.world]
    out = a.out or ROOT / "results" / "truth" / a.world
    out.mkdir(parents=True, exist_ok=True)
    cfg = load_config(CONFIG, spec["scenario"])
    seed, n = spec["seed"], a.reps
    tests = load_experiments(spec["experiments"])
    base = Interventions(geo_tests=tests)
    man_path = out / "manifest.json"
    world_dir = MIX_DATA / a.world / spec["scenario"] / "rep_0"
    keep_world = a.skip_world and (world_dir / "world.json").exists()
    man = start_manifest(out, a.resume, n, keep_world)
    man.update({
        "world": a.world, "scenario": spec["scenario"], "seed": seed, "n_rep": n, "seeds": [seed, seed + n - 1],
        "base_interventions": [asdict(t) for t in tests],
        "conventions": {
            "value": "mean over the reps of expected (noiseless) sales, common random numbers within each rep",
            "rep0": "the canonical world's own value (seed 20261216)",
            "spend": "realised spend of the panel (ruling R26)",
            "spend_floor": f"ratios with a spend denominator below R$ {SPEND_FLOOR:,.0f} are null, note {TOO_SMALL!r} "
                           "(ruling R36): spend in the window for an iROAS, spend changed for a marginal ROAS or test",
            "E1": f"channel off in every UF and week of {TRUTH_YEAR} against the canonical world (its geo tests on); "
                  f"horizons {list(HORIZONS)}: lost sales from the first week of {TRUTH_YEAR} to 13 weeks after its "
                  "last, or to the last week of the grid (2025-12-29)",
            "E2": f"{TRUTH_YEAR} sales from 10% more of the channel's buying in every week, over the realised "
                  f"{TRUTH_YEAR} spend it adds (steady state, slope of E3 at 1)",
            "E3": f"{TRUTH_YEAR} sales with the channel's buying times mult in every week minus with it off; brand "
                  "search stops at its coverage cap (1.25x)",
            "E4": "each test's lift in its treated UFs and weeks, the world with all three tests against the same "
                  "world without that test; lift_pct over the lower-spend arm; iroas over the spend changed",
            "E5": "purchases and sales a channel brings inside the journey window, channel off in the weeks touching "
                  f"it, in a sample of {Interventions().journey_people:,} people; partial weeks "
                  f"{[str(w.date()) for w in journey_weeks(cfg)[0][[0, -1]]]} count by their days in the window",
            "E6": f"best {PLAN_YEAR} plan (Interventions.plan_2025 units) for the mean of the reps, total fixed at "
                  "the team's plan, every channel within +-30%, tv_min 0 (ruling R41), brand search at most 1.25x "
                  "(coverage cap); SLSQP from the current plan and 3 random starts",
            "E7": f"expected national sales of each {PLAN_YEAR} week under the current and the oracle plans",
            "scenario_f": "the truth covers every grid week in the scenario's UFs; for scenario f, whose observed "
                          "weeks end in 2024, 2025 is a hold-out only the truth sees",
        },
        "versions": {"python": platform.python_version(), "numpy": np.__version__, "pandas": pd.__version__,
                     "scipy": scipy.__version__},
    })
    runtime = man.setdefault("runtime_s", {})

    if not keep_world:
        print(f"writing the canonical world to {world_dir} ...", flush=True)
        man["canonical_world"] = write_world(world_dir, a.world, cfg, seed,
                                            Interventions(geo_tests=tests, journeys=True))
    man["seconds_per_world"] = round(seconds_per_world(cfg, seed, base), 3)

    def save():
        man["sha256"] = code_hashes()
        man["created"] = str(date.today())
        man_path.write_text(json.dumps(man, indent=2), encoding="utf-8")

    def done(e: str) -> bool:
        return a.resume and (out / f"{e}.json").exists()

    def run(e: str, fn):
        if done(e):
            print(f"{e}: kept", flush=True)
            return
        t0 = time.perf_counter()
        recs = fn()
        runtime[e] = round(time.perf_counter() - t0, 1)
        (out / f"{e}.json").write_text(json.dumps(recs, indent=1, allow_nan=False), encoding="utf-8")
        save()
        print(f"{e}: {len(recs)} records, {runtime[e]:.0f} s", flush=True)

    run("E1", lambda: records("E1", truth_e1(cfg, seed, n, base=base, n_jobs=a.jobs)))
    run("E2", lambda: records("E2", truth_e2(cfg, seed, n, base=base, n_jobs=a.jobs)))
    run("E3", lambda: records("E3", truth_e3(cfg, seed, n, base=base, n_jobs=a.jobs)))
    run("E4", lambda: records("E4", truth_e4(cfg, seed, n, tests, n_jobs=a.jobs)))
    run("E5", lambda: records("E5", truth_e5(cfg, seed, n, base=base, n_jobs=a.jobs)))

    def e6():
        r = truth_e6(cfg, seed, n, None, tv_min=TV_MIN, base=base, n_jobs=a.jobs)
        man["e6"] = {k: r[k] for k in ("total", "max_change", "tv_min", "tv_floor", "tv_at_floor", "starts")}
        return e6_records(r)

    run("E6", e6)

    def e7():
        e6 = json.loads((out / "E6.json").read_text(encoding="utf-8"))
        oracle = {r["channel"]: r["value"] for r in e6 if r["quantity"] == "plan_spend" and r["plan"] == "oracle"}
        plans = {"current": team_plan_2025(cfg), "oracle": oracle}
        return records("E7", truth_e7(cfg, seed, n, plans, base=base, n_jobs=a.jobs))

    run("E7", e7)
    save()
    print(f"truth of {a.world} written to {out}")


if __name__ == "__main__":
    main()
