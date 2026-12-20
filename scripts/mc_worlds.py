"""Monte Carlo worlds of Task 12 (spec section 5, ADEMP): one world per scenario
and rep, with its geo tests re-drawn, its marts built and its truth by
intervention.

Usage (from the repo root):
    python -X utf8 -m scripts.mc_worlds --scenario a --reps 100 --journey-people 200000
                                        --out $MIX_DATA/mc --resume [--start 0] [--jobs 4]

Rep r of every scenario uses seed MC_SEED + r: common random numbers across
scenarios, and between a world and its truth. Rep folder <out>/<scenario>/rep_NNN:

- world/: panel.parquet, campaigns.parquet, journeys.parquet (the tracked rows,
  the observed export; its metadata holds the journey sample per UF),
  controls.parquet and world.json (scenario, seed, the rep's geo tests). The
  oracle journeys_full.parquet is deleted at once: the Monte Carlo scores the
  observed arm only.
- design.yaml: the rep's geo tests in the format of configs/experiments.yaml's
  tests (ufs, controls, buffer, exclude, exclude_donors, window, scale), read by
  scripts/build_marts.py and r/mc.R.
- mixmarts.duckdb: the marts, built by scripts/build_marts.py from the rep's raw
  exports with the oracle campaign mapping. The careful mart of world-v1 equals
  that mapping campaign by campaign (ruling R69); classification error is Task
  8's and is not measured again per rep. The raw exports, the _oracle folder
  and dbt's target folder are deleted once the marts are built.
- truth.json: E1, E2, E4 and E5 of this world, as scripts/truth.py writes them,
  from one rep at the rep's seed. E5 is for the rep's own journey sample of
  --journey-people people.
- done.json: written last, with the stage timings. --resume skips reps that
  have it; a rep folder without it is written again from scratch, except
  r/mc.R's checkpoints (est/), which a regenerated rep keeps.

r/mc.R reads the marts, design.yaml and the journeys' metadata, checkpoints
each method, then deletes journeys.parquet and the marts (ruling R8:
$MIX_DATA/mc is capped at 5 GB; common random numbers make a regenerated rep
identical).

Geo tests (ruling R18): in every rep the treated UFs of T1 to T3 are drawn
again under the Task 5 rule of configs/experiments.yaml. The rule keeps the
same strata, pool, sizes, weeks and scale. Shock exclusions are read from
rule.shock_exclusions, never from a copy in code (carries 6). Each test keeps
at least min_donors controls, within max_tries tries. T3's buffer is the set
of neighbours of its treated UFs (buffer_rule neighbors_of_treated,
public/uf_adjacency.csv). The yaml `buffer` of T3 lists world-v1's drawn
buffer, not part of the rule, whose fixed buffer is empty (carries 7). Each
test draws from the stream named by its `stream`, from the rep seed, with
numpy's generator. R drew world-v1's sets with its own generator; the two
share allocate_strata (carries 5), not the draws.

Scenario f (5 UFs) cannot follow the rule (T1 alone needs 6 treated UFs and 8
controls), so it runs no geo tests (ruling R86, NO_GEO_TESTS): its reps have
the world, the marts and E1, E2 and E5, and no E4. draw_design still refuses
any scenario the rule cannot run in, so no other scenario loses its tests.
"""
from __future__ import annotations

import argparse
import json
import shutil
import time
from dataclasses import asdict
from pathlib import Path

import pandas as pd
import yaml
from joblib import Parallel, delayed

from mixsim import MIX_DATA
from mixsim.anchors import ROOT
from mixsim.interventions import EXPERIMENTS, GeoTest, Interventions
from mixsim.truth import truth_e1, truth_e2, truth_e4, truth_e5
from mixsim.world import load_config, simulate, stream

MC_SEED = 31120000                       # rep r: MC_SEED + r in every scenario
CONFIG = ROOT / "configs" / "world.yaml"
ADJACENCY = ROOT / "public" / "uf_adjacency.csv"
DONE = "done.json"
CAP_GB = 5.0                             # ruling R8
REP_GB = 0.1                             # one rep before r/mc.R consumes it (measured 63 MB: marts 50, world 13)
SCENARIOS = ("a", "b", "c", "d", "e", "f")
NO_GEO_TESTS = {"f": "no geo tests: a 5-UF advertiser cannot meet the Task 5 rule (T1 alone needs 6 treated UFs "
                     "from the pool and 8 controls), ruling R86"}


def rep_seed(rep: int) -> int:
    return MC_SEED + rep


def rep_dir(out: Path, scenario: str, rep: int) -> Path:
    return Path(out) / scenario / f"rep_{rep:03d}"


def load_design(path: Path = EXPERIMENTS) -> dict:
    """configs/experiments.yaml as written by r/design_tests.R (read only, R44)."""
    with open(path, encoding="utf-8") as f:
        return yaml.safe_load(f)


def load_adjacency(path: Path = ADJACENCY) -> dict[str, list[str]]:
    a = pd.read_csv(path)
    return {u: str(n).split() for u, n in zip(a.uf, a.neighbors)}


# ---------------------------------------------------------------- the Task 5 rule

def allocate_strata(sizes: dict[int, int], n: int) -> dict[int, int]:
    """Treated UFs per stratum, as R's allocate_strata (r/mixfit/R/geo.R): one
    per stratum when n >= the number of strata, then one at a time to the
    stratum furthest below its proportional quota (ties: larger stratum, then
    lower group number). `sizes`: pool UFs by group number."""
    total = sum(sizes.values())
    if n > total:
        raise ValueError(f"n_treat {n} is more than the {total} UFs in the pool")
    groups = sorted(sizes)
    quota = {g: sizes[g] / total * n for g in groups}
    alloc = {g: (1 if n >= len(groups) else 0) for g in groups}
    while sum(alloc.values()) < n:
        open_ = [g for g in groups if alloc[g] < sizes[g]]
        pick = min(open_, key=lambda g: (-(quota[g] - alloc[g]), -sizes[g], g))
        alloc[pick] += 1
    return alloc


def fixed_buffer(rule: dict) -> list[str]:
    """The rule's fixed buffer: empty in the Task 5 design (the rule has no such
    key). A test's yaml `buffer` is its drawn buffer in world-v1 (T3's
    neighbours), not part of the rule (carries 7)."""
    return sorted(rule.get("buffer") or [])


def shock_excluded(rule: dict, test: dict, units: list[str]) -> list[str]:
    """UFs of rule.shock_exclusions in neither arm of `test`: those whose shock
    starts on or before the test's last day (its last Monday + 6 days), ruling
    R35."""
    last = pd.Timestamp(test["end"]) + pd.Timedelta(days=6)
    shocks = (rule.get("shock_exclusions") or {}).get("shocks") or []
    return sorted({s["uf"] for s in shocks if s["uf"] in units and pd.Timestamp(s["from"]) <= last})


def draw_test(rule: dict, test: dict, units: list[str], seed: int, adjacency: dict[str, list[str]]) -> dict:
    """One draw of `test`'s treated UFs under `rule` from stream test['stream']
    of `seed`: allocation by stratum (allocate_strata), uniform without
    replacement within a stratum, redrawn while fewer than min_donors controls
    remain. Returns the test with ufs, controls, buffer, exclude,
    exclude_donors and the tries it took."""
    exclude = shock_excluded(rule, test, units)
    fixed = fixed_buffer(rule)
    pool = sorted(u for u in rule["pool"] if u in units and u not in exclude and u not in fixed)
    n = int(test["n_treat"])
    donors = int(rule["min_donors"])
    room = len(units) - len(exclude) - len(fixed)
    if n > len(pool) or n + donors > room:
        raise ValueError(
            f"test {test['test_id']} needs {n} treated UFs from the pool and {donors} controls under the Task 5 "
            f"rule; this scenario has {len(units)} UFs ({len(pool)} in the pool after exclusions): the rule cannot "
            f"run here")
    by: dict[int, list[str]] = {}
    for u in pool:
        by.setdefault(int(rule["strata"][u]), []).append(u)
    alloc = allocate_strata({g: len(by[g]) for g in sorted(by)}, n)
    rng = stream(seed, test["stream"])
    spill_rule = test.get("buffer_rule") == "neighbors_of_treated"
    for tries in range(1, int(rule["max_tries"]) + 1):
        treat = sorted(str(u) for g in sorted(alloc) for u in rng.choice(by[g], size=alloc[g], replace=False))
        spill = {v for u in treat for v in adjacency[u]} - set(treat) - set(exclude) if spill_rule else set()
        buffer = sorted((set(fixed) | spill) & set(units))
        control = sorted(set(units) - set(treat) - set(exclude) - set(buffer))
        if len(control) >= donors:
            keys = ("test_id", "channel", "scale", "start", "end", "weeks", "n_treat", "buffer_rule", "stream")
            out = {k: test[k] for k in keys if k in test}
            out.update(ufs=treat, controls=control, exclude=exclude, buffer=buffer,
                       exclude_donors=sorted(set(exclude) | set(buffer)), pool=pool, tries=tries)
            return out
    raise ValueError(f"no draw of {n} UFs for {test['test_id']} left {donors} controls in {rule['max_tries']} tries")


def draw_design(design: dict, cfg: dict, seed: int, adjacency: dict[str, list[str]]) -> list[dict]:
    """The geo tests of one rep (ruling R18): every test of `design` drawn
    again under its rule in the scenario's UFs."""
    units = sorted(cfg["ufs"])
    missing = set(units) - set(design["rule"]["strata"])
    if missing:
        raise ValueError(f"UFs without a stratum in the design rule: {sorted(missing)}")
    return [draw_test(design["rule"], t, units, seed, adjacency) for t in design["tests"]]


def rep_tests(scenario: str, design: dict, cfg: dict, seed: int, adjacency: dict[str, list[str]]) -> list[dict]:
    """The geo tests of one rep of `scenario`: none in a scenario of
    NO_GEO_TESTS (ruling R86), otherwise draw_design."""
    if scenario in NO_GEO_TESTS:
        return []
    return draw_design(design, cfg, seed, adjacency)


def geo_tests(tests: list[dict]) -> list[GeoTest]:
    return [GeoTest(t["test_id"], t["channel"], list(t["ufs"]), str(t["start"]), str(t["end"]), float(t["scale"]))
            for t in tests]


# ---------------------------------------------------------------- truth

def check_e4_tests(base: Interventions, tests: list[GeoTest]) -> None:
    """mixsim's truth_e4 applies a test twice when `base` already holds one with
    its test_id (truth.py, frozen by R44), so the Monte Carlo checks before it
    calls it (carries 4)."""
    ids = [t.test_id for t in base.geo_tests] + [t.test_id for t in tests]
    dup = sorted({i for i in ids if ids.count(i) > 1})
    if dup:
        raise ValueError(f"truth_e4: test ids {dup} appear twice between base.geo_tests and tests")


def truth_records(cfg: dict, seed: int, tests: list[GeoTest], people: int) -> list[dict]:
    """E1, E2, E4 and E5 of the world with seed `seed` running `tests` (one rep
    at that seed, so the truth shares the world's draws)."""
    from scripts.truth import records

    base = Interventions(geo_tests=tests)
    e4_base = Interventions()
    check_e4_tests(e4_base, tests)
    e4 = records("E4", truth_e4(cfg, seed, 1, tests, base=e4_base)) if tests else []   # R86: no tests, no E4
    return (records("E1", truth_e1(cfg, seed, 1, base=base))
            + records("E2", truth_e2(cfg, seed, 1, base=base))
            + e4
            + records("E5", truth_e5(cfg, seed, 1, base=base, people=people)))


# ---------------------------------------------------------------- one rep

def write_rep(scenario: str, rep: int, out: Path, people: int) -> dict:
    """Write rep `rep` of `scenario` (see the module docstring); returns done.json."""
    from mixraw.raw import write_raw
    from scripts.build_marts import build
    from scripts.pilot_world import controls

    d = rep_dir(out, scenario, rep)
    d.mkdir(parents=True, exist_ok=True)
    for child in d.iterdir():             # an interrupted or consumed rep is written again from scratch;
        if child.name == "est":           # r/mc.R's checkpoints stay (the same seed gives the same world)
            continue
        shutil.rmtree(child) if child.is_dir() else child.unlink()
    t: dict[str, float] = {}
    t0 = time.perf_counter()

    def lap(name: str) -> None:
        nonlocal t0
        t[name] = round(time.perf_counter() - t0, 2)
        t0 = time.perf_counter()

    cfg = load_config(CONFIG, scenario)
    seed = rep_seed(rep)
    tests = rep_tests(scenario, load_design(), cfg, seed, load_adjacency())
    geo = geo_tests(tests)
    rule = NO_GEO_TESTS.get(scenario, "configs/experiments.yaml rule, drawn again from the rep seed (ruling R18)")
    (d / "design.yaml").write_text(yaml.safe_dump(
        {"scenario": scenario, "rep": rep, "seed": seed, "rule": rule, "tests": tests},
        sort_keys=False), encoding="utf-8")
    lap("draw")
    world = simulate(cfg, seed, Interventions(geo_tests=geo, journeys=True, journey_people=people))
    lap("simulate")
    wdir = d / "world"
    world.write(wdir)
    (wdir / "journeys_full.parquet").unlink(missing_ok=True)   # oracle view: never needed here
    controls(cfg).to_parquet(wdir / "controls.parquet", index=False)
    (wdir / "world.json").write_text(json.dumps(
        {"scenario": scenario, "seed": seed, "rep": rep, "journey_people": people,
         "geo_tests": [asdict(g) for g in geo]}, indent=2), encoding="utf-8")
    lap("write")
    write_raw(world, d / "raw", seed, careful_truth=True)
    lap("raw")
    build(d / "raw", d / "mixmarts.duckdb", world_dir=wdir, design=d / "design.yaml",
          mapping=d / "_oracle" / "oracle_channel_mapping.csv", mapping_arm="oracle")
    for junk in (d / "raw", d / "_oracle", d / "mixmarts.dbt"):
        shutil.rmtree(junk, ignore_errors=True)
    lap("marts")
    truth = truth_records(cfg, seed, geo, people)
    (d / "truth.json").write_text(json.dumps(truth, indent=1), encoding="utf-8")
    lap("truth")
    size = sum(f.stat().st_size for f in d.rglob("*") if f.is_file())
    done = {"scenario": scenario, "rep": rep, "seed": seed, "journey_people": people, "seconds": t,
            "seconds_total": round(sum(t.values()), 2), "bytes": size,
            "tries": {x["test_id"]: x["tries"] for x in tests}}
    (d / DONE).write_text(json.dumps(done, indent=2), encoding="utf-8")
    return done


def folder_gb(path: Path) -> float:
    path = Path(path)
    if not path.exists():
        return 0.0
    return sum(f.stat().st_size for f in path.rglob("*") if f.is_file()) / 1e9


def run(scenario: str, reps: int, out: Path, people: int, resume: bool, *, start: int = 0, jobs: int = 1,
        writer=None, cap_gb: float = CAP_GB) -> list[int]:
    """Write reps start .. start + reps - 1 of `scenario`; with `resume`, skip
    reps whose done.json exists, otherwise refuse them. Refuses a batch that
    would take `out` past `cap_gb` (ruling R8, about REP_GB a rep until r/mc.R
    consumes it). Returns the reps written."""
    writer = write_rep if writer is None else writer
    todo = []
    for r in range(start, start + reps):
        if (rep_dir(out, scenario, r) / DONE).exists():
            if resume:
                continue
            raise FileExistsError(f"{rep_dir(out, scenario, r)} is done: pass --resume to skip done reps")
        todo.append(r)
    need = folder_gb(out) + REP_GB * len(todo)
    if todo and need > cap_gb:
        raise RuntimeError(f"{len(todo)} reps would take {out} to about {need:.1f} GB, past the {cap_gb} GB cap "
                           f"(ruling R8): let r/mc.R consume done reps first, or ask for fewer")
    if jobs > 1 and len(todo) > 1:
        Parallel(n_jobs=jobs)(delayed(writer)(scenario, r, out, people) for r in todo)
    else:
        for r in todo:
            writer(scenario, r, out, people)
    return todo


def main(argv: list[str] | None = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--scenario", required=True, choices=SCENARIOS)
    ap.add_argument("--reps", type=int, required=True)
    ap.add_argument("--journey-people", type=int, default=200_000)
    ap.add_argument("--out", type=Path, default=MIX_DATA / "mc")
    ap.add_argument("--resume", action="store_true")
    ap.add_argument("--start", type=int, default=0)
    ap.add_argument("--jobs", type=int, default=1)
    a = ap.parse_args(argv)
    if ROOT.resolve() in a.out.resolve().parents or a.out.resolve() == ROOT.resolve():
        raise SystemExit(f"--out {a.out} is inside the repo: Monte Carlo worlds go under $MIX_DATA")
    t0 = time.perf_counter()
    done = run(a.scenario, a.reps, a.out, a.journey_people, a.resume, start=a.start, jobs=a.jobs)
    print(json.dumps({"scenario": a.scenario, "written": done, "seconds": round(time.perf_counter() - t0, 1)}))


if __name__ == "__main__":
    main()
