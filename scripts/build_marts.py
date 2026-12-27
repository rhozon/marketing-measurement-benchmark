"""Build the dbt marts on DuckDB from the raw exports of `mixraw.write_raw`.

Usage (from the repo root):
    python -X utf8 scripts/build_marts.py --raw <dir> --duckdb <file> --mapping <csv> [--careless]
                                          [--mapping-arm <name>] [--world <dir>] [--design <yaml>]
                                          [--with-oracle] [--incremental]

The careful arm writes the schemas staging, intermediate and marts of the DuckDB
file. `--careless` sets the dbt var `careless`: dedup, the unit fix and the
timezone fix are skipped, and the same models are written under `careless_*`
schemas of the same file, so both arms sit side by side. The careless
arm has no `journeys` mart, which does not depend on those fixes, and skips the
dbt tests tagged `careful_only`, which it would fail by design.

`--mapping` is the campaign-to-channel file (columns `campaign_id`, `channel`) that gives the
channel of the search and display campaigns, which the exports do not say. It comes from the
classification (rules or embeddings) or, for the oracle arm,
`_oracle/oracle_channel_mapping.csv`; `--mapping-arm` names the source (default `unspecified`).

The build is a full refresh unless `--incremental` is given, which loads only the batches whose
`loaded_at` is newer than what staging holds (late restatements); a regenerated raw directory
needs the default.

`--world` is the world directory with controls.parquet, journeys.parquet and
journeys_full.parquet. Controls and journeys are built when their files exist.
`--with-oracle` also builds `staging.stg_journeys_oracle`, the untracked-journey
oracle that only the no-signal-loss arm of spec 4.1 may read; no mart reads it.
`--design` is the geo test design (configs/experiments.yaml by default).
"""
from __future__ import annotations

import argparse
import csv
import json
import os
import sys
from pathlib import Path

import yaml

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from mixsim.truth import team_plan_2025  # noqa: E402
from mixsim.world import load_config  # noqa: E402

DBT = ROOT / "dbt"
ARMS = {"treated": "ufs", "control": "controls", "buffer": "buffer", "excluded": "exclude"}


def _posix(p) -> str:
    return Path(p).resolve().as_posix()


def write_design(design: Path, scenario: str, out: Path) -> None:
    """design_tests.csv (test arms by UF) and team_plan.csv (next year's plan by channel)."""
    out.mkdir(parents=True, exist_ok=True)
    tests = yaml.safe_load(Path(design).read_text(encoding="utf-8"))["tests"]
    with open(out / "design_tests.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["test_id", "channel", "scale", "start", "end", "uf", "arm"])
        for t in tests:
            for arm, key in ARMS.items():
                for uf in t.get(key) or []:
                    w.writerow([t["test_id"], t["channel"], t["scale"], t["start"], t["end"], uf, arm])
    cfg = load_config(ROOT / "configs" / "world.yaml", scenario)
    with open(out / "team_plan.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["channel", "plan_year", "team_plan"])
        for c, v in team_plan_2025(cfg).items():
            w.writerow([c, 2025, v])


def build(raw: Path, duckdb: Path, careless: bool = False, world_dir: Path | None = None,
          design: Path | None = None, with_oracle: bool = False, incremental: bool = False,
          target_path: Path | None = None, *, mapping: Path, mapping_arm: str = "unspecified") -> dict:
    """Run `dbt build` on the raw exports; return {"ok", "target", "compiled"}.
    Raises RuntimeError naming the failed nodes when a model or test fails."""
    from dbt.adapters.duckdb.connections import DuckDBConnectionManager
    from dbt.adapters.factory import cleanup_connections, reset_adapters
    from dbt.cli.main import dbtRunner

    raw, duckdb = Path(raw), Path(duckdb)
    duckdb.parent.mkdir(parents=True, exist_ok=True)
    target = Path(target_path) if target_path else duckdb.with_suffix(".dbt")
    scenario = "a"
    if world_dir and (Path(world_dir) / "world.json").exists():
        scenario = json.loads((Path(world_dir) / "world.json").read_text(encoding="utf-8"))["scenario"]
    design_dir = duckdb.with_suffix(".design")
    write_design(Path(design) if design else ROOT / "configs" / "experiments.yaml", scenario, design_dir)
    wd = Path(world_dir) if world_dir else None
    variables = {
        "raw_dir": _posix(raw), "mapping_path": _posix(mapping), "mapping_arm": mapping_arm, "world_dir": _posix(wd) if wd else "", "design_dir": _posix(design_dir),
        "careless": careless, "with_oracle": with_oracle,
        "has_controls": bool(wd and (wd / "controls.parquet").exists()),
        "has_journeys": bool(wd and (wd / "journeys.parquet").exists()),
    }
    args = ["build", "--project-dir", str(DBT), "--profiles-dir", str(DBT), "--vars", json.dumps(variables),
            "--target-path", str(target), "--log-path", str(target / "logs"), "--no-use-colors", "--log-level", "warn"]
    if careless:
        args += ["--exclude", "tag:careful_only"]
    if not incremental:
        args += ["--full-refresh"]
    caller = os.environ.get("MIX_DUCKDB")
    os.environ["MIX_DUCKDB"] = str(duckdb)          # dbt/profiles.yml reads it
    try:
        res = dbtRunner().invoke(args)
    finally:
        if caller is None:
            del os.environ["MIX_DUCKDB"]
        else:
            os.environ["MIX_DUCKDB"] = caller
        cleanup_connections()
        reset_adapters()
        # dbt-duckdb (pinned in pyproject.toml) has no public call that closes its connection
        env, DuckDBConnectionManager._ENV = DuckDBConnectionManager._ENV, None
        if env is not None:         # DuckDB lets one process hold one configuration of a file
            env.close()
    if not res.success:
        failed = [f"{r.node.name}: {r.status}" for r in (res.result.results if res.result else [])
                  if str(r.status) not in ("success", "pass")]
        raise RuntimeError(f"dbt build failed: {res.exception or failed}")
    return {"ok": True, "target": target, "compiled": target / "compiled" / "mixmarts" / "models"}


def main(argv: list[str] | None = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--raw", required=True, type=Path)
    ap.add_argument("--duckdb", required=True, type=Path)
    ap.add_argument("--careless", action="store_true")
    ap.add_argument("--world", type=Path)
    ap.add_argument("--design", type=Path)
    ap.add_argument("--with-oracle", action="store_true")
    ap.add_argument("--mapping", required=True, type=Path)
    ap.add_argument("--mapping-arm", default="unspecified")
    ap.add_argument("--incremental", action="store_true")
    a = ap.parse_args(argv)
    build(a.raw, a.duckdb, a.careless, a.world, a.design, a.with_oracle, a.incremental,
          mapping=a.mapping, mapping_arm=a.mapping_arm)


if __name__ == "__main__":
    main()
