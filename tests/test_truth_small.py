"""The truth on small ground: E2 and E4 against their definitions on a 5-UF world, the E6
optimizer on a response with a known answer, the records of results/truth, and what
scripts/truth.py keeps between runs."""
import json

import numpy as np
import pandas as pd
import pytest

import mixsim.truth as mt
import scripts.truth as st
from mixsim.anchors import ROOT
from mixsim.interventions import GeoTest, Interventions
from mixsim.world import expected_panel, load_config, stream

CFG = load_config(ROOT / "configs" / "world.yaml", "a")
SMALL = {**CFG, "ufs": ["SP", "RJ", "BA", "AC", "RS"]}
SEED = 20261216


def _sales(panel: pd.DataFrame) -> pd.Series:
    return panel.orders * CFG["demand"]["aov"] * (1.0 - panel.promo_depth)


def test_e2_is_the_step_of_the_e3_curve():
    """E2 is the step from 1.0 to 1.1 of the E3 curve, in sales and in spend, and its ratio."""
    e2 = mt.truth_e2(SMALL, SEED, 1, channels=["social"]).iloc[0]
    e3 = mt.truth_e3(SMALL, SEED, 1, grid=np.array([0.0, 1.0, 1.1]), channels=["social"]).set_index("mult")
    assert e2.d_sales == pytest.approx(e3.incr_sales[1.1] - e3.incr_sales[1.0], rel=1e-6)
    assert e2.d_spend == pytest.approx(e3.spend[1.1] - e3.spend[1.0], rel=1e-6)
    assert e2.mroas == pytest.approx(e2.d_sales / e2.d_spend) and e2.mroas > 0 and e2.note is None
    assert e2.mroas < e3.incr_sales[1.0] / e3.spend[1.0]          # diminishing returns


@pytest.mark.parametrize("scale", [0.0, 1.5])
def test_e4_is_the_lift_in_the_treated_cells(scale):
    """E4, worked out from two runs of the world: sales of the higher-spend arm minus the lower's in
    the treated UFs and weeks, over the spend changed there; the other test runs in both arms."""
    test = GeoTest("X", "social", ["SP", "BA"], "2024-08-05", "2024-09-23", scale)
    other = GeoTest("Y", "tv", ["RJ"], "2024-08-05", "2024-09-23", 0.0)
    e4 = mt.truth_e4(SMALL, SEED, 1, [test, other]).set_index("test_id").loc["X"]
    on = expected_panel(SMALL, SEED, Interventions(geo_tests=[test, other]))
    off = expected_panel(SMALL, SEED, Interventions(geo_tests=[other]))
    cells = on.uf.isin(test.ufs) & on.week.between(test.start, test.end)
    with_test, without = _sales(on)[cells].sum(), _sales(off)[cells].sum()
    high, low = max(with_test, without), min(with_test, without)
    assert (with_test > without) == (scale > 1)
    changed = abs((on.spend_social - off.spend_social)[cells].sum())
    assert e4.lift_sales == pytest.approx(high - low) and e4.lift_sales > 0
    assert e4.lift_pct == pytest.approx(100 * (high - low) / low)
    assert e4.spend_changed == pytest.approx(changed) and e4.iroas == pytest.approx((high - low) / changed)


def test_feasible_starts_hold_the_total_and_the_bounds():
    cur = np.array([36.0, 14.0, 18.0, 10.0])
    lo, hi = np.full(4, 0.7), np.array([1.3, 1.3, 1.3, 1.25])
    rng = stream(SEED, "e6_starts")
    starts = [mt._feasible_start(rng, lo, hi, cur, cur.sum()) for _ in range(20)]
    for m in starts:
        assert m @ cur == pytest.approx(cur.sum(), rel=1e-9)
        assert (m >= lo).all() and (m <= hi).all()
    assert np.std([m[0] for m in starts]) > 0.02                  # they are not one start repeated


@pytest.fixture(scope="module")
def e6():
    """E6 on a stand-in for the generator: sales add w x sqrt(plan) by channel, so inside the bounds
    the best plan gives each channel a share in proportion to w squared."""
    cur = mt.team_plan_2025(CFG)
    tilt = dict(zip(cur, (1.05, 1.0, 0.95, 1.0, 1.0, 1.05, 1.0)))
    w = {c: tilt[c] * np.sqrt(v) for c, v in cur.items()}

    def rep(seed, cfg, base, plan):
        if plan is None:
            return 1e9, {}
        return 1e9 + 5 * sum(w[c] * np.sqrt(x) for c, x in plan.items()) * (1 + (seed % 7) / 100), dict(plan)

    with pytest.MonkeyPatch.context() as mp:
        mp.setattr(mt, "_plan_year_rep", rep)
        r = mt.truth_e6(CFG, SEED, 3, None, tv_min=0.0, n_random=2)
    total = sum(cur.values())
    best = {c: total * w[c] ** 2 / sum(v**2 for v in w.values()) for c in cur}
    return r, best


def test_e6_finds_the_known_best_plan_from_random_starts(e6):
    r, best = e6
    assert len(r["starts"]) == 3 and len({s["x0"]["tv"] for s in r["starts"]}) == 3
    assert sum(r["plan"].values()) == pytest.approx(r["total"], rel=1e-6)
    for c in best:
        assert r["lower"][c] < best[c] < r["upper"][c]
        assert r["plan"][c] == pytest.approx(best[c], rel=0.03), c
    assert r["gain"] > 0 and r["gain"] == pytest.approx(r["incr_sales"] - r["current_incr_sales"])


def test_truth_records_have_the_layout_of_the_committed_files(e6):
    """Each table becomes one record per row and quantity with the same keys in the same order as
    results/truth/world-v1; NaN becomes null."""
    folder = ROOT / "results" / "truth" / "world-v1"
    table = pd.DataFrame({"test_id": ["T1", "T2"], "channel": ["tv", "social"], "lift_sales": [5.0, 7.0],
                          "mcse": [0.5, float("nan")], "rep0": [4.0, 6.0], "lift_pct": [1.0, 2.0],
                          "lift_pct_mcse": [0.1, 0.2], "spend_changed": [10.0, 20.0], "iroas": [0.5, float("nan")],
                          "iroas_mcse": [0.1, float("nan")], "note": [None, mt.TOO_SMALL]})
    recs = st.records("E4", table)
    old = json.loads((folder / "E4.json").read_text(encoding="utf-8"))
    assert len(recs) == 2 * len(st.LAYOUT["E4"])
    assert all(list(r) == st.KEYS == list(old[0]) for r in recs)
    assert [r["quantity"] for r in recs[:4]] == [r["quantity"] for r in old[:4]]
    last = recs[-1]
    assert (last["quantity"], last["value"], last["mcse"], last["note"]) == ("iroas", None, None, mt.TOO_SMALL)
    assert recs[0]["value"] == 5.0 and recs[0]["rep0"] == 4.0 and recs[4]["mcse"] is None
    week = st.records("E7", pd.DataFrame({"plan": ["current"], "week": [pd.Timestamp("2025-01-06")], "sales": [1.0],
                                          "mcse": [0.1], "rep0": [1.1]}))[0]
    assert week["week"] == "2025-01-06" and week["plan"] == "current"

    mine = st.e6_records(e6[0])
    old = json.loads((folder / "E6.json").read_text(encoding="utf-8"))
    assert [(list(r), r["quantity"], r["channel"], r["plan"]) for r in mine] == \
        [(list(r), r["quantity"], r["channel"], r["plan"]) for r in old]


def test_manifest_kept_between_runs(tmp_path):
    """--skip-world keeps the record of the canonical world; --resume keeps everything, unless the
    estimand files on disk come from other code, configs or reps."""
    assert st.start_manifest(tmp_path, resume=True, n_rep=20, keep_world=True) == {}
    man = {"n_rep": 20, "sha256": st.code_hashes(), "canonical_world": {"path": "w"}, "runtime_s": {"E1": 1.0}}
    path = tmp_path / "manifest.json"
    path.write_text(json.dumps(man), encoding="utf-8")
    (tmp_path / "E1.json").write_text("[]", encoding="utf-8")
    assert st.start_manifest(tmp_path, resume=False, n_rep=20, keep_world=True) == {"canonical_world": {"path": "w"}}
    assert st.start_manifest(tmp_path, resume=False, n_rep=20, keep_world=False) == {}
    assert st.start_manifest(tmp_path, resume=True, n_rep=20, keep_world=True) == man
    with pytest.raises(ValueError, match="E1.json"):
        st.start_manifest(tmp_path, resume=True, n_rep=5, keep_world=True)
    path.write_text(json.dumps({**man, "sha256": {"mixsim/world.py": "0"}}), encoding="utf-8")
    with pytest.raises(ValueError, match="without --resume"):
        st.start_manifest(tmp_path, resume=True, n_rep=20, keep_world=True)
