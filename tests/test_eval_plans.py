"""The 2025 plan constraint set (rulings R41, R43) and eval_plans' check of the
brand search cap before the generator runs."""
import json
import math

import pytest

from mixsim.anchors import ROOT
from mixsim.interventions import Interventions
from mixsim.truth import plan_cap, team_plan_2025
from mixsim.world import load_config
from scripts import eval_plans as ep

CFG = load_config(ROOT / "configs" / "world.yaml", "a")
SEED = 20261216
E6 = ROOT / "results" / "truth" / "world-v1" / "E6.json"


def _plan(name: str, brand_scale: float) -> dict:
    spend = team_plan_2025(CFG)
    spend["search_brand"] *= brand_scale
    return {"name": name, "spend": spend}


def test_brand_search_above_cap_gets_the_eval_plans_error(monkeypatch):
    def generator(*args, **kwargs):
        raise AssertionError("the generator ran before the plan was checked")

    monkeypatch.setattr(ep, "PlanEvaluator", generator)
    with pytest.raises(ValueError, match=r"plan 'brand up': search_brand .* 1\.3x .* cap .* 1\.25x") as err:
        ep.evaluate(CFG, [(SEED, Interventions())], [_plan("ok", 1.0), _plan("brand up", 1.3)])
    assert "interventions put the paid ad" not in str(err.value)


def test_plan_at_the_cap_evaluates():
    bounds = ep.plan_bounds(CFG)
    spend = team_plan_2025(CFG)
    spend["search_brand"] = bounds["search_brand"]["upper"]
    out = ep.evaluate(CFG, [(SEED, Interventions())], [{"name": "at cap", "spend": spend}])
    assert out[0]["plan"] == "at cap"
    assert math.isfinite(out[0]["incr_sales"]) and out[0]["incr_sales"] > 0


def test_plan_bounds_are_the_constraint_set():
    cur = team_plan_2025(CFG)
    bounds = ep.plan_bounds(CFG)
    assert list(bounds) == list(CFG["active"])
    for c, b in bounds.items():
        assert b["current"] == pytest.approx(cur[c])
        assert b["lower"] == pytest.approx(0.70 * cur[c])
        upper = plan_cap(CFG, c) if c == "search_brand" else 1.30 * cur[c]
        assert b["upper"] == pytest.approx(upper)
    assert bounds["search_brand"]["upper"] == pytest.approx(1.25 * cur["search_brand"])
    assert bounds["tv"]["lower"] == pytest.approx(26.208e6)    # R$ 26.21 mi floor (R41)
    # the same set E6 of world-v1 was solved on
    if E6.exists():
        recs = json.loads(E6.read_text(encoding="utf-8"))
        for side in ("lower", "upper"):
            e6 = {r["channel"]: r["value"] for r in recs if r["quantity"] == side}
            assert e6 == pytest.approx({c: b[side] for c, b in bounds.items()})
