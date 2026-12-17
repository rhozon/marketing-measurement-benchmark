"""Truth by intervention (spec 3.6), pilot part: iROAS by channel (E1), the lift
of a geo test (E4), the 2025 incremental sales of a budget plan and the true
optimal plan (E6).

The truth of one world is its expected sales given its hidden draws: expected
orders (the Poisson mean, `expected_orders`) times the expected order value,
aov x (1 - promotion depth). A world under an intervention shares every draw
with the world without it (common random numbers), so a difference isolates the
intervention. Over reps (seeds seed, seed + 1, ...) the truth is the mean of
the reps and its Monte Carlo standard error is sd / sqrt(n_rep).
"""
from __future__ import annotations

import itertools
import math

import numpy as np
import pandas as pd
from scipy.optimize import minimize

from mixsim.interventions import GeoTest, Interventions
from mixsim.types import Truth
from mixsim.world import expected_orders, simulate

TAIL_WEEKS = 13          # weeks after an iROAS window whose lost sales still count
PLAN_YEAR = 2025         # Interventions.plan_2025 acts on this year only


def rep_seeds(seed: int, n_rep: int) -> list[int]:
    """Seeds of the reps: seed, seed + 1, ..., seed + n_rep - 1."""
    return [seed + r for r in range(n_rep)]


def summarise(values: list[float]) -> Truth:
    """Mean of the reps and its Monte Carlo standard error (NaN for one rep)."""
    v = np.asarray(values, float)
    mcse = float(v.std(ddof=1) / math.sqrt(len(v))) if len(v) > 1 else float("nan")
    return Truth(value=float(v.mean()), mcse=mcse)


def promo_depth(panel: pd.DataFrame) -> pd.Series:
    """National promotion depth by week, as published in the panel."""
    return panel.groupby("week").promo_depth.first()


def expected_sales(cfg: dict, seed: int, iv: Interventions, depth: pd.Series) -> pd.DataFrame:
    """Expected sales by UF and week (uf, week, sales) of the world under `iv`."""
    eo = expected_orders(cfg, seed, iv)
    value = cfg["demand"]["aov"] * (1.0 - eo.week.map(depth).to_numpy())
    return pd.DataFrame({"uf": eo.uf, "week": eo.week, "sales": eo.orders.to_numpy() * value})


def iroas_one(cfg: dict, seed: int, channel: str, window: tuple[str, str],
              tail_weeks: int = TAIL_WEEKS) -> float:
    """iROAS of `channel` in one world: sales lost when the channel is off in
    `window` (every UF), counted from the window start to `tail_weeks` after its
    end, over the channel's spend in the window."""
    start, end = pd.Timestamp(window[0]), pd.Timestamp(window[1])
    world = simulate(cfg, seed)
    p = world.panel
    spend = p.loc[p.week.between(start, end), f"spend_{channel}"].sum()
    depth = promo_depth(p)
    on = expected_sales(cfg, seed, Interventions(), depth)
    off = expected_sales(cfg, seed, Interventions(channel_off={channel: window}), depth)
    rows = on.week.between(start, end + pd.Timedelta(weeks=tail_weeks))
    return float((on.sales - off.sales)[rows].sum() / spend)


def truth_iroas(cfg: dict, seed: int, channel: str, n_rep: int, window: tuple[str, str]) -> Truth:
    """E1: true iROAS of `channel` over `window`, mean of `n_rep` worlds."""
    return summarise([iroas_one(cfg, s, channel, window) for s in rep_seeds(seed, n_rep)])


def geo_lift_one(cfg: dict, seed: int, test: GeoTest) -> float:
    """E4 in one world: sales of the higher-spend arm minus sales of the
    lower-spend arm, in the test UFs and weeks. For a channel switched off
    (scale < 1) it is the sales the planned spend brings."""
    depth = promo_depth(simulate(cfg, seed).panel)
    plan = expected_sales(cfg, seed, Interventions(), depth)
    tested = expected_sales(cfg, seed, Interventions(geo_tests=[test]), depth)
    cells = plan.uf.isin(test.ufs) & plan.week.between(pd.Timestamp(test.start), pd.Timestamp(test.end))
    diff = float((tested.sales - plan.sales)[cells].sum())
    return diff if test.scale > 1 else -diff


def truth_geo_lift(cfg: dict, seed: int, test: GeoTest, n_rep: int) -> Truth:
    """E4: true lift of a geo test, mean of `n_rep` worlds."""
    return summarise([geo_lift_one(cfg, s, test) for s in rep_seeds(seed, n_rep)])


def media_off(cfg: dict, year: int = PLAN_YEAR) -> Interventions:
    """Every active channel switched off for the whole year."""
    window = (f"{year}-01-01", f"{year}-12-31")
    return Interventions(channel_off={c: window for c in cfg["active"]})


class PlanEvaluator:
    """Expected sales of a world in PLAN_YEAR under budget plans (channel to R$
    total for the year), with the world's own interventions (`base`) kept."""

    def __init__(self, cfg: dict, seed: int, base: Interventions = Interventions()):
        self.cfg, self.seed, self.base = cfg, seed, base
        self.depth = promo_depth(simulate(cfg, seed, base).panel)
        self.no_media = self._year_sales(self._with(media_off(cfg)))

    def _with(self, extra: Interventions) -> Interventions:
        b = self.base
        return Interventions(
            channel_off={**b.channel_off, **extra.channel_off},
            spend_scale={**b.spend_scale, **extra.spend_scale},
            geo_tests=list(b.geo_tests) + list(extra.geo_tests),
            plan_2025=extra.plan_2025 if extra.plan_2025 is not None else b.plan_2025,
        )

    def _year_sales(self, iv: Interventions) -> float:
        s = expected_sales(self.cfg, self.seed, iv, self.depth)
        return float(s.sales[s.week.dt.year == PLAN_YEAR].sum())

    def sales(self, spend: dict[str, float]) -> float:
        """Expected PLAN_YEAR sales under the plan."""
        return self._year_sales(self._with(Interventions(plan_2025=dict(spend))))

    def incremental(self, spend: dict[str, float]) -> float:
        """Expected PLAN_YEAR sales under the plan minus with every channel off."""
        return self.sales(spend) - self.no_media

    def spend_total(self, spend: dict[str, float]) -> float:
        """Realised PLAN_YEAR spend of the plan, all channels. Brand search has
        no budget (spend is CPC x clicks), so its realised spend is near, not on,
        the plan."""
        p = simulate(self.cfg, self.seed, self._with(Interventions(plan_2025=dict(spend)))).panel
        cols = [f"spend_{c}" for c in self.cfg["active"]]
        return float(p.loc[p.week.dt.year == PLAN_YEAR, cols].to_numpy().sum())


def _vertices(lo: np.ndarray, hi: np.ndarray, cur: np.ndarray, total: float) -> list[np.ndarray]:
    """Corners of {lo <= m <= hi, sum(m x cur) = total}: every channel but one at
    a bound, the free one set by the total when it fits its bounds."""
    out = []
    n = len(cur)
    for k in range(n):
        others = [i for i in range(n) if i != k]
        for at in itertools.product(*[(lo[i], hi[i]) for i in others]):
            m = np.empty(n)
            m[others] = at
            m[k] = (total - m[others] @ cur[others]) / cur[k]
            if lo[k] - 1e-12 <= m[k] <= hi[k] + 1e-12:
                out.append(m)
    return out


def oracle_plan(cfg: dict, seed: int, current: dict[str, float], total: float | None = None,
                max_change: float = 0.30, tv_min: float = 0.0,
                base: Interventions = Interventions()) -> dict[str, float]:
    """E6: the PLAN_YEAR plan with the highest true sales in this world, with the
    total fixed (default: the sum of `current`), every channel within
    `max_change` of `current` and tv at least `tv_min`. SLSQP from the current
    plan, checked against every corner of the feasible set."""
    ev = PlanEvaluator(cfg, seed, base)
    chans = list(current)
    cur = np.array([current[c] for c in chans], float)
    total = float(cur.sum()) if total is None else float(total)
    lo, hi = np.full(len(cur), 1 - max_change), np.full(len(cur), 1 + max_change)
    if "tv" in chans:
        i = chans.index("tv")
        lo[i] = max(lo[i], tv_min / cur[i])
    ref = ev.sales(dict(zip(chans, cur)))

    def loss(m: np.ndarray) -> float:
        return -(ev.sales(dict(zip(chans, m * cur))) - ref) / 1e6

    x0 = np.clip(np.full(len(cur), total / cur.sum()), lo, hi)
    res = minimize(loss, x0, method="SLSQP", bounds=list(zip(lo, hi)),
                   constraints=[{"type": "eq", "fun": lambda m: m @ cur / total - 1.0}],
                   options={"eps": 1e-3, "ftol": 1e-6, "maxiter": 50})
    candidates = [res.x] + _vertices(lo, hi, cur, total)
    best = min(candidates, key=loss)
    return {c: float(v) for c, v in zip(chans, best * cur)}
