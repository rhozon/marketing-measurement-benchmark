"""Truth by intervention (spec 3.6): the estimands E1 to E7 of world-v1, and the
pilot's helpers (iroas_one, geo_lift_one, PlanEvaluator, oracle_plan).

The truth of one world is its expected sales given its hidden draws: expected
orders (the Poisson mean) times the expected order value, aov x (1 - promotion
depth). A world under an intervention shares every draw with the world without
it (common random numbers), so a difference isolates the intervention. Over
reps (seeds seed, seed + 1, ...) the truth is the mean of the reps and its Monte
Carlo standard error (MCSE) is sd / sqrt(n_rep); `rep0` keeps the first rep's
own value (for world-v1, the canonical world).

Conventions of E1 to E7:
- `base` holds the world's own interventions (world-v1: its three geo tests);
  every truth intervention is applied on top of it.
- Spend is the realised spend of the panel (ruling R26): brand search and
  affiliates follow demand, so their spend moves less than the knob turned.
- A ratio whose spend denominator is below R$ 1,000 is NA with the note "spend
  too small" (ruling R36), never Inf. The denominator is the spend in the
  window for an iROAS and the spend changed for a marginal ROAS or a test.
- The truth covers every week of the simulated grid in the scenario's UFs,
  also where the observed window stops earlier (scenario f, whose 2025 is then
  a hold-out only the truth sees).
"""
from __future__ import annotations

import itertools
import math
from dataclasses import dataclass

import numpy as np
import pandas as pd
from joblib import Parallel, delayed
from scipy.optimize import minimize

from mixsim.anchors import load_ufs
from mixsim.interventions import GeoTest, Interventions
from mixsim.journeys import sample_sizes
from mixsim.types import Truth
from mixsim.world import expected_orders, expected_panel, simulate, stream

TAIL_WEEKS = 13          # short13: weeks after an iROAS window whose lost sales still count
PLAN_YEAR = 2025         # Interventions.plan_2025 acts on this year only
TRUTH_YEAR = 2024        # E1 to E3 act on this year
SPEND_FLOOR = 1_000.0    # R$
TOO_SMALL = "spend too small"
HORIZONS = {"short13": TAIL_WEEKS, "total": None}   # None: to the last week of the grid
E6_STEP = 1e-3           # finite-difference step of the E6 gradient, in multiples of the current plan


# ---------------------------------------------------------------- one world

@dataclass
class _Run:
    """Expected orders and sales and the realised spend of one world, (U, T) on
    the scenario's UFs and every week of the grid."""

    orders: np.ndarray
    sales: np.ndarray
    spend: dict[str, np.ndarray]
    ufs: np.ndarray
    weeks: pd.DatetimeIndex


def _outcome(cfg: dict, seed: int, iv: Interventions) -> _Run:
    f = expected_panel(cfg, seed, iv)
    ufs = f.uf.unique()
    weeks = pd.DatetimeIndex(f.week.unique())
    shape = (len(ufs), len(weeks))
    orders = f.orders.to_numpy().reshape(shape)
    value = cfg["demand"]["aov"] * (1.0 - f.promo_depth.to_numpy().reshape(shape))
    spend = {c: f[f"spend_{c}"].to_numpy().reshape(shape) for c in cfg["active"]}
    return _Run(orders=orders, sales=orders * value, spend=spend, ufs=ufs, weeks=weeks)


def _plus(base: Interventions, channel_off: dict | None = None, spend_scale: dict | None = None,
          geo_tests: list[GeoTest] | tuple = (), plan_2025: dict | None = None) -> Interventions:
    """`base` with more interventions on top. Spend scales multiply; a channel
    switched off in two different windows or two 2025 plans would hide one of
    them, so they raise."""
    channel_off, spend_scale = channel_off or {}, spend_scale or {}
    twice = {c for c in set(channel_off) & set(base.channel_off)
             if tuple(channel_off[c]) != tuple(base.channel_off[c])}
    if twice:
        raise ValueError(f"channels switched off by both the base and the truth: {sorted(twice)}")
    if plan_2025 is not None and base.plan_2025 is not None:
        raise ValueError("the base already has a 2025 plan")
    scale = dict(base.spend_scale)
    for c, s in spend_scale.items():
        scale[c] = scale.get(c, 1.0) * s
    return Interventions(channel_off={**base.channel_off, **channel_off}, spend_scale=scale,
                         geo_tests=list(base.geo_tests) + list(geo_tests),
                         plan_2025=plan_2025 if plan_2025 is not None else base.plan_2025)


def _ratio(num: float, den: float) -> float:
    """num / den, NA below the spend floor (ruling R36)."""
    return float(num / den) if den >= SPEND_FLOOR else float("nan")


def year_window(cfg: dict, year: int) -> tuple[str, str]:
    """First and last week Monday of `year` on the grid."""
    weeks = pd.date_range(cfg["grid"]["start"], cfg["grid"]["end"], freq="7D")
    w = weeks[weeks.year == year]
    return str(w[0].date()), str(w[-1].date())


def team_plan_2025(cfg: dict) -> dict[str, float]:
    """The media team's 2025 plan in the units of Interventions.plan_2025: each
    channel's 2024 budget times the 2025 growth (nominal for brand search and
    affiliates, whose spend follows demand)."""
    m = cfg["media"]
    return {c: float(m["budget_2024"][c] * m["growth"][PLAN_YEAR]) for c in cfg["active"]}


# ---------------------------------------------------------------- reps

def rep_seeds(seed: int, n_rep: int) -> list[int]:
    """Seeds of the reps: seed, seed + 1, ..., seed + n_rep - 1."""
    return [seed + r for r in range(n_rep)]


def summarise(values: list[float]) -> Truth:
    """Mean of the reps and its Monte Carlo standard error (NaN for one rep)."""
    v = np.asarray(values, float)
    mcse = float(v.std(ddof=1) / math.sqrt(len(v))) if len(v) > 1 else float("nan")
    return Truth(value=float(v.mean()), mcse=mcse)


def _over_reps(fn, cfg: dict, seed: int, n_rep: int, n_jobs: int, *args) -> list[pd.DataFrame]:
    seeds = rep_seeds(seed, n_rep)
    if n_jobs == 1:
        return [fn(s, cfg, *args) for s in seeds]
    return Parallel(n_jobs=n_jobs)(delayed(fn)(s, cfg, *args) for s in seeds)


def _summarise(reps: list[pd.DataFrame], keys: list[str], cols: list[str]) -> pd.DataFrame:
    """Per row of the reps' (identically keyed) tables: the mean of each column
    over reps (NA if any rep is NA), its MCSE as `<col>_mcse` and the first rep's
    value as `<col>_rep0`."""
    first = reps[0][keys].reset_index(drop=True)
    for r in reps[1:]:
        pd.testing.assert_frame_equal(r[keys].reset_index(drop=True), first)
    arr = np.stack([r[cols].to_numpy(float) for r in reps])
    n = len(reps)
    out = first.copy()
    for j, c in enumerate(cols):
        out[c] = arr[:, :, j].mean(axis=0)
        out[f"{c}_mcse"] = arr[:, :, j].std(axis=0, ddof=1) / math.sqrt(n) if n > 1 else np.nan
        out[f"{c}_rep0"] = arr[0, :, j]
    return out


def _note_small(frame: pd.DataFrame, ratio: str) -> pd.Series:
    return pd.Series(np.where(frame[ratio].isna(), TOO_SMALL, None), index=frame.index, dtype=object)


# ---------------------------------------------------------------- E1: channel off in 2024

def _lost_sales(on: _Run, off: _Run, start: str) -> np.ndarray:
    """National sales lost each week (T,); none before `start` (common random
    numbers: nothing earlier may move)."""
    lost = (on.sales - off.sales).sum(axis=0)
    before = on.weeks < pd.Timestamp(start)
    if np.any(lost[before] != 0.0):
        raise RuntimeError("an intervention moved sales before it started: common random numbers broken")
    return lost


def _until(weeks: pd.DatetimeIndex, start: str, end: str, tail: int | None) -> np.ndarray:
    stop = pd.Timestamp(end) + pd.Timedelta(weeks=tail) if tail is not None else weeks[-1]
    return np.asarray((weeks >= pd.Timestamp(start)) & (weeks <= stop))


def _e1_rep(seed: int, cfg: dict, base: Interventions, channels: list[str]) -> pd.DataFrame:
    win = year_window(cfg, TRUTH_YEAR)
    on = _outcome(cfg, seed, base)
    in_win = _until(on.weeks, *win, 0)
    rows = []
    for c in channels:
        off = _outcome(cfg, seed, _plus(base, channel_off={c: win}))
        lost = _lost_sales(on, off, win[0])
        spend = float(on.spend[c][:, in_win].sum())
        for h, tail in HORIZONS.items():
            incr = float(lost[_until(on.weeks, *win, tail)].sum())
            rows.append({"channel": c, "horizon": h, "incr_sales": incr, "spend": spend, "iroas": _ratio(incr, spend)})
    return pd.DataFrame(rows)


def truth_e1(cfg: dict, seed: int, n_rep: int, *, base: Interventions = Interventions(),
             channels: list[str] | None = None, n_jobs: int = 1) -> pd.DataFrame:
    """E1: sales each channel brings in TRUTH_YEAR, switched off in every UF and
    week of the year against the world as it is (`base`), and its iROAS over
    the year's realised spend. Lost sales count from the first week of the year
    to 13 weeks after its last (short13) or to the last week of the grid
    (total, with most of brand memory's tail).

    Columns: channel, horizon, incr_sales, iroas, mcse (of iroas),
    incr_sales_mcse, spend, note, rep0 (iroas of the first rep)."""
    channels = list(cfg["active"]) if channels is None else list(channels)
    s = _summarise(_over_reps(_e1_rep, cfg, seed, n_rep, n_jobs, base, channels),
                   ["channel", "horizon"], ["incr_sales", "iroas", "spend"])
    out = s[["channel", "horizon", "incr_sales", "iroas"]].assign(
        mcse=s.iroas_mcse, incr_sales_mcse=s.incr_sales_mcse, spend=s.spend, rep0=s.iroas_rep0)
    return out.assign(note=_note_small(out, "iroas"))


# ---------------------------------------------------------------- E2: marginal ROAS

def _e2_rep(seed: int, cfg: dict, base: Interventions, channels: list[str], step: float) -> pd.DataFrame:
    on = _outcome(cfg, seed, base)
    year = np.asarray(on.weeks.year == TRUTH_YEAR)
    rows = []
    for c in channels:
        up = _outcome(cfg, seed, _plus(base, spend_scale={c: 1.0 + step}))
        d_sales = float((up.sales - on.sales)[:, year].sum())
        d_spend = float((up.spend[c] - on.spend[c])[:, year].sum())
        rows.append({"channel": c, "d_sales": d_sales, "d_spend": d_spend, "mroas": _ratio(d_sales, d_spend)})
    return pd.DataFrame(rows)


def truth_e2(cfg: dict, seed: int, n_rep: int, step: float = 0.10, *, base: Interventions = Interventions(),
             channels: list[str] | None = None, n_jobs: int = 1) -> pd.DataFrame:
    """E2: marginal ROAS, the TRUTH_YEAR sales that `step` more of each
    channel's buying in every week brings, over the realised spend it adds (the
    steady-state slope of the E3 curve at the current level).

    Columns: channel, mroas, mcse, d_sales, d_spend, note, rep0."""
    channels = list(cfg["active"]) if channels is None else list(channels)
    s = _summarise(_over_reps(_e2_rep, cfg, seed, n_rep, n_jobs, base, channels, step),
                   ["channel"], ["mroas", "d_sales", "d_spend"])
    out = s[["channel", "mroas"]].assign(mcse=s.mroas_mcse, d_sales=s.d_sales, d_spend=s.d_spend, rep0=s.mroas_rep0)
    return out.assign(note=_note_small(out, "mroas"))


# ---------------------------------------------------------------- E3: response curve

def max_scale(cfg: dict, channel: str) -> float:
    """Largest multiplier an intervention may put on a channel's buying: brand
    search's ad cannot show on more than every brand query."""
    p = cfg["channel_params"][channel]
    return 1.0 / p["coverage"] if p["buy"] == "brand_clicks" else math.inf


def _e3_rep(seed: int, cfg: dict, base: Interventions, channels: list[str], grid: np.ndarray) -> pd.DataFrame:
    on = _outcome(cfg, seed, base)
    year = np.asarray(on.weeks.year == TRUTH_YEAR)
    rows = []
    for c in channels:
        runs = {}
        for x in grid:
            if x <= max_scale(cfg, c) + 1e-12:
                runs[x] = on if x == 1.0 else _outcome(cfg, seed, _plus(base, spend_scale={c: float(x)}))
        zero = runs[0.0].sales[:, year].sum()
        for x in grid:
            r = runs.get(x)
            rows.append({"channel": c, "mult": float(x),
                         "incr_sales": float(r.sales[:, year].sum() - zero) if r else float("nan"),
                         "spend": float(r.spend[c][:, year].sum()) if r else float("nan")})
    return pd.DataFrame(rows)


def truth_e3(cfg: dict, seed: int, n_rep: int, grid: np.ndarray = np.linspace(0, 2, 11), *,
             base: Interventions = Interventions(), channels: list[str] | None = None,
             n_jobs: int = 1) -> pd.DataFrame:
    """E3: response curve, TRUTH_YEAR sales with each channel's buying times
    `mult` in every week minus the same with the channel off (steady state,
    brand memory included), and the year's realised spend at `mult`. Points
    above `max_scale` are NA with a note.

    Columns: channel, mult, incr_sales, mcse, spend, note, rep0."""
    channels = list(cfg["active"]) if channels is None else list(channels)
    grid = np.round(np.asarray(grid, float), 10)
    if 0.0 not in grid:
        raise ValueError("the E3 grid must contain 0, the curve's origin")
    s = _summarise(_over_reps(_e3_rep, cfg, seed, n_rep, n_jobs, base, channels, grid),
                   ["channel", "mult"], ["incr_sales", "spend"])
    out = s[["channel", "mult", "incr_sales"]].assign(mcse=s.incr_sales_mcse, spend=s.spend, rep0=s.incr_sales_rep0)
    caps = out.channel.map(lambda c: max_scale(cfg, c))
    note = [f"above the coverage cap: {c} scales at most {cap:.4g}x" if m > cap + 1e-12 else None
            for c, m, cap in zip(out.channel, out.mult, caps)]
    return out.assign(note=pd.Series(note, index=out.index, dtype=object))


# ---------------------------------------------------------------- E4: geo tests

def _e4_rep(seed: int, cfg: dict, base: Interventions, tests: list[GeoTest]) -> pd.DataFrame:
    world = _plus(base, geo_tests=tests)
    on = _outcome(cfg, seed, world)
    rows = []
    for k, t in enumerate(tests):
        others = [g for i, g in enumerate(world.geo_tests) if i != len(base.geo_tests) + k]
        cf = _outcome(cfg, seed, Interventions(channel_off=world.channel_off, spend_scale=world.spend_scale,
                                               geo_tests=others, plan_2025=world.plan_2025))
        weeks = np.asarray((on.weeks >= pd.Timestamp(t.start)) & (on.weeks <= pd.Timestamp(t.end)))
        cells = np.isin(on.ufs, t.ufs)[:, None] & weeks[None, :]
        with_test, without = float(on.sales[cells].sum()), float(cf.sales[cells].sum())
        high, low = (with_test, without) if t.scale > 1 else (without, with_test)
        lift = high - low
        changed = abs(float(on.spend[t.channel][cells].sum() - cf.spend[t.channel][cells].sum()))
        rows.append({"test_id": t.test_id, "channel": t.channel, "lift_sales": lift,
                     "lift_pct": 100.0 * lift / low if low > 0 else float("nan"),
                     "spend_changed": changed, "iroas": _ratio(lift, changed)})
    return pd.DataFrame(rows)


def truth_e4(cfg: dict, seed: int, n_rep: int, tests: list[GeoTest], *, base: Interventions = Interventions(),
             n_jobs: int = 1) -> pd.DataFrame:
    """E4: true lift of each geo test in its treated UFs and weeks, in the world
    that runs `tests` (on top of `base`) against the same world without that
    test: sales of the higher-spend arm minus the lower-spend arm (for a channel
    switched off, the sales its planned spend brings). lift_pct is 100 x lift
    over the lower arm's sales in the cells; iroas is lift over the realised
    spend changed in the cells (ruling R36). Carryover after the test and
    spillover outside the treated UFs are not counted.

    Columns: test_id, channel, lift_sales, lift_pct, mcse (of lift_sales),
    lift_pct_mcse, spend_changed, iroas, iroas_mcse, note, rep0."""
    s = _summarise(_over_reps(_e4_rep, cfg, seed, n_rep, n_jobs, base, list(tests)),
                   ["test_id", "channel"], ["lift_sales", "lift_pct", "spend_changed", "iroas"])
    out = s[["test_id", "channel", "lift_sales", "lift_pct"]].assign(
        mcse=s.lift_sales_mcse, lift_pct_mcse=s.lift_pct_mcse, spend_changed=s.spend_changed, iroas=s.iroas,
        iroas_mcse=s.iroas_mcse, rep0=s.lift_sales_rep0)
    return out.assign(note=_note_small(out, "iroas"))


# ---------------------------------------------------------------- E5: journeys

def journey_weeks(cfg: dict) -> tuple[pd.DatetimeIndex, np.ndarray]:
    """Grid weeks touching the journey window (cut to the scenario's weeks, as
    the journeys are) and the share of each week's days inside it."""
    jp = cfg["journeys"]
    d0 = max(pd.Timestamp(jp["start"]), pd.Timestamp(cfg["start"]))
    d1 = min(pd.Timestamp(jp["end"]), pd.Timestamp(cfg["end"]) + pd.Timedelta(days=6))
    weeks = pd.date_range(cfg["grid"]["start"], cfg["grid"]["end"], freq="7D")
    first = weeks[weeks.searchsorted(d0, side="right") - 1]
    last = weeks[weeks.searchsorted(d1, side="right") - 1]
    touch = weeks[(weeks >= first) & (weeks <= last)]
    days = [sum(d0 <= w + pd.Timedelta(days=k) <= d1 for k in range(7)) / 7.0 for w in touch]
    return touch, np.asarray(days)


def _e5_rep(seed: int, cfg: dict, base: Interventions, channels: list[str], people: int) -> pd.DataFrame:
    touch, frac = journey_weeks(cfg)
    win = (str(touch[0].date()), str(touch[-1].date()))
    pop = load_ufs().set_index("uf")["pop"].loc[cfg["ufs"]]
    per_person = (sample_sizes(pop, people) / pop.astype(float))
    on = _outcome(cfg, seed, base)
    w = np.zeros(len(on.weeks))
    w[np.asarray(on.weeks.isin(touch))] = frac
    weight = per_person.loc[on.ufs].to_numpy()[:, None] * w[None, :]
    rows = []
    for c in channels:
        off = _outcome(cfg, seed, _plus(base, channel_off={c: win}))
        rows.append({"channel": c, "incr_purchases": float(((on.orders - off.orders) * weight).sum()),
                     "incr_sales": float(((on.sales - off.sales) * weight).sum())})
    return pd.DataFrame(rows)


def truth_e5(cfg: dict, seed: int, n_rep: int, *, base: Interventions = Interventions(),
             channels: list[str] | None = None, people: int = Interventions().journey_people,
             n_jobs: int = 1) -> pd.DataFrame:
    """E5: purchases and sales each channel brings inside the journey window
    (Q4 2024), switched off in the weeks that touch the window, in a journey
    sample of `people` people (the canonical world's size by default), to
    compare with attribution credit. The journeys sample the panel's
    per-person response (ruling R4), so the expectation is the panel's
    expected orders and sales in the window times sample over population by
    UF; the two partial weeks count by their days inside the window. Every
    purchase counts, tracked or not.

    Columns: channel, incr_purchases, incr_sales, mcse (of incr_purchases),
    incr_sales_mcse, rep0."""
    channels = list(cfg["active"]) if channels is None else list(channels)
    s = _summarise(_over_reps(_e5_rep, cfg, seed, n_rep, n_jobs, base, channels, people),
                   ["channel"], ["incr_purchases", "incr_sales"])
    return s[["channel", "incr_purchases", "incr_sales"]].assign(
        mcse=s.incr_purchases_mcse, incr_sales_mcse=s.incr_sales_mcse, rep0=s.incr_purchases_rep0)


# ---------------------------------------------------------------- E6: optimal 2025 plan

def media_off(cfg: dict, year: int = PLAN_YEAR) -> Interventions:
    """Every active channel switched off for the whole year."""
    window = year_window(cfg, year)
    return Interventions(channel_off={c: window for c in cfg["active"]})


def _plan_year_rep(seed: int, cfg: dict, base: Interventions, plan: dict[str, float] | None) -> tuple[float, dict]:
    """PLAN_YEAR expected sales and realised spend by channel of one world under
    a plan (None: every channel off in the year)."""
    iv = _plus(base, channel_off=media_off(cfg).channel_off) if plan is None else _plus(base, plan_2025=plan)
    r = _outcome(cfg, seed, iv)
    year = np.asarray(r.weeks.year == PLAN_YEAR)
    return float(r.sales[:, year].sum()), {c: float(v[:, year].sum()) for c, v in r.spend.items()}


class _PlanSales:
    """PLAN_YEAR expected sales of each rep under plans m x current, cached;
    the reps of several plans run in one parallel batch."""

    def __init__(self, cfg: dict, seeds: list[int], base: Interventions, chans: list[str], cur: np.ndarray,
                 lo: np.ndarray, hi: np.ndarray, par):
        self.cfg, self.seeds, self.base, self.chans, self.cur = cfg, seeds, base, chans, cur
        self.lo, self.hi, self.par = lo, hi, par
        self.cache: dict[tuple, tuple[np.ndarray, np.ndarray]] = {}

    def _key(self, m: np.ndarray) -> tuple:
        return tuple(np.round(np.clip(m, self.lo, self.hi), 12))

    def reps(self, ms: list[np.ndarray]) -> list[tuple[np.ndarray, np.ndarray]]:
        """(sales by rep, realised spend by rep x channel) of each plan."""
        todo = list(dict.fromkeys(self._key(m) for m in ms if self._key(m) not in self.cache))
        jobs = [(k, s) for k in todo for s in self.seeds]
        out = self.par(delayed(_plan_year_rep)(s, self.cfg, self.base, dict(zip(self.chans, np.array(k) * self.cur)))
                       for k, s in jobs)
        for i, k in enumerate(todo):
            part = out[i * len(self.seeds):(i + 1) * len(self.seeds)]
            self.cache[k] = (np.array([p[0] for p in part]),
                             np.array([[p[1][c] for c in self.chans] for p in part]))
        return [self.cache[self._key(m)] for m in ms]

    def mean(self, m: np.ndarray) -> float:
        return float(self.reps([m])[0][0].mean())


def _feasible_start(rng: np.random.Generator, lo: np.ndarray, hi: np.ndarray, cur: np.ndarray,
                    total: float) -> np.ndarray:
    """A random point of {lo <= m <= hi, m . cur = total}: uniform in the box,
    then scaled (and clipped) by bisection until the total holds."""
    u = rng.uniform(lo, hi)
    a, b = 0.0, float(hi.max() / max(u.min(), 1e-9))
    for _ in range(100):
        mid = (a + b) / 2
        if np.clip(u * mid, lo, hi) @ cur < total:
            a = mid
        else:
            b = mid
    return np.clip(u * b, lo, hi)


def _optimize(ps: _PlanSales, lo: np.ndarray, hi: np.ndarray, total: float, starts: list[np.ndarray],
              maxiter: int) -> list[dict]:
    """SLSQP on the mean PLAN_YEAR sales from each start, with the total fixed
    and the bounds; forward differences (backward at an upper bound) of all
    channels run as one parallel batch."""
    cur = ps.cur
    ref = ps.mean(np.ones(len(cur)))

    def loss(m):
        return -(ps.mean(m) - ref) / 1e6

    def jac(m):
        m = np.clip(m, lo, hi)
        steps = np.where(m + E6_STEP <= hi, E6_STEP, -E6_STEP)
        pts = [m + steps[i] * np.eye(len(m))[i] for i in range(len(m))]
        vals = [v[0].mean() for v in ps.reps([m] + pts)]
        return -(np.array(vals[1:]) - vals[0]) / steps / 1e6

    out = []
    for x0 in starts:
        res = minimize(loss, x0, jac=jac, method="SLSQP", bounds=list(zip(lo, hi)),
                       constraints=[{"type": "eq", "fun": lambda m: m @ cur / total - 1.0,
                                     "jac": lambda m: cur / total}],
                       options={"ftol": 1e-4, "maxiter": maxiter})
        out.append({"x0": np.asarray(x0), "x": np.clip(res.x, lo, hi), "loss": loss(res.x), "nit": int(res.nit),
                    "success": bool(res.success), "message": str(res.message)})
    return out


def plan_cap(cfg: dict, channel: str) -> float:
    """Largest PLAN_YEAR plan (R$, Interventions.plan_2025 units) of a channel:
    brand search's plan scales its ad coverage from the nominal budget, and the
    coverage cannot pass 1."""
    p = cfg["channel_params"][channel]
    if p["buy"] != "brand_clicks":
        return math.inf
    return team_plan_2025(cfg)[channel] / p["coverage"]


def _bounds(cfg: dict, chans: list[str], cur: np.ndarray, max_change: float,
            tv_min: float) -> tuple[np.ndarray, np.ndarray]:
    lo, hi = np.full(len(cur), 1 - max_change), np.full(len(cur), 1 + max_change)
    for i, c in enumerate(chans):
        hi[i] = min(hi[i], plan_cap(cfg, c) / cur[i])
        if c == "tv":
            lo[i] = max(lo[i], tv_min / cur[i])
    if np.any(lo > hi):
        raise ValueError("bounds are empty: tv_min above tv's upper bound")
    return lo, hi


def truth_e6(cfg: dict, seed: int, n_rep: int, total: float | None, max_change: float = 0.30, *,
             tv_min: float, base: Interventions = Interventions(), current: dict[str, float] | None = None,
             n_random: int = 3, maxiter: int = 30, n_jobs: int = 1) -> dict:
    """E6: the PLAN_YEAR plan with the highest true sales averaged over the
    reps (common random numbers), with the total fixed (default: the current
    plan's), every channel within `max_change` of the current plan (the team's
    2025 plan by default), tv at least `tv_min`, and brand search at most its
    coverage cap. SLSQP from the current plan and `n_random` random feasible
    starts (stream "e6_starts" of `seed`); the best is kept. Plans are in the
    units of Interventions.plan_2025, as eval_plans reads them; realised spend
    is reported beside them (ruling R26).

    Returns plan and incr_sales (sales minus every channel off in the year)
    with mcse, the current plan's, the paired gain over it with mcse, the
    bounds (tv_floor, tv_at_floor), realised spend and every start's result."""
    current = team_plan_2025(cfg) if current is None else dict(current)
    chans = list(current)
    cur = np.array([current[c] for c in chans], float)
    total = float(cur.sum()) if total is None else float(total)
    lo, hi = _bounds(cfg, chans, cur, max_change, tv_min)
    if not lo @ cur <= total <= hi @ cur:
        raise ValueError(f"total R$ {total:,.0f} is out of reach within the bounds")
    seeds = rep_seeds(seed, n_rep)
    with Parallel(n_jobs=n_jobs) as par:
        ps = _PlanSales(cfg, seeds, base, chans, cur, lo, hi, par)
        rng = stream(seed, "e6_starts")
        starts = [np.clip(np.full(len(cur), total / cur.sum()), lo, hi)]
        starts += [_feasible_start(rng, lo, hi, cur, total) for _ in range(n_random)]
        runs = _optimize(ps, lo, hi, total, starts, maxiter)
        best = min(runs, key=lambda r: r["loss"])["x"]
        no_media = np.array([r[0] for r in par(delayed(_plan_year_rep)(s, cfg, base, None) for s in seeds)])
        (s_best, sp_best), (s_cur, sp_cur) = ps.reps([best, np.ones(len(cur))])
    n = len(seeds)

    def mc(v: np.ndarray) -> float:
        return float(v.std(ddof=1) / math.sqrt(n)) if n > 1 else float("nan")

    plan = {c: float(v) for c, v in zip(chans, best * cur)}
    tv = chans.index("tv") if "tv" in chans else None
    return {
        "plan": plan,
        "incr_sales": float((s_best - no_media).mean()), "mcse": mc(s_best - no_media),
        "current": current,
        "current_incr_sales": float((s_cur - no_media).mean()), "current_mcse": mc(s_cur - no_media),
        "gain": float((s_best - s_cur).mean()), "gain_mcse": mc(s_best - s_cur),
        "total": total, "max_change": max_change, "tv_min": tv_min,
        "lower": {c: float(v) for c, v in zip(chans, lo * cur)},
        "upper": {c: float(v) for c, v in zip(chans, hi * cur)},
        "tv_floor": float(lo[tv] * cur[tv]) if tv is not None else None,
        "tv_at_floor": bool(abs(best[tv] - lo[tv]) <= 1e-4) if tv is not None else None,
        "spend_realized": {c: float(v) for c, v in zip(chans, sp_best.mean(axis=0))},
        "current_spend_realized": {c: float(v) for c, v in zip(chans, sp_cur.mean(axis=0))},
        "starts": [{"x0": {c: float(v) for c, v in zip(chans, r["x0"] * cur)},
                    "plan": {c: float(v) for c, v in zip(chans, r["x"] * cur)},
                    "gain_mean_sales": -r["loss"] * 1e6, "nit": r["nit"], "success": r["success"],
                    "message": r["message"]} for r in runs],
        "n_rep": n, "seeds": seeds,
    }


# ---------------------------------------------------------------- E7: 2025 sales by plan

def _e7_rep(seed: int, cfg: dict, base: Interventions, plans: dict[str, dict]) -> pd.DataFrame:
    frames = []
    for name, plan in plans.items():
        r = _outcome(cfg, seed, _plus(base, plan_2025=dict(plan)))
        year = np.asarray(r.weeks.year == PLAN_YEAR)
        frames.append(pd.DataFrame({"plan": name, "week": r.weeks[year], "sales": r.sales[:, year].sum(axis=0)}))
    return pd.concat(frames, ignore_index=True)


def truth_e7(cfg: dict, seed: int, n_rep: int, plans: dict[str, dict[str, float]], *,
             base: Interventions = Interventions(), n_jobs: int = 1) -> pd.DataFrame:
    """E7: expected national sales of each PLAN_YEAR week under each plan
    (channel to R$ in the units of Interventions.plan_2025).

    Columns: plan, week, sales, mcse, rep0."""
    s = _summarise(_over_reps(_e7_rep, cfg, seed, n_rep, n_jobs, base, dict(plans)), ["plan", "week"], ["sales"])
    return s[["plan", "week", "sales"]].assign(mcse=s.sales_mcse, rep0=s.sales_rep0)


# ---------------------------------------------------------------- pilot helpers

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
    end, over the channel's realised spend in the window; NaN below the spend
    floor (ruling R36)."""
    on = _outcome(cfg, seed, Interventions())
    off = _outcome(cfg, seed, Interventions(channel_off={channel: window}))
    lost = _lost_sales(on, off, window[0])
    spend = float(on.spend[channel][:, _until(on.weeks, *window, 0)].sum())
    return _ratio(float(lost[_until(on.weeks, *window, tail_weeks)].sum()), spend)


def truth_iroas(cfg: dict, seed: int, channel: str, n_rep: int, window: tuple[str, str]) -> Truth:
    """True iROAS of `channel` over `window`, mean of `n_rep` worlds (pilot)."""
    return summarise([iroas_one(cfg, s, channel, window) for s in rep_seeds(seed, n_rep)])


def geo_lift_one(cfg: dict, seed: int, test: GeoTest) -> float:
    """E4 in one world without other tests: sales of the higher-spend arm minus
    sales of the lower-spend arm, in the test UFs and weeks."""
    return float(_e4_rep(seed, cfg, Interventions(), [test]).lift_sales.iloc[0])


def truth_geo_lift(cfg: dict, seed: int, test: GeoTest, n_rep: int) -> Truth:
    """True lift of a geo test, mean of `n_rep` worlds (pilot)."""
    return summarise([geo_lift_one(cfg, s, test) for s in rep_seeds(seed, n_rep)])


class PlanEvaluator:
    """Expected sales of a world in PLAN_YEAR under budget plans (channel to R$
    total for the year), with the world's own interventions (`base`) kept."""

    def __init__(self, cfg: dict, seed: int, base: Interventions = Interventions()):
        self.cfg, self.seed, self.base = cfg, seed, base
        self._cache: dict[tuple, tuple[float, dict]] = {}
        self.no_media = _plan_year_rep(seed, cfg, base, None)[0]

    def _year(self, spend: dict[str, float]) -> tuple[float, dict]:
        key = tuple(sorted(spend.items()))
        if key not in self._cache:
            self._cache[key] = _plan_year_rep(self.seed, self.cfg, self.base, dict(spend))
        return self._cache[key]

    def sales(self, spend: dict[str, float]) -> float:
        """Expected PLAN_YEAR sales under the plan."""
        return self._year(spend)[0]

    def incremental(self, spend: dict[str, float]) -> float:
        """Expected PLAN_YEAR sales under the plan minus with every channel off."""
        return self.sales(spend) - self.no_media

    def spend_total(self, spend: dict[str, float]) -> float:
        """Realised PLAN_YEAR spend of the plan, all channels. Brand search and
        affiliates have no budget (their spend follows demand), so their
        realised spend is near, not on, the plan."""
        return float(sum(self._year(spend)[1].values()))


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
                base: Interventions = Interventions(), n_random: int = 3) -> dict[str, float]:
    """The PLAN_YEAR plan with the highest true sales in one world (pilot), with
    the total fixed (default: the sum of `current`), every channel within
    `max_change` of `current` and tv at least `tv_min`. SLSQP from the current
    plan and `n_random` random starts, checked against every corner of the
    feasible set (few channels only: 2^(n-1) n corners)."""
    chans = list(current)
    cur = np.array([current[c] for c in chans], float)
    total = float(cur.sum()) if total is None else float(total)
    lo, hi = _bounds(cfg, chans, cur, max_change, tv_min)
    with Parallel(n_jobs=1) as par:
        ps = _PlanSales(cfg, [seed], base, chans, cur, lo, hi, par)
        rng = stream(seed, "e6_starts")
        starts = [np.clip(np.full(len(cur), total / cur.sum()), lo, hi)]
        starts += [_feasible_start(rng, lo, hi, cur, total) for _ in range(n_random)]
        candidates = [r["x"] for r in _optimize(ps, lo, hi, total, starts, maxiter=50)]
        candidates += _vertices(lo, hi, cur, total)
        best = max(candidates, key=ps.mean)
    return {c: float(v) for c, v in zip(chans, best * cur)}
