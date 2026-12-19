"""The simulated world: configuration, `simulate`, the observed view and its files.

Every world runs on the full grid (27 UFs x 209 Mondays, 2022-01-03 to
2025-12-29) and is then cut to the scenario's observed UFs and weeks. Every
random draw of the panel comes from a generator keyed by (seed, stream name)
and has a fixed size, so two calls with the same seed share all draws (common
random numbers) and an intervention changes only what it touches.

Channels by how they are bought:
- planned from a budget: tv (GRP), video and social (impressions), retarget
  (impressions served to last week's browsers) and search_generic (clicks);
- not planned: search_brand (CPC x clicks on brand queries) and affiliate
  (commission x attributed sales), whose spend follows demand.
`_run` puts the channel sections below it in order: the fixed-audience
channels first, then brand memory and the in-market state, then the channels
that reach people by that state.
"""
from __future__ import annotations

import copy
import hashlib
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq
import yaml
from scipy import stats

from mixsim import campaigns, demand, journeys, media, response
from mixsim.anchors import load_calendar, load_pmc, load_ufs
from mixsim.interventions import Interventions

HIDDEN = ["base_demand", "competitor_promo", "brand_memory"]
PUBLIC_CFG = ("scenario", "description", "start", "end", "fit_end", "ufs", "active", "margin_rate")
PLANNED = {"grp", "impressions", "retarget_impressions", "generic_clicks"}
BUYS = PLANNED | {"brand_clicks", "commission"}
TWO_STATE = {"retarget_impressions", "generic_clicks", "commission"}   # one-week memory, closed form over states
COLUMNS_BY_BUY = {
    "grp": ["grp"],
    "impressions": ["impr", "clicks", "platform_conv"],
    "retarget_impressions": ["impr", "clicks", "platform_conv"],
    "generic_clicks": ["impr", "clicks", "platform_conv"],
    "brand_clicks": ["impr", "clicks", "platform_conv"],
    "commission": ["clicks", "platform_conv"],
}
TOTALS = ["brand_queries", "visits", "orders", "sales", "promo_depth"]
SCENARIO_ONLY = {"description", "checks"}
PLANS = {"last_year", "sales_forecast"}


# ---------------------------------------------------------------- configuration

def load_config(path: Path, scenario: str) -> dict:
    """The `world` block merged with `scenarios.<scenario>`, plus margin_rate.

    `ufs: all` becomes the sorted list of the 27 UF codes. A scenario key that
    the `world` block does not have, or a value outside the known options,
    raises ValueError: a key nobody reads would silently change nothing.
    """
    with open(path, encoding="utf-8") as f:
        raw = yaml.safe_load(f)
    if scenario not in raw["scenarios"]:
        raise KeyError(f"unknown scenario {scenario!r}; known: {sorted(raw['scenarios'])}")
    over = raw["scenarios"][scenario] or {}
    _check_keys(raw["world"], {k: v for k, v in over.items() if k not in SCENARIO_ONLY}, f"scenarios.{scenario}")
    cfg = _merge(raw["world"], over)
    cfg["scenario"] = scenario
    cfg["margin_rate"] = raw["margin_rate"]
    if cfg["ufs"] == "all":
        cfg["ufs"] = list(load_ufs().uf)
    _check_values(cfg)
    return cfg


def _merge(base: dict, over: dict) -> dict:
    out = copy.deepcopy(base)
    for key, value in over.items():
        if isinstance(value, dict) and isinstance(out.get(key), dict):
            out[key] = _merge(out[key], value)
        else:
            out[key] = copy.deepcopy(value)
    return out


def _check_keys(schema: dict, over: dict, where: str) -> None:
    for key, value in over.items():
        if key not in schema:
            raise ValueError(f"{where}.{key}: unknown key; known: {sorted(schema)}")
        if isinstance(value, dict) and isinstance(schema[key], dict):
            _check_keys(schema[key], value, f"{where}.{key}")


def _check_values(cfg: dict) -> None:
    m = cfg["media"]
    if m["plan"] not in PLANS:
        raise ValueError(f"media.plan {m['plan']!r}: expected one of {sorted(PLANS)}")
    known = set(cfg["channel_params"])
    bursts = m["bursts"]["channels"]
    if bursts != "all" and not set(bursts) <= known:
        raise ValueError(f"media.bursts.channels: unknown channels {sorted(set(bursts) - known)}")
    form = cfg["response_form"]
    if not set(form["reach_threshold"]["channels"]) <= {"tv", "video", "social"}:
        raise ValueError("response_form.reach_threshold.channels: only tv, video and social")
    power = form["reach_threshold"]["power"]
    if not (isinstance(power, int) and power >= 1):
        raise ValueError(f"response_form.reach_threshold.power {power!r}: expected an integer >= 1")
    if form["synergy"]["strength"] and form["synergy"]["channels"] != ["tv", "search_brand"]:
        raise ValueError("response_form.synergy: only the tv x search_brand synergy is implemented")
    eps = cfg["tracking"]["export_epsilon"]
    if eps is not None and not eps > 0:
        raise ValueError(f"tracking.export_epsilon {eps!r}: expected null or a positive number")
    for c, p in cfg["channel_params"].items():
        if p["buy"] not in BUYS:
            raise ValueError(f"channel {c}: unknown buy type {p['buy']!r}")
        if p["buy"] in TWO_STATE and p["kernel"]["max_lag"] != 0:
            raise ValueError(f"channel {c}: the {p['buy']} closed form needs kernel max_lag 0")


# ---------------------------------------------------------------- random draws

def stream(seed: int, name: str) -> np.random.Generator:
    """Generator for one named stream; the name hash is stable across sessions."""
    key = int.from_bytes(hashlib.sha256(name.encode("utf-8")).digest()[:8], "little")
    return np.random.default_rng([seed, key])


class Streams:
    """The named streams of one run. Asking twice for one name would give two
    draws the same randomness, so it raises."""

    def __init__(self, seed: int):
        self.seed = seed
        self.used: set[str] = set()

    def __call__(self, name: str) -> np.random.Generator:
        if name in self.used:
            raise RuntimeError(f"stream {name!r} asked for twice in one world")
        self.used.add(name)
        return stream(self.seed, name)


def counts(mu: np.ndarray, rng: np.random.Generator) -> np.ndarray:
    """Poisson counts by inversion of shared uniforms: a larger mean never gives a
    smaller count, so worlds under different interventions stay coupled."""
    u = np.clip(rng.random(mu.shape), 1e-12, 1 - 1e-12)
    return stats.poisson.ppf(u, np.maximum(mu, 0.0)).astype(np.int64)


def binomial(n: np.ndarray, p: np.ndarray, rng: np.random.Generator) -> np.ndarray:
    """Binomial counts by inversion of shared uniforms (coupled like `counts`)."""
    u = np.clip(rng.random(n.shape), 1e-12, 1 - 1e-12)
    return stats.binom.ppf(u, n, np.clip(p, 0.0, 1.0)).astype(np.int64)


def lognormal(rng: np.random.Generator, shape: tuple[int, int], sd: float) -> np.ndarray:
    return np.exp(sd * rng.standard_normal(shape) - 0.5 * sd**2)


# ---------------------------------------------------------------- the world

@dataclass
class World:
    """One simulated world. `hidden` holds base_demand, competitor_promo and
    brand_memory by UF and week; `campaigns.channel_true`, `cfg` (the true
    response parameters) and the untracked journey rows are hidden too.
    Estimators get `observed()` only; `journeys_full.parquet` (see `write`) is
    the one labelled exception, an oracle for the no-signal-loss arm of spec 4.1."""

    panel: pd.DataFrame
    hidden: pd.DataFrame | None
    journeys: pa.Table | None
    campaigns: pd.DataFrame
    cfg: dict

    def observed(self) -> World:
        """The same world through an allowlist: the public panel columns of the
        active channels, the tracked journey rows, campaign id and name, and the
        public config keys."""
        kinds = ("spend", "grp", "impr", "clicks", "platform_conv")
        allowed = {"uf", "week", *TOTALS} | {f"{k}_{c}" for c in self.cfg["active"] for k in kinds}
        jt = None
        if self.journeys is not None:
            jt = journeys.observed_view(self.journeys)
        return World(
            panel=self.panel[[c for c in self.panel.columns if c in allowed]],
            hidden=None,
            journeys=jt,
            campaigns=self.campaigns[["campaign_id", "name"]],
            cfg={k: copy.deepcopy(self.cfg[k]) for k in PUBLIC_CFG if k in self.cfg},
        )

    def write(self, outdir: Path) -> None:
        """Write the observed view (panel.parquet, campaigns.parquet and, with
        journeys, journeys.parquet) and, when this world holds the full
        journeys, the oracle journeys_full.parquet: every row, tracked or not,
        labelled in its metadata as never an estimator input."""
        obs = self.observed()
        outdir = Path(outdir)
        outdir.mkdir(parents=True, exist_ok=True)
        obs.panel.to_parquet(outdir / "panel.parquet", index=False)
        obs.campaigns.to_parquet(outdir / "campaigns.parquet", index=False)
        if obs.journeys is not None:
            pq.write_table(obs.journeys, outdir / "journeys.parquet", compression="zstd")
            if journeys.is_oracle(self.journeys):
                pq.write_table(self.journeys, outdir / "journeys_full.parquet", compression="zstd")


def _channels(cfg: dict) -> dict[str, dict]:
    params = cfg["channel_params"]
    missing = [c for c in cfg["active"] if c not in params]
    if missing:
        raise ValueError(f"channels {missing} have no parameters in configs/world.yaml")
    return {c: params[c] for c in cfg["active"]}


def _check_interventions(iv: Interventions, channels: dict[str, dict], ufs: list[str]) -> None:
    """An intervention on a channel or UF the world lacks would silently change nothing."""
    named = set(iv.channel_off) | set(iv.spend_scale) | set(iv.plan_2025 or {}) | {t.channel for t in iv.geo_tests}
    unknown = named - set(channels)
    if unknown:
        raise ValueError(f"interventions on channels not in this world: {sorted(unknown)}")
    for test in iv.geo_tests:
        bad = set(test.ufs) - set(ufs)
        if bad:
            raise ValueError(f"geo test {test.test_id}: unknown UFs {sorted(bad)}")


def simulate(cfg: dict, seed: int, iv: Interventions = Interventions()) -> World:
    """Simulate one world for scenario `cfg` under interventions `iv`; with
    `iv.journeys`, also the person-level journeys of `iv.journey_people` people
    (spec 3.3), sampled from the same per-person response."""
    run = _run(cfg, seed, iv)
    panel = _long(run["ufs"], run["weeks"], run["cols"], _panel_order(run["channels"]))
    hidden = _long(run["ufs"], run["weeks"], run["hidden"], HIDDEN)
    keep = _window(panel, cfg)
    jt = None
    if iv.journeys:
        jt = journeys.simulate_journeys(run["state"], cfg, Streams(seed), iv.journey_people)
    years = range(pd.Timestamp(cfg["start"]).year, pd.Timestamp(cfg["end"]).year + 1)
    return World(
        panel=panel[keep].reset_index(drop=True),
        hidden=hidden[keep].reset_index(drop=True),
        journeys=jt,
        campaigns=campaigns.make_campaigns(list(run["channels"]), years, stream(seed, "campaigns")),
        cfg=copy.deepcopy(cfg),
    )


def expected_orders(cfg: dict, seed: int, iv: Interventions = Interventions()) -> pd.DataFrame:
    """Noiseless expected orders (uf, week, orders): the Poisson mean of each
    UF-week given the world's hidden state, before the count is drawn. Hidden,
    for truth and tests; never for an estimator."""
    run = _run(cfg, seed, iv)
    out = _long(run["ufs"], run["weeks"], {"orders": run["expected_orders"]}, ["orders"])
    return out[_window(out, cfg)].reset_index(drop=True)


def expected_panel(cfg: dict, seed: int, iv: Interventions = Interventions()) -> pd.DataFrame:
    """One run's noiseless expected orders, the promotion depth and the realised
    spend of every active channel (uf, week, orders, promo_depth, spend_<c>), in
    the scenario's UFs and every week of the grid. The truth is the simulated
    world's: a scenario whose observed weeks stop early (f) still has the later
    weeks here. Hidden, for truth and tests; never for an estimator."""
    run = _run(cfg, seed, iv)
    cols = {**run["cols"], "orders": run["expected_orders"]}
    order = ["orders", "promo_depth"] + [f"spend_{c}" for c in run["channels"]]
    out = _long(run["ufs"], run["weeks"], cols, order)
    return out[out.uf.isin(cfg["ufs"]).to_numpy()].reset_index(drop=True)


def untracked_share(weeks: pd.DatetimeIndex, p: dict) -> np.ndarray:
    """Untracked share of conversions by week (T,): rises linearly from `start`
    at week `rise_from` to `end` at week `rise_to`, flat before and after.
    Each channel multiplies it by its `untracked_mult`."""
    t0, t1 = pd.Timestamp(p["rise_from"]), pd.Timestamp(p["rise_to"])
    frac = np.clip(np.asarray((weeks - t0) / (t1 - t0), float), 0.0, 1.0)
    return p["start"] + (p["end"] - p["start"]) * frac


def channel_untracked(weeks: pd.DatetimeIndex, cfg: dict, channel: str) -> np.ndarray:
    """Untracked share of one channel's touches by week (T,): the schedule times
    the channel's `untracked_mult`, at most 1."""
    mult = cfg["channel_params"][channel]["untracked_mult"]
    return np.minimum(untracked_share(weeks, cfg["tracking"]["untracked"]) * mult, 1.0)


def tracked_share(untracked: np.ndarray, p: dict) -> np.ndarray:
    """Tracked share of a channel's conversions by week (T,)."""
    return np.clip(1 - untracked * p["untracked_mult"], 0.0, 1.0)


# ---------------------------------------------------------------- one run

@dataclass
class Ctx:
    """What every channel section reads."""

    cfg: dict
    iv: Interventions
    rng: Streams
    uf_codes: list[str]
    weeks: pd.DatetimeIndex
    years: np.ndarray
    shape: tuple[int, int]
    events: np.ndarray
    pop: np.ndarray
    online: np.ndarray
    untracked: np.ndarray

    def price(self, c: str, p: dict) -> np.ndarray:
        pr = p["price"]
        return media.unit_price(pr["base"], self.events, pr["event_premium"], pr["noise_sd"],
                                self.rng(f"price_{c}"), self.shape)

    def multiplier(self, c: str) -> np.ndarray:
        """Intervention multiplier of a channel not planned from a budget."""
        mc = self.cfg["media"]
        nominal_2025 = mc["budget_2024"][c] * mc["growth"][2025]
        return media.intervention_multiplier(c, self.uf_codes, self.weeks, self.iv, nominal_2025)


def _run(cfg: dict, seed: int, iv: Interventions) -> dict:
    """Everything `simulate` computes, as (U, T) arrays on the full grid, plus
    the state the journeys sample from."""
    channels = _channels(cfg)
    ufs = load_ufs()
    uf_codes = list(ufs.uf)
    _check_interventions(iv, channels, uf_codes)
    weeks = pd.date_range(cfg["grid"]["start"], cfg["grid"]["end"], freq="7D")
    years = weeks.year.to_numpy()
    shape = (len(ufs), len(weeks))
    calendar = load_calendar()
    rng = Streams(seed)

    # demand (hidden)
    d = cfg["demand"]
    events = demand.event_intensity(weeks, calendar, d["pre_event_share"])
    anchor = demand.anchor_demand(ufs, weeks, load_pmc())
    competitor = demand.competitor_promo(rng("competitor"), len(ufs), weeks, d["competitor"])
    noise = demand.ar1_noise(rng("demand_noise"), shape, d["noise"]["phi"], d["noise"]["sd"])
    base = demand.base_demand(d, anchor, weeks, events, competitor, noise)
    depth = demand.promo_depth(rng("promo_depth"), weeks, calendar, d["promo"], d["pre_event_share"])
    promo_mult = np.exp(d["promo"]["orders_per_depth"] * depth)
    base_orders = base / d["aov"]

    pop = ufs["pop"].to_numpy(float)
    ctx = Ctx(cfg=cfg, iv=iv, rng=rng, uf_codes=uf_codes, weeks=weeks, years=years, shape=shape,
              events=events, pop=pop, online=pop * ufs.internet_share.to_numpy(float),
              untracked=untracked_share(weeks, cfg["tracking"]["untracked"]))

    # the media team's plan
    expected = anchor * demand.trend(weeks, d["trend_per_year"])
    forecast = expected * (1 + d["event_scale"] * events)
    plan, spend, burst = media.team_plan(cfg, channels, uf_codes, weeks, events, iv, base, expected, forecast,
                                         competitor, calendar, rng)

    out = _Outputs(shape)
    state: dict = {"weeks": weeks, "uf_codes": uf_codes, "pop": pop, "exposure": {}, "member": {},
                   "burst": burst}
    neighbors = response.neighbor_matrix(ufs)

    # tv, video, social: fixed audiences, memory kernels
    for c, p in channels.items():
        if p["buy"] in ("grp", "impressions"):
            _fixed_audience(ctx, c, p, plan[c], spend[c], neighbors, out, state)

    # brand memory, then who is in market
    bm = cfg["brand_memory"]
    drive = sum((w * out.resp_now[c] for c, w in bm["driven_by"].items() if c in out.resp_now), np.zeros(shape))
    drive_plan = sum((w * out.resp_plan[c] for c, w in bm["driven_by"].items() if c in out.resp_plan),
                     np.zeros(shape))
    memory = response.brand_memory(drive, drive_plan[:, :52].mean(axis=1), bm["half_life_weeks"])
    lift = 1 + bm["sales_lift"] * memory
    in_market = base_orders * promo_mult * lift
    v = cfg["visits"]
    visits_noise = lognormal(rng("visits_noise"), shape, v["noise_sd"])
    market = response.market_state(cfg["market"], v["per_base_order"], in_market, pop, visits_noise)
    state["market"] = market

    # retargeting and generic search: they mostly reach people who would buy anyway
    for c, p in channels.items():
        if p["buy"] == "retarget_impressions":
            _retarget(ctx, c, p, plan[c], spend[c], market, out, state)
        elif p["buy"] == "generic_clicks":
            _generic_search(ctx, c, p, spend[c], market, out, state)

    # brand queries and brand search
    bq = cfg["brand_queries"]
    driven = sum((w * out.reached[c] for c, w in bq["driven_by"].items() if c in out.reached), np.zeros(shape))
    q_mean = response.brand_queries_expected(base_orders, promo_mult, memory, driven, bq)
    q_noise = lognormal(rng("queries_noise"), shape, bq["noise_sd"])
    queries = counts(q_mean * q_noise, rng("queries"))
    state["brand"] = {
        "sigma_in": (q_mean - driven) * q_noise / (market["q"] * pop[:, None]),
        "noise": q_noise,
        "drive": {c: w for c, w in bq["driven_by"].items() if c in out.reached},
    }
    brand_visits = np.zeros(shape)
    for c, p in channels.items():
        if p["buy"] == "brand_clicks":
            brand_visits += _brand_search(ctx, c, p, queries, q_mean, driven, market, out, state)

    # affiliates: portal clicks mostly from members already in market
    for c, p in channels.items():
        if p["buy"] == "commission":
            _affiliate_touches(ctx, c, p, market, out, state)

    # outcomes
    mean_orders = in_market + sum((out.effect[c] for c in channels), np.zeros(shape))
    orders = counts(mean_orders, rng("orders"))
    aov = d["aov"] * (1 - depth) * lognormal(rng("aov"), shape, d["aov_noise_sd"])
    other_visits = v["per_base_order"] * in_market * visits_noise
    visits = counts(other_visits + brand_visits + out.click_visits, rng("visits"))
    cols = out.cols
    for c, p in channels.items():
        if p["buy"] == "retarget_impressions":
            out.platform[c] = _retarget_claims(ctx, c, p, market, out, mean_orders, state)
        elif p["buy"] == "commission":
            _affiliate_spend(ctx, c, p, market, in_market, out, mean_orders, orders, aov, state)
    for c, per_order in out.platform.items():
        cols[f"platform_conv_{c}"] = counts(orders * per_order, rng(f"platform_{c}"))
    eps = cfg["tracking"]["export_epsilon"]
    if eps is not None:
        for c in channels:
            if f"platform_conv_{c}" in cols:
                cols[f"platform_conv_{c}"] = _privacy_noise(cols[f"platform_conv_{c}"], eps, rng(f"privacy_{c}"))

    cols["brand_queries"] = queries
    cols["visits"] = visits
    cols["orders"] = orders
    cols["sales"] = np.round(orders * aov, 2)
    cols["promo_depth"] = np.broadcast_to(np.round(depth, 4), shape)
    for c in channels:
        cols[f"spend_{c}"] = np.round(cols[f"spend_{c}"], 2)
    state.update(aov=aov, untracked=ctx.untracked)

    return {
        "ufs": uf_codes,
        "weeks": weeks,
        "channels": channels,
        "cols": cols,
        "hidden": {"base_demand": base, "competitor_promo": competitor, "brand_memory": memory},
        "expected_orders": mean_orders,
        "state": state,
    }


@dataclass
class _Outputs:
    """What the channel sections fill: panel columns, extra orders by channel
    (and the part made by people in market), audience x response share,
    response shares now and under the plan, click visits and expected platform
    conversions per order."""

    shape: tuple[int, int]

    def __post_init__(self):
        self.cols: dict[str, np.ndarray] = {}
        self.effect: dict[str, np.ndarray] = {}
        self.effect_in: dict[str, np.ndarray] = {}
        self.reached: dict[str, np.ndarray] = {}
        self.resp_now: dict[str, np.ndarray] = {}
        self.resp_plan: dict[str, np.ndarray] = {}
        self.click_visits = np.zeros(self.shape)
        self.platform: dict[str, np.ndarray] = {}

    def effect_in_market(self, c: str, q: np.ndarray) -> np.ndarray:
        """In-market part of a channel's extra orders; for the fixed-audience
        channels, whose exposure does not depend on the state, q x the effect."""
        return self.effect_in[c] if c in self.effect_in else q * self.effect[c]


def _fixed_audience(ctx: Ctx, c: str, p: dict, plan: np.ndarray, spend: np.ndarray, neighbors: np.ndarray,
                    out: _Outputs, state: dict) -> None:
    """tv (GRP, spillover to adjacent UFs), video and social (impressions)."""
    price = ctx.price(c, p)
    out.cols[f"spend_{c}"] = spend
    audience = (ctx.online if p["audience"]["base"] == "internet" else ctx.pop) * p["audience"]["share"]
    if p["buy"] == "grp":
        # price is R$ per GRP per million inhabitants; 100 GRP = one exposure per person
        cost = price * ctx.pop[:, None] / 1e6
        g, g_plan = media.grp(spend, cost), media.grp(plan, cost)
        out.cols[f"grp_{c}"] = g
        m = response.spill(g, neighbors, p["spillover"]) / 100.0
        m_plan = response.spill(g_plan, neighbors, p["spillover"]) / 100.0
    else:
        impr = np.rint(media.impressions(spend, price))
        m = impr / audience[:, None]
        m_plan = media.impressions(plan, price) / audience[:, None]
        clicks = counts(impr * p["ctr"], ctx.rng(f"clicks_{c}"))
        out.cols[f"impr_{c}"] = impr.astype(np.int64)
        out.cols[f"clicks_{c}"] = clicks
        out.click_visits += clicks
        # the platform claims every tracked buyer it reached this week
        reach_share = audience[:, None] / ctx.online[:, None] * response.reach(m, p["response"]["k"])
        out.platform[c] = reach_share * tracked_share(ctx.untracked, p)
    power, a = _form(ctx.cfg, c, p)
    r, r_plan = _respond(m, m_plan, p, power)
    out.resp_now[c], out.resp_plan[c] = r, r_plan
    out.reached[c] = audience[:, None] * r
    out.effect[c] = a * out.reached[c]
    state["exposure"][c] = m
    state["member"][c] = audience / ctx.pop


def _retarget(ctx: Ctx, c: str, p: dict, plan: np.ndarray, spend: np.ndarray, market: dict, out: _Outputs,
              state: dict) -> None:
    """Impressions served to last week's browsers, except the ghost-ad holdout
    (a share of them, in the holdout weeks, is logged but never served)."""
    cpm = ctx.price(c, p)
    impr = np.rint(media.impressions(spend, cpm))
    hold = p["holdout"]
    in_hold = (ctx.weeks >= pd.Timestamp(hold["start"])) & (ctx.weeks <= pd.Timestamp(hold["end"]))
    held = np.where(in_hold, hold["share"], 0.0)
    treated = market["pool"] * (1 - held)
    m = impr / treated
    m_plan = media.impressions(plan, cpm) / treated
    r, _ = _respond(m, m_plan, p, 1)
    out.effect[c] = p["response"]["a"] * treated * r
    out.effect_in[c] = market["pool_in"] * out.effect[c]
    clicks = counts(impr * p["ctr"], ctx.rng(f"clicks_{c}"))
    out.cols[f"spend_{c}"] = spend
    out.cols[f"impr_{c}"] = impr.astype(np.int64)
    out.cols[f"clicks_{c}"] = clicks
    out.click_visits += clicks
    state[c] = {"m": m, "holdout": held}


def _retarget_claims(ctx: Ctx, c: str, p: dict, market: dict, out: _Outputs, mean_orders: np.ndarray,
                     state: dict) -> np.ndarray:
    """Retargeting claims every tracked buyer it served that week (view-through):
    expected claims per order."""
    treated = market["pool"] * (1 - state[c]["holdout"])
    served = treated * response.reach(state[c]["m"], p["response"]["k"])
    q, pop = market["q"], ctx.pop[:, None]
    others = [o for o in out.effect if o != c]
    in_rate = sum((out.effect_in_market(o, q) for o in others), np.zeros(ctx.shape)) / (q * pop)
    out_rate = sum((out.effect[o] - out.effect_in_market(o, q) for o in others), np.zeros(ctx.shape)) / ((1 - q) * pop)
    share_in = market["pool_in"]
    buyers = served * (share_in * (1 / market["rho"] + in_rate) + (1 - share_in) * out_rate) + out.effect[c]
    return buyers / mean_orders * tracked_share(ctx.untracked, p)


def _generic_search(ctx: Ctx, c: str, p: dict, spend: np.ndarray, market: dict, out: _Outputs,
                    state: dict) -> None:
    """Paid generic search: the budget buys impressions on category queries,
    which in-market people make `in_market_weight` times as often; the reported
    spend is CPC x clicks."""
    cpc = ctx.price(c, p)
    impr = np.rint(media.search_impressions(spend, cpc, p["ctr"]))
    clicks = counts(impr * p["ctr"], ctx.rng(f"clicks_{c}"))
    audience = ctx.online * p["audience"]["share"]
    q = market["q"]
    theta_out = 1.0 / (1.0 + (p["in_market_weight"] - 1.0) * q)
    theta_in = p["in_market_weight"] * theta_out
    m = impr / audience[:, None]
    rp = p["response"]
    r, r_in = response.two_state_share(theta_in * m, theta_out * m, q, rp["b"], rp["k"])
    out.effect[c] = rp["a"] * audience[:, None] * r
    out.effect_in[c] = rp["a"] * audience[:, None] * r_in
    out.cols[f"spend_{c}"] = media.brand_search_spend(clicks, cpc)
    out.cols[f"impr_{c}"] = impr.astype(np.int64)
    out.cols[f"clicks_{c}"] = clicks
    out.click_visits += clicks
    out.cols[f"platform_conv_{c}"] = counts(clicks * p["conv_per_click"] * tracked_share(ctx.untracked, p),
                                            ctx.rng(f"platform_{c}"))
    state["exposure"][c] = m
    state["member"][c] = audience / ctx.pop
    state[c] = {"theta_in": theta_in, "theta_out": theta_out}


def _brand_search(ctx: Ctx, c: str, p: dict, queries: np.ndarray, q_mean: np.ndarray, driven: np.ndarray,
                  market: dict, out: _Outputs, state: dict) -> np.ndarray:
    """Paid ads on brand queries; returns the brand visits (organic and paid)."""
    mult = ctx.multiplier(c)
    top = float((p["coverage"] * mult).max())
    if top > 1.0 + 1e-12:
        # the team's own bursts may saturate coverage (scenario c); an intervention may not, silently
        raise ValueError(f"{c}: interventions put the paid ad on {top:.2f} of brand queries; coverage "
                         f"{p['coverage']} allows a scale of at most {1.0 / p['coverage']:.4g}")
    if c in state["burst"]:
        mult = mult * state["burst"][c]
    coverage = media.brand_coverage(p["coverage"], mult)
    impr = np.rint(queries * coverage)
    clicks = counts(impr * p["ctr_paid"], ctx.rng(f"clicks_{c}"))
    cpc = ctx.price(c, p)
    out.cols[f"spend_{c}"] = media.brand_search_spend(clicks, cpc)
    out.cols[f"impr_{c}"] = impr.astype(np.int64)
    out.cols[f"clicks_{c}"] = clicks
    # the audience is the people searching the brand; exposures are paid ads seen
    sps = p["searches_per_searcher"]
    m = sps * coverage
    m_plan = np.full(ctx.shape, sps * p["coverage"])
    r, _ = _respond(m, m_plan, p, 1)
    out.effect[c] = p["response"]["a"] * (queries / sps) * r
    # scenario e: brand searchers sparked by tv respond (1 + strength) times as much
    strength = ctx.cfg["response_form"]["synergy"]["strength"]
    tv_part = ctx.cfg["brand_queries"]["driven_by"].get("tv", 0.0) * out.reached["tv"] / q_mean \
        if "tv" in out.reached else np.zeros(ctx.shape)
    if strength:
        out.effect[c] = out.effect[c] * (1.0 + strength * tv_part)
    q = market["q"]
    # in-market share of the effect: in-market searches plus the in-market part of the driven ones
    in_part = ((q_mean - driven) + q * (driven + strength * tv_part * q_mean)) / (q_mean * (1.0 + strength * tv_part))
    out.effect_in[c] = in_part * out.effect[c]
    out.cols[f"platform_conv_{c}"] = counts(clicks * p["conv_per_click"] * tracked_share(ctx.untracked, p),
                                            ctx.rng(f"platform_{c}"))
    state["brand"].update(coverage=coverage, sps=sps, tv_drive=ctx.cfg["brand_queries"]["driven_by"].get("tv", 0.0),
                          strength=strength)
    # without the ad, organic results take the clicks back except the extra visits
    return queries * p["ctr_organic_no_ad"] + out.effect[c] / p["conv_per_visit"]


def _affiliate_touches(ctx: Ctx, c: str, p: dict, market: dict, out: _Outputs, state: dict) -> None:
    """Portal clicks of affiliate members; interventions scale the program's
    reach (touches), as they scale coverage for brand search."""
    mult = ctx.multiplier(c)
    if c in state["burst"]:
        mult = mult * state["burst"][c]
    t_in, t_out = p["touches"]["in_market"] * mult, p["touches"]["out_of_market"] * mult
    members = ctx.online * p["audience"]["share"]
    q = market["q"]
    rp = p["response"]
    r, r_in = response.two_state_share(t_in, t_out, q, rp["b"], rp["k"])
    out.effect[c] = rp["a"] * members[:, None] * r
    out.effect_in[c] = rp["a"] * members[:, None] * r_in
    clicks = counts(members[:, None] * (q * t_in + (1 - q) * t_out), ctx.rng(f"clicks_{c}"))
    out.cols[f"clicks_{c}"] = clicks
    out.click_visits += clicks
    state["member"][c] = members / ctx.pop
    state[c] = {"t_in": t_in, "t_out": t_out}


def _affiliate_spend(ctx: Ctx, c: str, p: dict, market: dict, in_market: np.ndarray, out: _Outputs,
                     mean_orders: np.ndarray, orders: np.ndarray, aov: np.ndarray, state: dict) -> None:
    """Attributed orders are the orders of members with a portal click that
    week; the network bills commission x their sales and reports them."""
    k = p["response"]["k"]
    seen_in = 1.0 - (1.0 + state[c]["t_in"] / k) ** (-k)
    seen_out = 1.0 - (1.0 + state[c]["t_out"] / k) ** (-k)
    q = market["q"]
    member = (p["audience"]["share"] * ctx.online / ctx.pop)[:, None]
    others = [o for o in out.effect if o != c]
    others_in = sum((out.effect_in_market(o, q) for o in others), np.zeros(ctx.shape))
    others_all = sum((out.effect[o] for o in others), np.zeros(ctx.shape))
    attributed = member * ((in_market + others_in) * seen_in + (others_all - others_in) * seen_out) + out.effect[c]
    n = binomial(orders, attributed / mean_orders, ctx.rng(f"attributed_{c}"))
    out.cols[f"spend_{c}"] = p["commission"] * n * aov
    out.cols[f"platform_conv_{c}"] = n


def _privacy_noise(values: np.ndarray, epsilon: float, rng: np.random.Generator) -> np.ndarray:
    """Laplace noise of scale 1 / epsilon on exported counts (Dwork and Roth
    2014), rounded and kept at zero or above (post-processing)."""
    noisy = values + rng.laplace(0.0, 1.0 / epsilon, values.shape)
    return np.maximum(np.rint(noisy), 0).astype(np.int64)


def _form(cfg: dict, c: str, p: dict) -> tuple[int, float]:
    """Exponent and scale of the per-person term a (1 - exp(-b N))^power: above
    1 for the reach-threshold channels of scenario e."""
    rt = cfg["response_form"]["reach_threshold"]
    if c in rt["channels"]:
        return rt["power"], p["response"]["a"] * rt["a_scale"]
    return 1, p["response"]["a"]


def _respond(m: np.ndarray, m_plan: np.ndarray, p: dict, power: int) -> tuple[np.ndarray, np.ndarray]:
    """Response share now and under the plan. Weeks before the grid take the
    planned 2022 mean pressure, which no intervention changes."""
    w = response.kernel_weights(p["kernel"])
    pad = m_plan[:, :52].mean(axis=1)
    rp = p["response"]
    if power == 1:
        now = response.response_share(response.effective_exposure(m, pad, w, rp["b"]), rp["k"])
        plan = response.response_share(response.effective_exposure(m_plan, pad, w, rp["b"]), rp["k"])
    else:
        now = response.response_share_power(m, pad, w, rp["b"], rp["k"], power)
        plan = response.response_share_power(m_plan, pad, w, rp["b"], rp["k"], power)
    return now, plan


def _panel_order(channels: dict[str, dict]) -> list[str]:
    def having(kind: str) -> list[str]:
        return [f"{kind}_{c}" for c, p in channels.items() if kind in COLUMNS_BY_BUY[p["buy"]]]

    return ([f"spend_{c}" for c in channels] + having("grp") + having("impr") + having("clicks") + TOTALS
            + having("platform_conv"))


def _long(ufs: list[str], weeks: pd.DatetimeIndex, cols: dict[str, np.ndarray], order: list[str]) -> pd.DataFrame:
    """(U, T) arrays to a long frame sorted by uf, week."""
    n_w = len(weeks)
    out = {"uf": np.repeat(ufs, n_w), "week": np.tile(weeks.to_numpy(), len(ufs))}
    out.update({name: np.asarray(cols[name]).reshape(-1) for name in order})
    return pd.DataFrame(out)


def _window(frame: pd.DataFrame, cfg: dict) -> np.ndarray:
    return (
        frame.uf.isin(cfg["ufs"]).to_numpy()
        & (frame.week >= pd.Timestamp(cfg["start"])).to_numpy()
        & (frame.week <= pd.Timestamp(cfg["end"])).to_numpy()
    )
