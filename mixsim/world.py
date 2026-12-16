"""The simulated world: configuration, `simulate`, the observed view and its files.

Every world runs on the full grid (27 UFs x 209 Mondays, 2022-01-03 to
2025-12-29) and is then cut to the scenario's observed UFs and weeks. Every
random draw comes from a generator keyed by (seed, stream name) and has a fixed
size, so two calls with the same seed share all draws (common random numbers)
and an intervention changes only what it touches.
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

from mixsim import demand, media, response
from mixsim.anchors import load_calendar, load_pmc, load_ufs
from mixsim.interventions import Interventions

HIDDEN = ["base_demand", "competitor_promo", "brand_memory"]
PUBLIC_CFG = ("scenario", "description", "start", "end", "fit_end", "ufs", "active", "margin_rate")
BUDGETED = {"grp", "impressions"}
BUYS = BUDGETED | {"brand_clicks"}


def load_config(path: Path, scenario: str) -> dict:
    """The `world` block merged with `scenarios.<scenario>`, plus margin_rate.

    `ufs: all` becomes the sorted list of the 27 UF codes.
    """
    with open(path, encoding="utf-8") as f:
        raw = yaml.safe_load(f)
    if scenario not in raw["scenarios"]:
        raise KeyError(f"unknown scenario {scenario!r}; known: {sorted(raw['scenarios'])}")
    cfg = _merge(raw["world"], raw["scenarios"][scenario] or {})
    cfg["scenario"] = scenario
    cfg["margin_rate"] = raw["margin_rate"]
    if cfg["ufs"] == "all":
        cfg["ufs"] = list(load_ufs().uf)
    return cfg


def _merge(base: dict, over: dict) -> dict:
    out = copy.deepcopy(base)
    for key, value in over.items():
        if isinstance(value, dict) and isinstance(out.get(key), dict):
            out[key] = _merge(out[key], value)
        else:
            out[key] = copy.deepcopy(value)
    return out


def stream(seed: int, name: str) -> np.random.Generator:
    """Generator for one named stream; the name hash is stable across sessions."""
    key = int.from_bytes(hashlib.sha256(name.encode("utf-8")).digest()[:8], "little")
    return np.random.default_rng([seed, key])


def _counts(mu: np.ndarray, rng: np.random.Generator) -> np.ndarray:
    """Poisson counts by inversion of shared uniforms: a larger mean never gives a
    smaller count, so worlds under different interventions stay coupled."""
    u = np.clip(rng.random(mu.shape), 1e-12, 1 - 1e-12)
    return stats.poisson.ppf(u, np.maximum(mu, 0.0)).astype(np.int64)


def _lognormal(rng: np.random.Generator, shape: tuple[int, int], sd: float) -> np.ndarray:
    return np.exp(sd * rng.standard_normal(shape) - 0.5 * sd**2)


@dataclass
class World:
    """One simulated world. `hidden` holds base_demand, competitor_promo and
    brand_memory by UF and week; `campaigns.channel_true` and `cfg` (true
    response parameters) are hidden too. Estimators get `observed()` only."""

    panel: pd.DataFrame
    hidden: pd.DataFrame | None
    journeys: pa.Table | None
    campaigns: pd.DataFrame
    cfg: dict

    def observed(self) -> World:
        """The same world without hidden state."""
        return World(
            panel=self.panel.drop(columns=HIDDEN, errors="ignore"),
            hidden=None,
            journeys=self.journeys,
            campaigns=self.campaigns.drop(columns=["channel_true"], errors="ignore"),
            cfg={k: copy.deepcopy(self.cfg[k]) for k in PUBLIC_CFG if k in self.cfg},
        )

    def write(self, outdir: Path) -> None:
        """Write the observed view: panel.parquet, campaigns.parquet and, when the
        world has journeys, journeys.parquet."""
        obs = self.observed()
        outdir = Path(outdir)
        outdir.mkdir(parents=True, exist_ok=True)
        obs.panel.to_parquet(outdir / "panel.parquet", index=False)
        obs.campaigns.to_parquet(outdir / "campaigns.parquet", index=False)
        if obs.journeys is not None:
            pq.write_table(obs.journeys, outdir / "journeys.parquet")


def _channels(cfg: dict) -> dict[str, dict]:
    params = cfg["channel_params"]
    missing = [c for c in cfg["active"] if c not in params]
    if missing:
        raise ValueError(f"channels {missing} have no parameters in configs/world.yaml yet")
    bad = [c for c in cfg["active"] if params[c]["buy"] not in BUYS]
    if bad:
        raise ValueError(f"channels {bad} have an unknown buy type")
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
    """Simulate one world for scenario `cfg` under interventions `iv`."""
    if iv.journeys:
        raise NotImplementedError("person-level journeys come with the full world")
    run = _run(cfg, seed, iv)
    panel = _long(run["ufs"], run["weeks"], run["cols"], _panel_order(run["channels"]))
    hidden = _long(run["ufs"], run["weeks"], run["hidden"], HIDDEN)
    keep = _window(panel, cfg)
    return World(
        panel=panel[keep].reset_index(drop=True),
        hidden=hidden[keep].reset_index(drop=True),
        journeys=None,
        campaigns=_campaigns(run["channels"], cfg),
        cfg=copy.deepcopy(cfg),
    )


def expected_orders(cfg: dict, seed: int, iv: Interventions = Interventions()) -> pd.DataFrame:
    """Noiseless expected orders (uf, week, orders): the Poisson mean of each
    UF-week given the world's hidden state, before the count is drawn. Hidden,
    for truth and tests; never for an estimator."""
    run = _run(cfg, seed, iv)
    out = _long(run["ufs"], run["weeks"], {"orders": run["expected_orders"]}, ["orders"])
    return out[_window(out, cfg)].reset_index(drop=True)


def untracked_share(weeks: pd.DatetimeIndex, p: dict) -> np.ndarray:
    """Untracked share of conversions by week (T,): rises linearly from `start`
    at week `rise_from` to `end` at week `rise_to`, flat before and after.
    Each channel multiplies it by its `untracked_mult`."""
    t0, t1 = pd.Timestamp(p["rise_from"]), pd.Timestamp(p["rise_to"])
    frac = np.clip(np.asarray((weeks - t0) / (t1 - t0), float), 0.0, 1.0)
    return p["start"] + (p["end"] - p["start"]) * frac


def _run(cfg: dict, seed: int, iv: Interventions) -> dict:
    """Everything `simulate` computes, as (U, T) arrays on the full grid."""
    channels = _channels(cfg)
    ufs = load_ufs()
    uf_codes = list(ufs.uf)
    _check_interventions(iv, channels, uf_codes)
    weeks = pd.date_range(cfg["grid"]["start"], cfg["grid"]["end"], freq="7D")
    years = weeks.year.to_numpy()
    shape = (len(ufs), len(weeks))
    calendar = load_calendar()

    def rng(name: str) -> np.random.Generator:
        return stream(seed, name)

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

    # the media team's plan
    expected = anchor * demand.trend(weeks, d["trend_per_year"])
    share = media.uf_share_by_year(base, expected, years)
    season = media.season_shape(expected.sum(axis=0))
    pop = ufs["pop"].to_numpy(float)
    online = pop * ufs.internet_share.to_numpy(float)
    neighbors = response.neighbor_matrix(ufs)
    budget = cfg["media"]["budget_2024"]
    growth = cfg["media"]["growth"]
    untracked = untracked_share(weeks, cfg["tracking"]["untracked"])

    cols: dict[str, np.ndarray] = {}
    effect: dict[str, np.ndarray] = {}      # extra orders by channel
    reached: dict[str, np.ndarray] = {}     # audience x response share
    resp_now: dict[str, np.ndarray] = {}
    resp_plan: dict[str, np.ndarray] = {}
    click_visits = np.zeros(shape)
    platform: dict[str, np.ndarray] = {}    # expected platform conversions per order

    for c, p in channels.items():
        if p["buy"] not in BUDGETED:
            continue
        year_budget = {int(y): budget[c] * growth[int(y)] for y in np.unique(years)}
        plan = media.planned_spend(year_budget, years, share, season, events, p["flight"], rng(f"flight_{c}"))
        spend = plan * media.intervention_multiplier(c, uf_codes, weeks, iv, year_budget[2025])
        pr = p["price"]
        price = media.unit_price(pr["base"], events, pr["event_premium"], pr["noise_sd"], rng(f"price_{c}"), shape)
        cols[f"spend_{c}"] = spend
        audience = (online if p["audience"]["base"] == "internet" else pop) * p["audience"]["share"]
        if p["buy"] == "grp":
            # price is R$ per GRP per million inhabitants; 100 GRP = one exposure per person
            cost = price * pop[:, None] / 1e6
            g, g_plan = media.grp(spend, cost), media.grp(plan, cost)
            cols[f"grp_{c}"] = g
            m = response.spill(g, neighbors, p["spillover"]) / 100.0
            m_plan = response.spill(g_plan, neighbors, p["spillover"]) / 100.0
        else:
            impr = np.rint(media.impressions(spend, price))
            m = impr / audience[:, None]
            m_plan = media.impressions(plan, price) / audience[:, None]
            clicks = _counts(impr * p["ctr"], rng(f"clicks_{c}"))
            cols[f"impr_{c}"] = impr.astype(np.int64)
            cols[f"clicks_{c}"] = clicks
            click_visits += clicks
            # the platform claims every tracked buyer it reached this week
            reach_share = audience[:, None] / online[:, None] * response.reach(m, p["response"]["k"])
            platform[c] = reach_share * _tracked(untracked, p)
        r, r_plan = _respond(m, m_plan, p)
        resp_now[c], resp_plan[c] = r, r_plan
        reached[c] = audience[:, None] * r
        effect[c] = p["response"]["a"] * reached[c]

    # brand memory and brand queries
    bm = cfg["brand_memory"]
    drive = sum((w * resp_now[c] for c, w in bm["driven_by"].items() if c in resp_now), np.zeros(shape))
    drive_plan = sum((w * resp_plan[c] for c, w in bm["driven_by"].items() if c in resp_plan), np.zeros(shape))
    memory = response.brand_memory(drive, drive_plan[:, :52].mean(axis=1), bm["half_life_weeks"])
    lift = 1 + bm["sales_lift"] * memory
    bq = cfg["brand_queries"]
    driven = sum((w * reached[c] for c, w in bq["driven_by"].items() if c in reached), np.zeros(shape))
    q_mean = response.brand_queries_expected(base_orders, promo_mult, memory, driven, bq)
    queries = _counts(q_mean * _lognormal(rng("queries_noise"), shape, bq["noise_sd"]), rng("queries"))
    brand_visits = np.zeros(shape)

    for c, p in channels.items():
        if p["buy"] != "brand_clicks":
            continue
        nominal_2025 = budget[c] * growth[2025]
        coverage = media.brand_coverage(p["coverage"], media.intervention_multiplier(c, uf_codes, weeks, iv, nominal_2025))
        impr = np.rint(queries * coverage)
        clicks = _counts(impr * p["ctr_paid"], rng(f"clicks_{c}"))
        pr = p["price"]
        cpc = media.unit_price(pr["base"], events, pr["event_premium"], pr["noise_sd"], rng(f"price_{c}"), shape)
        cols[f"spend_{c}"] = media.brand_search_spend(clicks, cpc)
        cols[f"impr_{c}"] = impr.astype(np.int64)
        cols[f"clicks_{c}"] = clicks
        # the audience is the people searching the brand; exposures are paid ads seen
        sps = p["searches_per_searcher"]
        m = sps * coverage
        m_plan = np.full(shape, sps * p["coverage"])
        r, _ = _respond(m, m_plan, p)
        effect[c] = p["response"]["a"] * (queries / sps) * r
        # without the ad, organic results take the clicks back except the extra visits
        brand_visits += queries * p["ctr_organic_no_ad"] + effect[c] / p["conv_per_visit"]
        cols[f"platform_conv_{c}"] = _counts(clicks * p["conv_per_click"] * _tracked(untracked, p), rng(f"platform_{c}"))

    # outcomes
    in_market = base_orders * promo_mult * lift
    mean_orders = in_market + sum(effect.values(), np.zeros(shape))
    orders = _counts(mean_orders, rng("orders"))
    aov = d["aov"] * (1 - depth) * _lognormal(rng("aov"), shape, d["aov_noise_sd"])
    v = cfg["visits"]
    other_visits = v["per_base_order"] * in_market * _lognormal(rng("visits_noise"), shape, v["noise_sd"])
    visits = _counts(other_visits + brand_visits + click_visits, rng("visits"))
    for c, per_order in platform.items():
        cols[f"platform_conv_{c}"] = _counts(orders * per_order, rng(f"platform_{c}"))

    cols["brand_queries"] = queries
    cols["visits"] = visits
    cols["orders"] = orders
    cols["sales"] = np.round(orders * aov, 2)
    cols["promo_depth"] = np.broadcast_to(np.round(depth, 4), shape)
    for c in channels:
        cols[f"spend_{c}"] = np.round(cols[f"spend_{c}"], 2)

    return {
        "ufs": uf_codes,
        "weeks": weeks,
        "channels": channels,
        "cols": cols,
        "hidden": {"base_demand": base, "competitor_promo": competitor, "brand_memory": memory},
        "expected_orders": mean_orders,
    }


def _tracked(untracked: np.ndarray, p: dict) -> np.ndarray:
    """Tracked share of a channel's conversions by week (T,)."""
    return np.clip(1 - untracked * p["untracked_mult"], 0.0, 1.0)


def _respond(m: np.ndarray, m_plan: np.ndarray, p: dict) -> tuple[np.ndarray, np.ndarray]:
    """Response share now and under the plan. Weeks before the grid take the
    planned 2022 mean pressure, which no intervention changes."""
    w = response.kernel_weights(p["kernel"])
    pad = m_plan[:, :52].mean(axis=1)
    rp = p["response"]
    now = response.response_share(response.effective_exposure(m, pad, w, rp["b"]), rp["k"])
    plan = response.response_share(response.effective_exposure(m_plan, pad, w, rp["b"]), rp["k"])
    return now, plan


def _panel_order(channels: dict[str, dict]) -> list[str]:
    digital = [c for c, p in channels.items() if p["buy"] != "grp"]
    return (
        [f"spend_{c}" for c in channels]
        + [f"grp_{c}" for c, p in channels.items() if p["buy"] == "grp"]
        + [f"impr_{c}" for c in digital]
        + [f"clicks_{c}" for c in digital]
        + ["brand_queries", "visits", "orders", "sales", "promo_depth"]
        + [f"platform_conv_{c}" for c in digital]
    )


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


def _campaigns(channels: dict[str, dict], cfg: dict) -> pd.DataFrame:
    """One always-on campaign per channel and year (messy names come later)."""
    years = range(pd.Timestamp(cfg["start"]).year, pd.Timestamp(cfg["end"]).year + 1)
    rows = [(f"c_{c}_{y}", f"{c}_{y}", c) for c in channels for y in years]
    return pd.DataFrame(rows, columns=["campaign_id", "name", "channel_true"])
