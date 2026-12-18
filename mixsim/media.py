"""Media buying: the team's spend rule, prices (CPP, CPM, CPC), GRP, impressions, clicks.

The media team plans each channel's annual budget by UF in proportion to last
year's sales and spreads it over weeks following last year's seasonal shape,
with peaks on calendar dates and some week-to-week flighting noise (scenario b
plans from this year's sales forecast instead). On top of that plan the team
runs national campaign bursts on dates shared by several channels, reacts to a
competitor's promotion by raising next week's weight, and pushes spend in some
UFs and weeks (RS in June 2024). Brand search and affiliates are not planned:
their spend is CPC x clicks on brand queries and commission x attributed sales,
so both follow demand.
"""
from __future__ import annotations

import numpy as np
import pandas as pd

from mixsim.interventions import Interventions

PLANNED_BUYS = {"grp", "impressions", "retarget_impressions", "generic_clicks"}

WEEKS_PER_YEAR = 52


def uf_share_by_year(base: np.ndarray, expected: np.ndarray, years: np.ndarray) -> dict[int, np.ndarray]:
    """UF share (U,) of each year's budget: last year's base sales by UF.

    The first year has no last year in the grid and uses its own expected demand
    from the anchors (the planner's forecast).
    """
    out = {}
    for year in np.unique(years):
        prev = years == year - 1
        level = base[:, prev].sum(axis=1) if prev.any() else expected[:, years == year].sum(axis=1)
        out[int(year)] = level / level.sum()
    return out


def season_shape(expected_national: np.ndarray) -> np.ndarray:
    """Weekly seasonal shape the planner uses (T,): same week last year where the
    grid has it, else the current week's expected demand."""
    shape = expected_national.copy()
    shape[WEEKS_PER_YEAR:] = expected_national[:-WEEKS_PER_YEAR]
    return shape


def _flight_noise(rng: np.random.Generator, shape: tuple[int, int], flight: dict,
                  noise_scale: float) -> tuple[np.ndarray, np.ndarray]:
    """Lognormal flighting noise (U, T) and dark weeks (U, T) of a planned channel;
    `noise_scale` multiplies both the noise sd and the dark-week probability."""
    z = rng.standard_normal(shape)
    dark = rng.random(shape) < flight["dark_prob"] * noise_scale
    sd = flight["noise_sd"] * noise_scale
    return np.exp(sd * z - 0.5 * sd**2), dark


def planned_spend(budget: dict[int, float], years: np.ndarray, share: dict[int, np.ndarray],
                  season: np.ndarray, events: np.ndarray, flight: dict,
                  rng: np.random.Generator, extra: np.ndarray | None = None,
                  noise_scale: float = 1.0) -> np.ndarray:
    """Planned spend (U, T) of a budgeted channel.

    Weekly weight = season x (1 + peak x calendar events) x lognormal flighting
    noise, set to zero in dark weeks, times `extra` (bursts, competitor
    reaction) when given. Within each UF and year the weights are normalised so
    that the UF receives budget[year] x share[year][u].
    """
    n_uf = len(next(iter(share.values())))
    noise, dark = _flight_noise(rng, (n_uf, len(years)), flight, noise_scale)
    w = season * (1 + flight["peak"] * events) * noise
    w = np.where(dark, 0.0, w)
    if extra is not None:
        w = w * extra
    spend = np.zeros_like(w)
    for year, s in share.items():
        cols = years == year
        tot = w[:, cols].sum(axis=1, keepdims=True)
        spend[:, cols] = budget[year] * s[:, None] * w[:, cols] / np.where(tot > 0, tot, 1.0)
    return spend


def forecast_spend(budget: dict[int, float], years: np.ndarray, forecast: np.ndarray, flight: dict,
                   rng: np.random.Generator, extra: np.ndarray | None = None,
                   noise_scale: float = 1.0) -> np.ndarray:
    """Planned spend (U, T) glued to this year's sales forecast (scenario b).

    Weekly weight = forecast (U, T) x flighting noise, zero in dark weeks, times
    `extra`; each year's budget is split over UFs and weeks in proportion to the
    weights, so both the UF split and the weekly shape follow the forecast.
    """
    noise, dark = _flight_noise(rng, forecast.shape, flight, noise_scale)
    w = np.where(dark, 0.0, forecast * noise)
    if extra is not None:
        w = w * extra
    spend = np.zeros_like(w)
    for year, amount in budget.items():
        cols = years == year
        spend[:, cols] = amount * w[:, cols] / w[:, cols].sum()
    return spend


def burst_calendar(rng: np.random.Generator, weeks: pd.DatetimeIndex, calendar: pd.DataFrame,
                   p: dict) -> np.ndarray:
    """National campaign bursts (T,) in {0, 1}, shared by every channel that bursts.

    Each calendar event with weight >= `min_weight` gets a burst from 1 to
    `pre_weeks` weeks before its week through its week; each year adds
    `extra_per_year` bursts of `extra_weeks` weeks at random starts. Draw sizes
    are fixed, so the calendar never depends on an intervention.
    """
    out = np.zeros(len(weeks))
    lo, hi = p["pre_weeks"]
    pre = rng.integers(lo, hi + 1, size=len(calendar))
    for (date, weight), k in zip(calendar[["date", "weight"]].itertuples(index=False), pre):
        i = int(weeks.searchsorted(date, side="right")) - 1
        if weight < p["min_weight"] or i < 0 or date >= weeks[i] + pd.Timedelta(days=7):
            continue
        out[max(i - k, 0):i + 1] = 1.0
    years = weeks.year.to_numpy()
    n = int(p["extra_per_year"])
    lo, hi = p["extra_weeks"]
    for year in np.unique(years):
        cols = np.flatnonzero(years == year)
        start = rng.integers(0, len(cols), size=n)
        length = rng.integers(lo, hi + 1, size=n)
        for s0, k in zip(start, length):
            out[cols[s0:s0 + k]] = 1.0
    return out


def burst_level(bursts: np.ndarray, lift: float, years: np.ndarray) -> np.ndarray:
    """Multiplier (T,) for channels not bought from a budget (brand search
    coverage, affiliate touches): 1 + lift in burst weeks, rescaled so that each
    year's mean is 1."""
    level = 1.0 + lift * bursts
    for year in np.unique(years):
        cols = years == year
        level[cols] /= level[cols].mean()
    return level


def reaction_weights(competitor: np.ndarray, react: float) -> np.ndarray:
    """Weekly weight multiplier (U, T): the team answers last week's competitor
    promotion (hidden intensity in [0, 1]) with 1 + react x intensity."""
    lagged = np.zeros_like(competitor)
    lagged[:, 1:] = competitor[:, :-1]
    return 1.0 + react * lagged


def push_multiplier(ufs: list[str], weeks: pd.DatetimeIndex, pushes: list[dict]) -> np.ndarray:
    """Spend multiplier (U, T) of the team's local pushes, on top of the budget."""
    m = np.ones((len(ufs), len(weeks)))
    for push in pushes:
        unknown = set(push["ufs"]) - set(ufs)
        if unknown:
            raise ValueError(f"media.local_push: unknown UFs {sorted(unknown)}")
        rows = np.isin(ufs, push["ufs"])
        cols = (weeks >= pd.Timestamp(push["start"])) & (weeks <= pd.Timestamp(push["end"]))
        m[np.ix_(rows, cols)] *= push["scale"]
    return m


def team_plan(cfg: dict, channels: dict[str, dict], uf_codes: list[str], weeks: pd.DatetimeIndex,
              events: np.ndarray, iv: Interventions, base: np.ndarray, expected: np.ndarray, forecast: np.ndarray,
              competitor: np.ndarray, calendar: pd.DataFrame, rng) -> tuple[dict, dict, dict]:
    """The team's plan and the spend after interventions (U, T) of the planned
    channels, and the burst level (T,) of the other channels that burst.

    `rng(name)` gives the run's named streams; `iv` is the run's Interventions.
    """
    mc = cfg["media"]
    years = weeks.year.to_numpy()
    budget, growth = mc["budget_2024"], mc["growth"]
    b = mc["bursts"]
    bursting = set(channels) if b["channels"] == "all" else set(b["channels"]) & set(channels)
    bursts = burst_calendar(rng("bursts"), weeks, calendar, b) if bursting else None
    reaction = reaction_weights(competitor, mc["competitor_reaction"]) if mc["competitor_reaction"] else None
    push = push_multiplier(uf_codes, weeks, mc["local_push"]) if mc["local_push"] else None
    share = uf_share_by_year(base, expected, years)
    season = season_shape(expected.sum(axis=0))
    plan, spend, burst = {}, {}, {}
    for c, p in channels.items():
        if p["buy"] not in PLANNED_BUYS:
            if c in bursting:
                burst[c] = burst_level(bursts, b["lift"], years)
            continue
        extra = reaction
        if c in bursting:
            lifted = 1.0 + b["lift"] * bursts
            extra = lifted if extra is None else extra * lifted
        year_budget = {int(y): budget[c] * growth[int(y)] for y in np.unique(years)}
        if mc["plan"] == "sales_forecast":
            pl = forecast_spend(year_budget, years, forecast, p["flight"], rng(f"flight_{c}"), extra,
                                mc["flight_noise_scale"])
        else:
            pl = planned_spend(year_budget, years, share, season, events, p["flight"], rng(f"flight_{c}"), extra,
                               mc["flight_noise_scale"])
        if push is not None:
            pl = pl * push
        plan[c] = pl
        spend[c] = pl * intervention_multiplier(c, uf_codes, weeks, iv, year_budget[2025])
    return plan, spend, burst


def unit_price(base: float, events: np.ndarray, premium: float, sd: float,
               rng: np.random.Generator, shape: tuple[int, int]) -> np.ndarray:
    """Price per unit bought (U, T): higher on calendar peaks, lognormal noise."""
    z = rng.standard_normal(shape)
    return base * (1 + premium * events) * np.exp(sd * z - 0.5 * sd**2)


def intervention_multiplier(channel: str, ufs: list[str], weeks: pd.DatetimeIndex,
                            iv: Interventions, nominal_2025: float) -> np.ndarray:
    """Factor (U, T) on a channel's planned buying, from every intervention on it.

    Order: 2025 plan (plan / nominal 2025 budget), spend scale, geo tests, then
    switched-off windows (zero).
    """
    m = np.ones((len(ufs), len(weeks)))
    if iv.plan_2025 and channel in iv.plan_2025:
        m[:, weeks.year == 2025] *= iv.plan_2025[channel] / nominal_2025
    m *= iv.spend_scale.get(channel, 1.0)
    for test in iv.geo_tests:
        if test.channel == channel:
            rows = np.isin(ufs, test.ufs)
            cols = (weeks >= pd.Timestamp(test.start)) & (weeks <= pd.Timestamp(test.end))
            m[np.ix_(rows, cols)] *= test.scale
    if channel in iv.channel_off:
        start, end = iv.channel_off[channel]
        m[:, (weeks >= pd.Timestamp(start)) & (weeks <= pd.Timestamp(end))] = 0.0
    return m


def grp(spend: np.ndarray, cost_per_grp: np.ndarray) -> np.ndarray:
    """Gross rating points bought: spend / cost per point."""
    return spend / cost_per_grp


def impressions(spend: np.ndarray, cpm: np.ndarray) -> np.ndarray:
    """Impressions bought: spend / CPM x 1000."""
    return spend / cpm * 1000.0


def search_impressions(spend: np.ndarray, cpc: np.ndarray, ctr: float) -> np.ndarray:
    """Paid search impressions a click budget buys: spend / CPC clicks over CTR."""
    return spend / cpc / ctr


def brand_coverage(base: float, multiplier: np.ndarray) -> np.ndarray:
    """Share of brand queries that show the paid ad (U, T). Interventions scale it;
    it cannot exceed 1, so brand search spend saturates at full coverage."""
    return np.minimum(1.0, base * multiplier)


def brand_search_spend(clicks: np.ndarray, cpc: np.ndarray) -> np.ndarray:
    """Brand search spend = CPC x paid clicks on brand queries (endogenous)."""
    return clicks * cpc
