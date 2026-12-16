"""Media buying: the team's spend rule, prices (CPP, CPM, CPC), GRP, impressions, clicks.

The media team plans each channel's annual budget by UF in proportion to last
year's sales and spreads it over weeks following last year's seasonal shape,
with peaks on calendar dates and some week-to-week flighting noise. Brand search
is not planned: its spend is CPC x clicks on brand queries, so it follows demand.
"""
from __future__ import annotations

import numpy as np
import pandas as pd

from mixsim.interventions import Interventions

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


def planned_spend(budget: dict[int, float], years: np.ndarray, share: dict[int, np.ndarray],
                  season: np.ndarray, events: np.ndarray, flight: dict,
                  rng: np.random.Generator) -> np.ndarray:
    """Planned spend (U, T) of a budgeted channel.

    Weekly weight = season x (1 + peak x calendar events) x lognormal flighting
    noise, set to zero in dark weeks. Within each UF and year the weights are
    normalised so that the UF receives budget[year] x share[year][u].
    """
    n_uf = len(next(iter(share.values())))
    z = rng.standard_normal((n_uf, len(years)))
    dark = rng.random((n_uf, len(years))) < flight["dark_prob"]
    sd = flight["noise_sd"]
    w = season * (1 + flight["peak"] * events) * np.exp(sd * z - 0.5 * sd**2)
    w = np.where(dark, 0.0, w)
    spend = np.zeros_like(w)
    for year, s in share.items():
        cols = years == year
        tot = w[:, cols].sum(axis=1, keepdims=True)
        spend[:, cols] = budget[year] * s[:, None] * w[:, cols] / np.where(tot > 0, tot, 1.0)
    return spend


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


def brand_coverage(base: float, multiplier: np.ndarray) -> np.ndarray:
    """Share of brand queries that show the paid ad (U, T). Interventions scale it;
    it cannot exceed 1, so brand search spend saturates at full coverage."""
    return np.minimum(1.0, base * multiplier)


def brand_search_spend(clicks: np.ndarray, cpc: np.ndarray) -> np.ndarray:
    """Brand search spend = CPC x paid clicks on brand queries (endogenous)."""
    return clicks * cpc
