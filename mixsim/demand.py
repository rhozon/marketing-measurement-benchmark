"""Base demand by UF and week: real anchors, seasonality, promotion, hidden competitor.

Base demand (R$) = scale x population x internet share x PMC 2759 index (weekly)
x trend x calendar events x competitor promotion x AR(1) noise. It is the weekly
sales the retailer would have at list price with no media, no own promotion and
no brand memory. The scale puts 2024 national base demand at `base_sales_2024`.
"""
from __future__ import annotations

import numpy as np
import pandas as pd

from mixsim.anchors import weekly_pmc

DAY = pd.Timedelta(days=1)


def event_intensity(weeks: pd.DatetimeIndex, calendar: pd.DataFrame, pre_share: float,
                    min_weight: float = 0.0) -> np.ndarray:
    """Calendar pressure per week (T,): the weights of events falling in the week
    (Monday to Sunday) plus `pre_share` times the weights of next week's events."""
    out = np.zeros(len(weeks))
    for date, weight in calendar.loc[calendar.weight >= min_weight, ["date", "weight"]].itertuples(index=False):
        i = _week_of(weeks, date)
        if i is None:
            continue
        out[i] += weight
        if i > 0:
            out[i - 1] += pre_share * weight
    return out


def _week_of(weeks: pd.DatetimeIndex, date: pd.Timestamp) -> int | None:
    i = int(weeks.searchsorted(date, side="right")) - 1
    if i < 0 or date >= weeks[i] + 7 * DAY:
        return None
    return i


def anchor_demand(ufs: pd.DataFrame, weeks: pd.DatetimeIndex, pmc: pd.DataFrame) -> np.ndarray:
    """Category demand anchor (U, T): population x internet share x PMC index / 100."""
    w = weekly_pmc(pmc[pmc.uf.isin(ufs.uf)], weeks)
    idx = w.pivot(index="uf", columns="week", values="idx").loc[ufs.uf].to_numpy(float)
    size = (ufs["pop"] * ufs.internet_share).to_numpy(float)
    return size[:, None] * idx / 100.0


def trend(weeks: pd.DatetimeIndex, per_year: float) -> np.ndarray:
    """Multiplicative growth, 1 at mid-2024."""
    years = (weeks - pd.Timestamp("2024-07-01")) / (365.25 * DAY)
    return (1.0 + per_year) ** np.asarray(years, float)


def competitor_promo(rng: np.random.Generator, n_uf: int, weeks: pd.DatetimeIndex, p: dict) -> np.ndarray:
    """Hidden competitor promotion intensity (U, T) in [0, 1].

    Each year has Poisson(`promos_per_year`) promotions (at most `max_per_year`),
    each with a random start week, a duration in `weeks`, an intensity in
    `intensity` and a random set of UFs (each UF joins with prob `uf_share`).
    The draws have a fixed size, so they never depend on an intervention.
    """
    years = weeks.year.to_numpy()
    out = np.zeros((n_uf, len(weeks)))
    k = p["max_per_year"]
    lo_w, hi_w = p["weeks"]
    for year in np.unique(years):
        cols = np.flatnonzero(years == year)
        n = min(rng.poisson(p["promos_per_year"]), k)
        start = rng.integers(0, len(cols), size=k)
        length = rng.integers(lo_w, hi_w + 1, size=k)
        level = rng.uniform(*p["intensity"], size=k)
        joins = rng.random((k, n_uf)) < p["uf_share"]
        for j in range(n):
            span = cols[start[j]:start[j] + length[j]]
            rows = np.flatnonzero(joins[j])
            out[np.ix_(rows, span)] = np.maximum(out[np.ix_(rows, span)], level[j])
    return out


def promo_depth(rng: np.random.Generator, weeks: pd.DatetimeIndex, calendar: pd.DataFrame,
                p: dict, pre_share: float) -> np.ndarray:
    """Own national discount depth per week (T,), drawn on event dates.

    Events with weight >= `min_weight` get depth = weight x U(depth range) in their
    week and `pre_share` of it in the week before; overlapping events keep the max.
    One uniform per calendar row, drawn for every row.
    """
    u = rng.uniform(*p["depth"], size=len(calendar))
    out = np.zeros(len(weeks))
    for (date, weight), draw in zip(calendar[["date", "weight"]].itertuples(index=False), u):
        i = _week_of(weeks, date)
        if weight < p["min_weight"] or i is None:
            continue
        depth = weight * draw
        out[i] = max(out[i], depth)
        if i > 0:
            out[i - 1] = max(out[i - 1], pre_share * depth)
    return out


def ar1_noise(rng: np.random.Generator, shape: tuple[int, int], phi: float, sd: float) -> np.ndarray:
    """Stationary AR(1) along weeks, one series per UF, mean of exp(noise) about 1."""
    z = rng.standard_normal(shape)
    e = np.empty(shape)
    e[:, 0] = z[:, 0] * sd / np.sqrt(1 - phi**2)
    for t in range(1, shape[1]):
        e[:, t] = phi * e[:, t - 1] + sd * z[:, t]
    return e - 0.5 * sd**2 / (1 - phi**2)


def base_demand(p: dict, anchor: np.ndarray, weeks: pd.DatetimeIndex, events: np.ndarray,
                competitor: np.ndarray, noise: np.ndarray) -> np.ndarray:
    """Base demand in R$ (U, T), scaled so that 2024 expected base demand (anchors,
    trend and events, no competitor and no noise) sums to `base_sales_2024`."""
    shape = anchor * trend(weeks, p["trend_per_year"]) * (1 + p["event_scale"] * events)
    in_2024 = weeks.year == 2024
    scale = p["base_sales_2024"] / shape[:, in_2024].sum()
    return scale * shape * (1 - p["competitor"]["effect"] * competitor) * np.exp(noise)
