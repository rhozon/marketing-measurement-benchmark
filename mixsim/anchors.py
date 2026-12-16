"""Real IBGE anchors: UF population, internet access, PMC 2759 index, adjacency, calendar."""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
import yaml
from scipy.interpolate import PchipInterpolator

ROOT = Path(__file__).resolve().parent.parent
PUBLIC = ROOT / "public"
CALENDAR_PATH = ROOT / "configs" / "calendar.yaml"

REGIONS = {"N", "NE", "CO", "SE", "S"}
EVENTS = {"black_friday", "christmas", "mothers_day", "carnival", "holiday"}


def load_ufs() -> pd.DataFrame:
    """27 UFs: uf, region, pop, internet_share, neighbors (list of UF codes)."""
    pop = pd.read_csv(PUBLIC / "pop_uf.csv")[["uf", "region", "pop"]]
    net = pd.read_csv(PUBLIC / "internet_uf.csv")[["uf", "internet_share"]]
    adj = pd.read_csv(PUBLIC / "uf_adjacency.csv", keep_default_na=False)
    adj["neighbors"] = adj.neighbors.str.split()
    u = pop.merge(net, on="uf", validate="1:1").merge(adj[["uf", "neighbors"]], on="uf", validate="1:1")
    assert set(u.region) <= REGIONS
    return u.sort_values("uf").reset_index(drop=True)


def build_pmc(raw: pd.DataFrame) -> pd.DataFrame:
    """Pure step of load_pmc: SIDRA extract to monthly activity 2759 index per UF.

    raw columns: uf, month, idx_2759 (NaN where the UF has no 2759 series),
    idx_total (total retail volume index). The row group uf == "BR" is the country.

    Where a UF has no 2759 value, the fallback is the UF's total retail index
    rescaled to the national 2759 pattern:
        idx = idx_total[uf] / idx_total[BR] * idx_2759[BR]
    and the row is flagged source == "fallback_total". The result never has NaN.
    """
    raw = raw.copy()
    raw["month"] = pd.to_datetime(raw.month)
    br = raw[raw.uf == "BR"].set_index("month")
    ufs = raw[raw.uf != "BR"].copy()
    if br.idx_2759.isna().any() or br.idx_total.isna().any():
        raise ValueError("national 2759 and total index are needed for the fallback")
    scale = (br.idx_2759 / br.idx_total).reindex(ufs.month).to_numpy()
    fallback = ufs.idx_total.to_numpy() * scale
    missing = ufs.idx_2759.isna().to_numpy()
    ufs["idx"] = ufs.idx_2759.where(~missing, pd.Series(fallback, index=ufs.index))
    ufs["source"] = ["fallback_total" if m else "2759" for m in missing]
    if ufs.idx.isna().any():
        bad = ufs.loc[ufs.idx.isna(), ["uf", "month"]]
        raise ValueError(f"no 2759 value and no total-retail fallback for:\n{bad}")
    return ufs[["uf", "month", "idx", "source"]].sort_values(["uf", "month"]).reset_index(drop=True)


def load_pmc() -> pd.DataFrame:
    """Monthly PMC index for activity 2759 by UF, 2022-01 to 2025-12: uf, month, idx, source."""
    p = pd.read_csv(PUBLIC / "pmc_2759.csv", parse_dates=["month"])
    return p[["uf", "month", "idx", "source"]]


def load_calendar(path: Path | str = CALENDAR_PATH) -> pd.DataFrame:
    """Event calendar: date, event, weight (relative size of the demand effect)."""
    with open(path, encoding="utf-8") as f:
        cfg = yaml.safe_load(f)
    c = pd.DataFrame(cfg["events"])
    c["date"] = pd.to_datetime(c.date)
    unknown = set(c.event) - EVENTS
    if unknown:
        raise ValueError(f"unknown events: {unknown}")
    return c[["date", "event", "weight"]].sort_values("date").reset_index(drop=True)


def _days(x) -> "np.ndarray":
    """Datetimes as float days since 1970, independent of the datetime unit."""
    return ((pd.DatetimeIndex(x) - pd.Timestamp("1970-01-01")) / pd.Timedelta(days=1)).to_numpy(float)


def weekly_pmc(pmc: pd.DataFrame, weeks: pd.DatetimeIndex) -> pd.DataFrame:
    """Monthly to weekly: monotone cubic (PCHIP) interpolation of the monthly index.

    Each monthly value sits at mid-month (the 15th). Dates before the first or after
    the last mid-month are held at the end value. Returns uf, week, idx.
    """
    weeks = pd.DatetimeIndex(weeks)
    out = []
    for uf, g in pmc.groupby("uf"):
        g = g.sort_values("month")
        knots = _days(g.month + pd.Timedelta(days=14))
        t = _days(weeks).clip(knots[0], knots[-1])
        vals = PchipInterpolator(knots, g.idx.to_numpy(float))(t)
        out.append(pd.DataFrame({"uf": uf, "week": weeks, "idx": vals}))
    return pd.concat(out, ignore_index=True)
