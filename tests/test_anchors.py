import pandas as pd
import pytest

from mixsim.anchors import build_pmc, load_calendar, load_pmc, load_ufs, weekly_pmc
from tests.conftest import fake_sidra_with_gap

CALENDAR = "configs/calendar.yaml"


def test_ufs_complete():
    u = load_ufs()
    assert len(u) == 27 and u.uf.is_unique
    assert u.internet_share.between(0.5, 1.0).all()
    assert set(u.region) == {"N", "NE", "CO", "SE", "S"}
    assert all(set(n) <= set(u.uf) for n in u.neighbors)
    assert all(a in u.set_index("uf").neighbors[b] for a, b in [("SC", "RS"), ("RS", "SC")])


def test_adjacency_symmetric_and_no_self_loops():
    nb = load_ufs().set_index("uf").neighbors
    for a, ns in nb.items():
        assert a not in ns
        assert all(a in nb[b] for b in ns)


def test_pmc_covers_2022_2025_no_nan():
    p = load_pmc()
    assert p.groupby("uf").month.nunique().eq(48).all()
    assert p.idx.notna().all()


def test_rs_flood_shock_present():
    p = load_pmc().set_index(["uf", "month"]).idx
    assert p["RS", pd.Timestamp("2024-06-01")] / p["RS", pd.Timestamp("2024-04-01")] > 1.30


def test_pmc_fallback_flagged():
    p = load_pmc()
    assert set(p.source) <= {"2759", "fallback_total"}
    assert (p.source == "fallback_total").any()


def test_fallback_fills_missing_uf_months():   # Review Focus 1
    raw = fake_sidra_with_gap(uf="AP", months=["2023-02-01", "2023-03-01"])
    p = build_pmc(raw)
    gap = p[(p.uf == "AP") & p.month.isin(pd.to_datetime(["2023-02-01", "2023-03-01"]))]
    assert gap.idx.notna().all() and (gap.source == "fallback_total").all()
    other = p[(p.uf == "AP") & ~p.month.isin(gap.month)]
    assert (other.source == "2759").all()
    assert "BR" not in set(p.uf)


def test_fallback_without_total_is_an_error_not_nan():
    raw = fake_sidra_with_gap(uf="AP", months=["2023-02-01"])
    raw.loc[(raw.uf == "AP") & (raw.month == "2023-02-01"), "idx_total"] = float("nan")
    with pytest.raises(ValueError):
        build_pmc(raw)


def test_calendar_events():
    c = load_calendar(CALENDAR)
    assert set(c.event) == {"black_friday", "christmas", "mothers_day", "carnival", "holiday"}
    assert c.weight.gt(0).all()
    bf = c[c.event == "black_friday"].date
    assert len(bf) == 4 and (bf.dt.day_of_week == 4).all() and (bf.dt.month == 11).all()
    md = c[c.event == "mothers_day"].date
    assert len(md) == 4 and (md.dt.day_of_week == 6).all()
    assert c.date.min() >= pd.Timestamp("2022-01-01") and c.date.max() <= pd.Timestamp("2025-12-31")


def test_weekly_pmc_interpolates_monotone_without_nan():
    p = load_pmc()
    weeks = pd.date_range("2022-01-03", "2025-12-29", freq="7D")
    assert len(weeks) == 209
    w = weekly_pmc(p, weeks)
    assert w.groupby("uf").size().eq(209).all() and w.idx.notna().all()
    # exact at mid-month knots: a monthly value is reproduced on the 15th
    one = p[(p.uf == "SP") & (p.month == "2023-05-01")].idx.iloc[0]
    d = pd.DatetimeIndex(["2023-05-15"])
    assert weekly_pmc(p[p.uf == "SP"], d).idx.iloc[0] == pytest.approx(one)
    # monotone: no overshoot beyond the neighbouring monthly knots
    sp = p[p.uf == "SP"].set_index("month").idx
    d = pd.date_range("2023-03-15", "2023-04-15", freq="D")
    ww = weekly_pmc(p[p.uf == "SP"], d).idx
    lo, hi = sorted([sp["2023-03-01"], sp["2023-04-01"]])
    assert ww.between(lo - 1e-9, hi + 1e-9).all()
