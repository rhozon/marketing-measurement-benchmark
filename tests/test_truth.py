"""Truth by intervention for world-v1 (spec 3.6): E1 to E7 with common
random numbers, the canonical world's link to the geo-test design panel, and the
checks on interventions the truth relies on."""
import copy
import math

import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.compute as pc
import pytest
import yaml

from mixsim import MIX_DATA
from mixsim.anchors import ROOT
from mixsim.interventions import EXPERIMENTS, GeoTest, Interventions, load_experiments
from mixsim.truth import (
    SPEND_FLOOR,
    TOO_SMALL,
    iroas_one,
    team_plan_2025,
    truth_e1,
    truth_e2,
    truth_e3,
    truth_e4,
    truth_e5,
    truth_e6,
    truth_e7,
)
from mixsim.world import expected_orders, expected_panel, load_config, simulate
from scripts import design_world as dw

CONFIG = ROOT / "configs" / "world.yaml"
CFG = load_config(CONFIG, "a")
SEED = 20261216
CHANNELS = ["tv", "video", "social", "retarget", "search_generic", "search_brand", "affiliate"]
YEAR_2024 = ("2024-01-01", "2024-12-30")
JOBS = 4


@pytest.fixture(scope="module")
def canon() -> Interventions:
    """The canonical world's own interventions: the three geo tests of world-v1."""
    return Interventions(geo_tests=load_experiments())


@pytest.fixture(scope="module")
def e1(canon):
    return truth_e1(CFG, SEED, n_rep=5, base=canon, n_jobs=JOBS)


# ---------------------------------------------------------------- the brief's six tests

def test_brand_search_iroas_low(e1):
    """Blake et al. (2015): brand search buys clicks that organic results would
    have taken; its short-term iROAS is among the two lowest channels."""
    short = e1[e1.horizon == "short13"].set_index("channel").iroas
    assert set(short.index) == set(CHANNELS)
    assert np.isfinite(short).all()
    assert short.rank().loc["search_brand"] <= 2, short.sort_values()


def test_last_click_would_rank_brand_search_high(canon):
    """The trap the truth exposes: in the tracked journeys, the last click before
    a purchase is a brand search more often than almost any other channel."""
    iv = Interventions(geo_tests=canon.geo_tests, journeys=True, journey_people=200_000)
    j = simulate(CFG, SEED, iv).observed().journeys
    j = j.filter(pc.is_in(j["event"], pa.array(["click", "purchase"])))
    t = j.select(["person_id", "ts", "event", "channel"]).to_pandas()
    t["event"], t["channel"] = t.event.astype(str), t.channel.astype(str)
    t = t.sort_values(["person_id", "ts"], kind="stable")
    t["last_click"] = t.channel.where(t.event == "click").groupby(t.person_id).ffill()
    buys = t[t.event == "purchase"]
    assert len(buys) > 300
    share = buys.last_click.value_counts().reindex(CHANNELS, fill_value=0) / len(buys)
    assert "search_brand" in share.nlargest(2).index, share.sort_values(ascending=False)


def test_total_above_short_for_tv(e1):
    """Brand memory keeps lifting sales for months after tv stops: counted to the
    end of the world, tv's iROAS is above its 13-week reading."""
    tv = e1[e1.channel == "tv"].set_index("horizon")
    assert tv.loc["total", "incr_sales"] > tv.loc["short13", "incr_sales"] > 0
    assert tv.loc["total", "iroas"] > tv.loc["short13", "iroas"]


def test_e6_beats_current(canon):
    """The oracle's 2025 plan, within the total and the +-30% rule, brings more
    incremental sales than the team's plan by more than 3 MCSE of the paired
    difference (common random numbers). A short run: 3 worlds, 3 iterations
    from the current plan."""
    cur = team_plan_2025(CFG)
    r = truth_e6(CFG, SEED, 3, None, tv_min=0.0, base=canon, n_random=0, maxiter=3, n_jobs=JOBS)
    assert sum(r["plan"].values()) == pytest.approx(sum(cur.values()), rel=1e-6)
    for c, v in r["plan"].items():
        assert 0.7 * cur[c] * (1 - 1e-9) <= v <= 1.3 * cur[c] * (1 + 1e-9), c
    # the paid ad shows on at most every brand query: coverage 0.80 caps the plan at 1.25x
    cap = cur["search_brand"] / CFG["channel_params"]["search_brand"]["coverage"]
    assert r["plan"]["search_brand"] <= cap * (1 + 1e-9)
    assert r["current"] == cur
    assert r["tv_floor"] == pytest.approx(0.7 * cur["tv"])
    assert r["incr_sales"] > r["current_incr_sales"]
    assert r["gain"] > 3 * r["gain_mcse"] > 0, (r["gain"], r["gain_mcse"])


def test_iroas_na_when_spend_tiny():
    """With less than R$ 1,000 of spend in the
    denominator (spend in the window for E1, spend changed for E2 and a test),
    iROAS and mROAS are NA with the note "spend too small", never Inf or a huge
    number; the incremental sales stay finite."""
    tiny = copy.deepcopy(CFG)
    tiny["media"]["budget_2024"]["retarget"] = 600.0      # R$ 600 in 2024, every UF
    e1 = truth_e1(tiny, SEED, 2, channels=["retarget"])
    assert (e1.spend < SPEND_FLOOR).all() and (e1.spend > 0).all()
    assert e1.iroas.isna().all() and (e1.note == TOO_SMALL).all()
    assert np.isfinite(e1.incr_sales).all()
    e2 = truth_e2(tiny, SEED, 2, channels=["retarget"])
    assert e2.mroas.isna().all() and (e2.note == TOO_SMALL).all()
    test = GeoTest("tiny", "retarget", ["SP", "RJ"], "2024-03-04", "2024-04-08", 0.0)
    e4 = truth_e4(tiny, SEED, 2, [test])
    assert e4.iroas.isna().all() and (e4.note == TOO_SMALL).all()
    assert np.isfinite(e4.lift_sales).all()
    assert math.isnan(iroas_one(tiny, SEED, "retarget", YEAR_2024))
    # a channel the world already switched off: nothing spent in the window
    off = Interventions(channel_off={"retarget": YEAR_2024})
    e1_off = truth_e1(CFG, SEED, 1, base=off, channels=["retarget"])
    assert (e1_off.spend == 0).all() and e1_off.iroas.isna().all() and (e1_off.note == TOO_SMALL).all()


def test_truth_stable_across_seeds(e1, canon):
    """A second block of seeds gives the same E1 within 3 combined MCSE."""
    other = truth_e1(CFG, SEED + 1000, n_rep=5, base=canon, channels=["tv", "social", "search_brand"], n_jobs=JOBS)
    b = other.set_index(["channel", "horizon"])
    a = e1.set_index(["channel", "horizon"]).loc[b.index]
    z = (a.iroas - b.iroas).abs() / np.sqrt(a.mcse**2 + b.mcse**2)
    assert (b.mcse > 0).all()
    assert (z <= 3).all(), z


# ---------------------------------------------------------------- E2, E3, E5, E7

def test_e3_e5_e7_shapes(canon):
    """E3 stops at brand search's coverage cap (NA above it, never a silent
    cap); E5 counts the purchases of the journey sample, proportional to its
    size; E7 gives the 52 weeks of 2025."""
    e3 = truth_e3(CFG, SEED, 2, grid=np.array([0.0, 1.0, 1.5]), base=canon, channels=["search_brand"])
    e3 = e3.set_index("mult")
    assert e3.loc[0.0, "incr_sales"] == 0.0 and e3.loc[1.0, "incr_sales"] > 0
    assert math.isnan(e3.loc[1.5, "incr_sales"]) and "coverage" in e3.loc[1.5, "note"]
    e5 = truth_e5(CFG, SEED, 2, base=canon, channels=["social"])
    small = truth_e5(CFG, SEED, 2, base=canon, channels=["social"], people=200_000)
    assert (e5.incr_purchases > 0).all()
    assert small.incr_purchases.iloc[0] == pytest.approx(e5.incr_purchases.iloc[0] / 10, rel=1e-3)
    assert 300 < e5.incr_sales.iloc[0] / e5.incr_purchases.iloc[0] < 1000     # R$ per order
    e7 = truth_e7(CFG, SEED, 2, {"current": team_plan_2025(CFG)}, base=canon)
    assert e7.week.dt.year.eq(2025).all() and len(e7) == 52
    assert (e7.sales > 0).all() and (e7.mcse > 0).all()


# ---------------------------------------------------------------- the canonical world

def test_load_experiments_reads_the_design():
    """The geo tests of world-v1 come from configs/experiments.yaml,
    treated UFs, dates and scale only; buffer, excluded and shock-excluded UFs
    are never treated."""
    tests = load_experiments()
    raw = yaml.safe_load(EXPERIMENTS.read_text(encoding="utf-8"))
    assert [t.test_id for t in tests] == ["T1", "T2", "T3"]
    for t, r in zip(tests, raw["tests"]):
        assert (t.channel, t.ufs, t.start, t.end, t.scale) == (r["channel"], r["ufs"], r["start"], r["end"],
                                                               float(r["scale"]))
        assert not set(t.ufs) & (set(r["exclude"]) | set(r["buffer"]))
        for shock in raw["rule"]["shock_exclusions"]["shocks"]:
            if t.end >= shock["from"]:
                assert shock["uf"] not in t.ufs, (t.test_id, shock["uf"])


def test_canonical_world_before_2024_is_the_design_panel(canon):
    """The canonical world (geo tests on) has the same
    observed rows before 2024 as the no-test design world the geo-test design drew T1 to T3
    on, and its panel does not depend on the journeys."""
    panel = simulate(CFG, dw.DESIGN_SEED, canon).observed().panel
    pre = panel[panel.week < pd.Timestamp(dw.PRE_END)].reset_index(drop=True)
    design, _ = dw.design_panel(CFG, dw.DESIGN_SEED)
    pd.testing.assert_frame_equal(pre, design)
    with_j = simulate(CFG, SEED, Interventions(geo_tests=canon.geo_tests, journeys=True, journey_people=2_000))
    pd.testing.assert_frame_equal(with_j.observed().panel, panel)


def test_canonical_world_matches_the_written_design_panel(canon):
    """The same check against the file r/design_tests.R read."""
    written = MIX_DATA / "design" / "panel.parquet"
    if not written.exists():
        pytest.skip(f"{written} not on this machine")
    panel = simulate(CFG, dw.DESIGN_SEED, canon).observed().panel
    pre = panel[panel.week < pd.Timestamp(dw.PRE_END)].reset_index(drop=True)
    pd.testing.assert_frame_equal(pre, pd.read_parquet(written), check_dtype=False)


def test_expected_panel_is_one_run_of_the_world(canon):
    """expected_panel gives the expected orders and the realised spend of the
    same run as simulate and expected_orders; it covers every week of the grid
    in the scenario's UFs, also for scenario f, whose observed weeks stop in
    2024 (the truth is the simulated world's, the window is what estimators see)."""
    ep = expected_panel(CFG, SEED, canon)
    w = simulate(CFG, SEED, canon).panel
    eo = expected_orders(CFG, SEED, canon)
    np.testing.assert_array_equal(ep.orders.to_numpy(), eo.orders.to_numpy())
    for col in [f"spend_{c}" for c in CHANNELS] + ["promo_depth"]:
        np.testing.assert_array_equal(ep[col].to_numpy(), w[col].to_numpy(), err_msg=col)
    f = load_config(CONFIG, "f")
    epf = expected_panel(f, SEED)
    assert set(epf.uf) == set(f["ufs"]) and epf.week.nunique() == 209


# ---------------------------------------------------------------- interventions the truth relies on

def test_data_relative_inside_and_outside_mix_data(tmp_path, monkeypatch):
    """The manifest's world path: relative to $MIX_DATA with forward slashes when the world is
    inside it, kept as given (forward slashes) when it is not."""
    import scripts.truth as st

    data = tmp_path / "data"
    monkeypatch.setattr(st, "MIX_DATA", data)
    inside = data / "world-v1" / "a" / "rep_0"
    assert st.data_relative(inside) == "world-v1/a/rep_0"
    assert st.data_relative(str(inside)) == "world-v1/a/rep_0"
    assert st.data_relative(data) == "."
    outside = tmp_path / "elsewhere" / "rep_0"
    assert st.data_relative(outside) == outside.as_posix()
    assert "\\" not in st.data_relative(outside)
    sibling = tmp_path / "data-old" / "rep_0"             # shares the prefix, not the folder
    assert st.data_relative(sibling) == sibling.as_posix()


def test_bad_interventions_raise():
    """Dates are week Mondays with start on or before end, scales are at least
    0, and brand search's ad cannot show on more than every brand query: none of
    these may shift or cap silently."""
    week = ("2024-03-04", "2024-04-08")
    with pytest.raises(ValueError, match="Monday"):
        GeoTest("x", "tv", ["SP"], "2024-03-05", week[1], 0.0)
    with pytest.raises(ValueError, match="Monday"):
        GeoTest("x", "tv", ["SP"], week[0], "2024-04-09", 0.0)
    with pytest.raises(ValueError, match="after"):
        GeoTest("x", "tv", ["SP"], week[1], week[0], 0.0)
    with pytest.raises(ValueError, match="scale"):
        GeoTest("x", "tv", ["SP"], *week, -0.5)
    with pytest.raises(ValueError, match="Monday"):
        Interventions(channel_off={"tv": ("2024-01-02", "2024-12-30")})
    with pytest.raises(ValueError, match="after"):
        Interventions(channel_off={"tv": ("2024-12-30", "2024-01-01")})
    with pytest.raises(ValueError, match="scale"):
        Interventions(spend_scale={"tv": -1.0})
    with pytest.raises(ValueError, match="plan"):
        Interventions(plan_2025={"tv": -1.0})
    big = GeoTest("x", "search_brand", ["SP"], *week, 1.5)
    with pytest.raises(ValueError, match="coverage"):
        expected_orders(CFG, SEED, Interventions(geo_tests=[big]))
    at_cap = GeoTest("x", "search_brand", ["SP"], *week, 1.25)
    expected_orders(CFG, SEED, Interventions(geo_tests=[at_cap]))


def test_crn_other_channels_and_earlier_weeks_untouched():
    """Common random numbers: tv off leaves social's spend and clicks as they
    were; a 2025 plan leaves every row before 2025 as it was."""
    base = simulate(CFG, SEED).panel
    tv_off = simulate(CFG, SEED, Interventions(channel_off={"tv": ("2022-01-03", "2025-12-29")})).panel
    assert tv_off.spend_tv.eq(0).all()
    for col in ("spend_social", "clicks_social"):
        pd.testing.assert_series_equal(base[col], tv_off[col])
    plan = {c: 1.2 * v for c, v in team_plan_2025(CFG).items()}
    p25 = simulate(CFG, SEED, Interventions(plan_2025=plan)).panel
    before = base.week < pd.Timestamp("2025-01-01")
    pd.testing.assert_frame_equal(base[before], p25[before])
    assert not base.spend_tv[~before].equals(p25.spend_tv[~before])
