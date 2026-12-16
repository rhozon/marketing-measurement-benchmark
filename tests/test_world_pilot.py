"""Pilot world: 27 UFs, 209 weeks, tv, social and brand search."""
import pandas as pd
import pytest

from mixsim.anchors import ROOT
from mixsim.interventions import Interventions
from mixsim.world import load_config, simulate

CFG = load_config(ROOT / "configs" / "world.yaml", "pilot")
SEED = 7
ALL_WEEKS = ("2022-01-03", "2025-12-29")
HIDDEN = {"base_demand", "competitor_promo", "brand_memory"}
OBSERVED = {
    "uf", "week",
    "spend_tv", "spend_social", "spend_search_brand",
    "grp_tv",
    "impr_social", "impr_search_brand",
    "clicks_social", "clicks_search_brand",
    "brand_queries", "visits", "orders", "sales", "promo_depth",
    "platform_conv_social", "platform_conv_search_brand",
}


@pytest.fixture(scope="module")
def world():
    return simulate(CFG, SEED)


def test_panel_shape(world):
    p = world.panel
    assert len(p) == 27 * 209
    assert p.uf.nunique() == 27 and p.week.nunique() == 209
    assert p.week.min() == pd.Timestamp("2022-01-03")
    assert p.week.max() == pd.Timestamp("2025-12-29")
    assert set(p.columns) == OBSERVED
    assert not p.isna().any().any()
    assert set(world.hidden.columns) == {"uf", "week"} | HIDDEN
    assert world.journeys is None


def test_crn_identical_without_intervention(world):
    again = simulate(CFG, SEED)
    pd.testing.assert_frame_equal(world.panel, again.panel)
    pd.testing.assert_frame_equal(world.hidden, again.hidden)
    other = simulate(CFG, SEED + 1)
    assert not world.panel.sales.equals(other.panel.sales)


def test_spend_follows_demand(world):
    d = world.panel.merge(world.hidden, on=["uf", "week"], validate="1:1")
    fit = d[d.week < pd.Timestamp("2025-01-01")]
    assert fit.week.nunique() == 157
    assert fit.spend_search_brand.corr(fit.base_demand) > 0.6


def test_brand_queries_rise_with_tv(world):
    off = simulate(CFG, SEED, Interventions(channel_off={"tv": ALL_WEEKS}))
    assert off.panel.spend_tv.eq(0).all() and off.panel.grp_tv.eq(0).all()
    drop = 1 - off.panel.brand_queries.sum() / world.panel.brand_queries.sum()
    assert drop > 0.10
    # common random numbers: the intervention reuses the demand draws
    pd.testing.assert_series_equal(off.hidden.base_demand, world.hidden.base_demand)
    pd.testing.assert_series_equal(off.hidden.competitor_promo, world.hidden.competitor_promo)


def test_switching_brand_search_off_moves_clicks_to_organic(world):
    off = simulate(CFG, SEED, Interventions(channel_off={"search_brand": ALL_WEEKS}))
    assert off.panel.clicks_search_brand.eq(0).all() and off.panel.spend_search_brand.eq(0).all()
    lost_paid = world.panel.clicks_search_brand.sum() - off.panel.clicks_search_brand.sum()
    visit_fall = world.panel.visits.sum() - off.panel.visits.sum()
    assert lost_paid > 0
    assert 0 < visit_fall < 0.5 * lost_paid


def test_observed_drops_hidden(world, tmp_path):
    obs = world.observed()
    assert obs.hidden is None and obs.journeys is None
    assert not HIDDEN & set(obs.panel.columns)
    pd.testing.assert_frame_equal(obs.panel, world.panel)
    assert "channel_true" not in obs.campaigns.columns
    assert "channel_true" in world.campaigns.columns
    # true response parameters and demand settings are hidden too
    assert {"channel_params", "demand", "brand_queries", "brand_memory"}.isdisjoint(obs.cfg)
    assert obs.cfg["active"] == ["tv", "social", "search_brand"]
    world.write(tmp_path)
    assert sorted(f.name for f in tmp_path.iterdir()) == ["campaigns.parquet", "panel.parquet"]
    written = pd.read_parquet(tmp_path / "panel.parquet")
    assert set(written.columns) == OBSERVED
    assert "channel_true" not in pd.read_parquet(tmp_path / "campaigns.parquet").columns
