"""Pilot world: 27 UFs, 209 weeks, tv, social and brand search."""
import copy

import numpy as np
import pandas as pd
import pytest
from scipy.optimize import least_squares
from scipy.signal import lfilter

from mixsim.anchors import ROOT
from mixsim.interventions import Interventions
from mixsim.world import expected_orders, load_config, simulate, untracked_share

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
    """Over time within each UF (UF means removed, so size does not count): brand search, billed by
    the click on brand queries, and social, planned from last year's sales."""
    d = world.panel.merge(world.hidden, on=["uf", "week"], validate="1:1")
    fit = d[d.week < pd.Timestamp("2025-01-01")]
    assert fit.week.nunique() == 157
    within = fit.set_index("uf")[["spend_search_brand", "spend_social", "base_demand"]]
    within = within - within.groupby("uf").transform("mean")
    assert within.spend_search_brand.corr(within.base_demand) > 0.6
    assert within.spend_social.corr(within.base_demand) > 0.5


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


def _adstock_hill_misfit(x: np.ndarray, y: np.ndarray, burn: int = 13) -> float:
    """Relative RMSE (RMSE / mean of y) of the best least-squares fit
    y ~ beta x Hill(geometric adstock of x; decay, half-saturation, slope)."""
    xs = x / x.mean()

    def fit(theta):
        decay, log_half, slope, log_beta = theta
        stock = lfilter([1 - decay], [1, -decay], xs)
        hill = stock**slope / (stock**slope + np.exp(log_half) ** slope)
        return (np.exp(log_beta) * hill - y)[burn:]

    best = np.inf
    for decay in (0.1, 0.5, 0.85):
        r = least_squares(fit, x0=[decay, 0.0, 1.0, np.log(2 * y.max())],
                          bounds=([0.0, -6.0, 0.2, -np.inf], [0.99, 6.0, 6.0, np.inf]))
        best = min(best, np.sqrt(np.mean(r.fun**2)))
    return best / y[burn:].mean()


def _contribution(cfg: dict, channel: str, on: pd.DataFrame) -> pd.DataFrame:
    """Noiseless expected weekly orders the channel adds, by UF (uf x week)."""
    off = expected_orders(cfg, SEED, Interventions(channel_off={channel: ALL_WEEKS}))
    return (on.orders - off.orders).to_numpy().reshape(on.uf.nunique(), -1)


def test_aggregate_form_is_not_adstock_hill(world):
    """Spec 3.4: the true aggregate response is not geometric adstock with Hill
    saturation. Each channel's contribution is fitted by adstock + Hill on its own
    bought units, one UF at a time, and must fit at least 3 times worse than an
    in-form control (exponential kernel, no spillover, no memory)."""
    ufs = ["SP", "MG", "BA", "RS", "PA"]
    rows = [list(world.panel.uf.unique()).index(u) for u in ufs]
    on = expected_orders(CFG, SEED)
    control = copy.deepcopy(CFG)
    control["channel_params"]["tv"].update(spillover=0.0, kernel={"type": "exponential", "tau_weeks": 2.0, "max_lag": 13})
    control["channel_params"]["social"]["kernel"] = {"type": "exponential", "tau_weeks": 0.7, "max_lag": 4}
    control["brand_memory"]["driven_by"] = {}
    on_control = expected_orders(control, SEED)
    for channel, units in [("tv", "grp_tv"), ("social", "impr_social")]:
        x = world.panel[units].to_numpy(float).reshape(world.panel.uf.nunique(), -1)
        y_true = _contribution(CFG, channel, on)
        y_ctrl = _contribution(control, channel, on_control)
        true_misfit = np.mean([_adstock_hill_misfit(x[r], y_true[r]) for r in rows])
        ctrl_misfit = np.mean([_adstock_hill_misfit(x[r], y_ctrl[r]) for r in rows])
        assert true_misfit > 3 * ctrl_misfit, (channel, true_misfit, ctrl_misfit)


def test_untracked_share_rises_by_week():
    weeks = pd.date_range(*ALL_WEEKS, freq="7D")
    share = untracked_share(weeks, CFG["tracking"]["untracked"])
    assert share[0] == pytest.approx(0.25) and share[156] == pytest.approx(0.55)
    assert np.allclose(share[weeks.year == 2025], 0.55)
    assert np.abs(np.diff(share)).max() <= (0.55 - 0.25) / 156 + 1e-12
