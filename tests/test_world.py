"""Full world: seven channels, traps, journeys, ghost holdout, messy
campaign names and scenarios a to f, plus the pilot regression."""
import copy
import hashlib
import itertools
import json
import time

import numpy as np
import pandas as pd
import pyarrow.compute as pc
import pyarrow.parquet as pq
import pytest
import yaml
from scipy.optimize import least_squares
from scipy.signal import lfilter

from mixsim.anchors import ROOT, load_ufs
from mixsim.campaigns import HINTS, make_campaigns
from mixsim.interventions import GeoTest, Interventions
from mixsim.journeys import sample_sizes
from mixsim.truth import expected_sales, promo_depth
from mixsim.world import channel_untracked, expected_orders, load_config, simulate, stream, untracked_share

CONFIG = ROOT / "configs" / "world.yaml"
CFG = load_config(CONFIG, "a")
SEED = 20261216
ALL_WEEKS = ("2022-01-03", "2025-12-29")
FIT_END = pd.Timestamp("2024-12-30")
CHANNELS = ["tv", "video", "social", "retarget", "search_generic", "search_brand", "affiliate"]
PLANNED = ["tv", "video", "social", "retarget", "search_generic"]     # bought from a budget
JOURNEY_PEOPLE = 400_000

# Digests of the pilot frames computed with the code of commit 1a72778,
# before the full world was added; restated at 10 significant digits from frames
# whose exact digests still matched that commit.
PILOT_DIGESTS = {
    "panel_7": "055420bc369b234965c29727552adb7dbc0e2a8a3cb0b52815c6fb7d1ba97cd4",
    "hidden_7": "8b47ffa9b5d8b661e8e47f1afa75ff671d6e342da2247d51b6ba752e355bd995",
    "panel_31000_geo": "d48a45b004ebdb0a830712242e449631eaa9f3912759386649a6e0407fa87c0d",
    "expected_orders_7_tv_off": "e3a8a75af58fab0cefc591b7deaa08f9344117032a889f17d3defe2088bf7014",
    "expected_orders_7_plan": "10b585b599cd885a8c74b383eac41f52ac102a80e68cb32a0b8a1d118b9adbb6",
}


def _digest(frame: pd.DataFrame) -> str:
    """sha256 over column names and column values, in column order. Floats are
    kept to 10 significant digits: the maths libraries of Windows and Linux
    differ in the last bit (relative difference below 1e-15)."""
    h = hashlib.sha256()
    for col in frame.columns:
        h.update(col.encode())
        v = frame[col].to_numpy()
        if v.dtype == object:
            h.update("\x1f".join(map(str, v)).encode())
        else:
            if v.dtype.kind == "f":
                v = np.array([float(f"{x:.9e}") for x in v]) + 0.0
            h.update(np.ascontiguousarray(v).tobytes())
    return h.hexdigest()


def _fit(frame: pd.DataFrame) -> pd.DataFrame:
    return frame[frame.week <= FIT_END]


def _within_corr(frame: pd.DataFrame, x: str, y: str) -> float:
    """Pearson correlation of two series after removing each UF's own mean,
    pooled over UF-weeks: co-movement over time, not UF size."""
    g = frame.groupby("uf")
    dx = frame[x] - g[x].transform("mean")
    dy = frame[y] - g[y].transform("mean")
    return float(np.corrcoef(dx, dy)[0, 1])


@pytest.fixture(scope="module")
def world():
    return simulate(CFG, SEED)


@pytest.fixture(scope="module")
def jworld():
    return simulate(CFG, SEED, Interventions(journeys=True, journey_people=JOURNEY_PEOPLE))


def test_pilot_world_unchanged():
    """The pilot scenario reproduces the panel, hidden state and
    expected orders it gave before the full world was added, with and without interventions."""
    cfg = load_config(CONFIG, "pilot")
    w = simulate(cfg, 7)
    geo = GeoTest("T2", "social", ["CE", "PB", "PA", "GO", "ES", "SC"], "2024-07-15", "2024-08-19", 0.0)
    got = {
        "panel_7": _digest(w.panel),
        "hidden_7": _digest(w.hidden),
        "panel_31000_geo": _digest(simulate(cfg, 31000, Interventions(geo_tests=[geo])).panel),
        "expected_orders_7_tv_off": _digest(
            expected_orders(cfg, 7, Interventions(channel_off={"tv": ("2024-01-01", "2024-12-30")}))),
        "expected_orders_7_plan": _digest(
            expected_orders(cfg, 7, Interventions(plan_2025={"tv": 30e6, "social": 25e6, "search_brand": 9e6}))),
    }
    assert got == PILOT_DIGESTS


def test_scenarios_load_as_specified():
    """Spec 5: scenarios a to f simulate; f has 5 UFs and 104 weeks; b and c
    meet the correlation floors written in their `checks` blocks."""
    worlds = {}
    for s in "abcdef":
        cfg = load_config(CONFIG, s)
        w = simulate(cfg, SEED)
        assert not w.panel.isna().any().any(), s
        assert {f"spend_{c}" for c in CHANNELS} <= set(w.panel.columns), s
        worlds[s] = (cfg, w)

    f = worlds["f"][1].panel
    assert set(f.uf) == {"SP", "MG", "PR", "PE", "PA"}
    assert f.week.nunique() == 104 and len(f) == 5 * 104

    cfg_b, b = worlds["b"]
    d = _fit(b.panel.merge(b.hidden, on=["uf", "week"], validate="1:1"))
    d = d.assign(spend_total=d[[f"spend_{c}" for c in CHANNELS]].sum(axis=1))
    assert _within_corr(d, "spend_total", "base_demand") >= cfg_b["checks"]["min_corr_spend_base_demand"]

    cfg_c, c = worlds["c"]
    p = _fit(c.panel)
    floor = cfg_c["checks"]["min_pairwise_spend_corr"]
    corr = {(x, y): _within_corr(p, f"spend_{x}", f"spend_{y}") for x, y in itertools.combinations(CHANNELS, 2)}
    assert min(corr.values()) >= floor, {k: round(v, 3) for k, v in corr.items() if v < floor}

    # d: privacy noise on the exported platform counts; the rest of the panel is a's
    a, d = worlds["a"][1].panel, worlds["d"][1].panel
    assert (a.orders == d.orders).all()
    assert not (a.platform_conv_social == d.platform_conv_social).all()
    # e: response outside the models' form changes sales
    assert not (a.sales == worlds["e"][1].panel.sales).all()


def test_unknown_config_keys_raise(tmp_path):
    """A scenario key nobody reads would silently change nothing."""
    raw = yaml.safe_load(CONFIG.read_text(encoding="utf-8"))
    raw["scenarios"]["typo"] = {"media": {"plann": "sales_forecast"}}
    path = tmp_path / "world.yaml"
    path.write_text(yaml.safe_dump(raw), encoding="utf-8")
    with pytest.raises(ValueError, match="plann"):
        load_config(path, "typo")
    raw["scenarios"]["typo"] = {"media": {"plan": "gut_feeling"}}
    path.write_text(yaml.safe_dump(raw), encoding="utf-8")
    with pytest.raises(ValueError, match="gut_feeling"):
        load_config(path, "typo")


def test_journeys_aggregate_to_panel(jworld):
    """Spec 3.3: Q4 2024 journey sales scaled by population / sample
    match the panel sales of each UF-week within Monte Carlo error: at least 98%
    of the full weeks inside the journey window within 3 standard errors, all
    within 5. The error adds the journey sample's and the panel's own Poisson
    noise, from the noiseless expected orders."""
    t = jworld.journeys
    sizes = sample_sizes(load_ufs().set_index("uf")["pop"].loc[CFG["ufs"]], JOURNEY_PEOPLE)
    assert json.loads(t.schema.metadata[b"mixsim.sample_per_uf"]) == sizes.to_dict()
    assert int(sizes.sum()) == JOURNEY_PEOPLE

    buys = t.filter(pc.equal(t["event"], "purchase")).select(["uf", "ts", "value"]).to_pandas()
    buys["uf"] = buys.uf.astype(str)
    buys["week"] = buys.ts.dt.normalize() - pd.to_timedelta(buys.ts.dt.day_of_week, unit="D")
    j0, j1 = pd.Timestamp(CFG["journeys"]["start"]), pd.Timestamp(CFG["journeys"]["end"])
    assert buys.ts.min() >= j0 and buys.ts.max() < j1 + pd.Timedelta(days=1)
    weeks = [w for w in pd.date_range("2024-09-30", "2024-12-30", freq="7D") if w >= j0 and w + pd.Timedelta(days=6) <= j1]
    assert len(weeks) == 12

    jsales = buys.groupby(["uf", "week"]).value.sum()
    cells = jworld.panel[jworld.panel.week.isin(weeks)].set_index(["uf", "week"])
    eo = expected_orders(CFG, SEED).set_index(["uf", "week"]).orders.loc[cells.index]
    pop = load_ufs().set_index("uf")["pop"]
    scale = (pop / sizes).loc[cells.index.get_level_values("uf")].to_numpy()
    scaled = jsales.reindex(cells.index, fill_value=0.0).to_numpy() * scale
    aov = (cells.sales / cells.orders).to_numpy()
    cv2 = np.exp(CFG["journeys"]["order_value_sd"] ** 2) - 1
    overdispersion = 1 + 1 / CFG["market"]["in_market_per_base_order"]
    se = np.sqrt(eo.to_numpy() * aov**2 * (scale * (1 + cv2) * overdispersion + 1))
    z = (scaled - cells.sales.to_numpy()) / se
    assert np.mean(np.abs(z) <= 3) >= 0.98, np.sort(np.abs(z))[-10:]
    assert np.abs(z).max() <= 5, np.sort(np.abs(z))[-10:]
    # and the totals agree within 3 standard errors of the total
    assert abs(scaled.sum() - cells.sales.sum()) <= 3 * np.sqrt((se**2).sum())


@pytest.mark.parametrize("scenario", ["a", "e"])
def test_journeys_match_the_panel_by_channel(scenario):
    """Five UFs, 60,000 people, the 12 full weeks of the journey window: impressions and clicks of
    each channel, visits, affiliate purchases and all purchases, scaled by population over sample,
    match the panel within 4 standard errors (people's own spread in the sample plus the panel's
    Poisson noise). Scenario e has the reach threshold and the tv x brand search synergy."""
    cfg = load_config(CONFIG, scenario)
    cfg["ufs"] = ["SP", "RJ", "BA", "AC", "RS"]
    people = 60_000
    w = simulate(cfg, SEED, Interventions(journeys=True, journey_people=people))
    weeks = pd.date_range("2024-10-07", "2024-12-23", freq="7D")
    p = w.panel[w.panel.week.isin(weeks)]
    t = w.journeys
    t = t.filter(pc.and_(pc.greater_equal(t["ts"], weeks[0]), pc.less(t["ts"], weeks[-1] + pd.Timedelta(days=7))))
    d = t.group_by(["person_id", "uf", "event", "channel"]).aggregate([("value", "sum"), ("value", "count")]).to_pandas()
    d[["uf", "event", "channel"]] = d[["uf", "event", "channel"]].astype(str)
    pop = load_ufs().set_index("uf")["pop"].loc[cfg["ufs"]]
    n = sample_sizes(pop, people)

    def z(event: str, channel: str | None, value: str, truth: float) -> float:
        rows = (d.event == event) & (True if channel is None else d.channel == channel)
        x = d[rows].groupby(["uf", "person_id"])[value].sum()
        s, q = (v.groupby("uf").sum().reindex(n.index, fill_value=0.0) for v in (x, x**2))
        return float((s @ (pop / n) - truth) / np.sqrt((q - s**2 / n) @ (pop / n) ** 2 + truth))

    got = {}
    for c in CHANNELS:
        if f"impr_{c}" in p:
            got["impressions", c] = z("impression", c, "value_sum", p[f"impr_{c}"].sum())
        if f"clicks_{c}" in p:
            got["clicks", c] = z("click", c, "value_count", p[f"clicks_{c}"].sum())
    got["visits", "all"] = z("visit", None, "value_count", p.visits.sum())
    got["purchases", "affiliate"] = z("purchase", "affiliate", "value_count", p.platform_conv_affiliate.sum())
    got["purchases", "all"] = z("purchase", None, "value_count", p.orders.sum())
    assert len(got) == 14
    assert max(abs(v) for v in got.values()) <= 4, got


def _hill_max_rel_error(x: np.ndarray, y: np.ndarray) -> float:
    """Best least-squares Hill curve beta x^s / (x^s + h^s) through (x, y) from
    several starts; returns its largest relative error |fit - y| / y."""
    def resid(theta):
        log_beta, log_h, s = theta
        return (np.exp(log_beta) * x**s / (x**s + np.exp(log_h) ** s) - y) / y.max()

    best = None
    for h0 in (0.3, 1.0, 3.0, 10.0):
        for s0 in (0.6, 1.0, 2.0):
            r = least_squares(resid, [np.log(2 * y.max()), np.log(h0), s0],
                              bounds=([-np.inf, -6.0, 0.1], [np.inf, 10.0, 8.0]))
            if best is None or r.cost < best.cost:
                best = r
    log_beta, log_h, s = best.x
    fit = np.exp(log_beta) * x**s / (x**s + np.exp(log_h) ** s)
    return float(np.max(np.abs(fit - y) / y))


def _e3_hill_errors(channels: tuple[str, ...]) -> dict[str, float]:
    """Static E3 curve of each channel (expected 2024 sales with its spend scaled
    from 0 to 2 in every week, common random numbers, minus the sales at 0) and
    the largest relative error of the best Hill curve through it. Recorded only:
    over spend scale the response is near Hill."""
    depth = promo_depth(simulate(CFG, SEED).panel)
    xs = np.array([0.0, 0.25, 0.5, 0.75, 1.0, 1.25, 1.5, 1.75, 2.0])
    out = {}
    for c in channels:
        sales = []
        for x in xs:
            s = expected_sales(CFG, SEED, Interventions(spend_scale={c: float(x)}), depth)
            sales.append(s.sales[s.week.dt.year == 2024].sum())
        y = np.asarray(sales) - sales[0]
        assert (np.diff(y) > 0).all(), c
        out[c] = _hill_max_rel_error(xs[1:], y[1:])
    return out


OFF_FORM_UFS = ["SP", "MG", "BA", "RS", "PA"]
UNITS = {"tv": "grp_tv", "video": "impr_video", "social": "impr_social"}
IN_FORM_KERNELS = {
    "tv": {"type": "exponential", "tau_weeks": 2.0, "max_lag": 13},
    "video": {"type": "exponential", "tau_weeks": 1.0, "max_lag": 8},
    "social": {"type": "exponential", "tau_weeks": 0.7, "max_lag": 4},
}


def _adstock_hill_misfit(x: np.ndarray, y: np.ndarray, burn: int = 13) -> float:
    """Relative RMSE (RMSE / mean of y) of the best least-squares fit
    y ~ beta x Hill(geometric adstock of x; decay, half-saturation, slope),
    as in the pilot's off-form test."""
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


def _in_form(cfg: dict) -> dict:
    """The in-form control: exponential kernels (geometric adstock), no tv
    spillover, no brand memory; the per-person saturation is unchanged."""
    control = copy.deepcopy(cfg)
    for c, kernel in IN_FORM_KERNELS.items():
        control["channel_params"][c]["kernel"] = kernel
    control["channel_params"]["tv"]["spillover"] = 0.0
    control["brand_memory"]["driven_by"] = {}
    return control


def _off_form_misfits(panel: pd.DataFrame, cfg: dict) -> dict[str, float]:
    """Mean adstock + Hill misfit over five UFs of each channel's noiseless
    weekly contribution (expected orders minus the same with the channel off
    in every week), fitted on its own bought units."""
    ufs = list(panel.uf.unique())
    rows = [ufs.index(u) for u in OFF_FORM_UFS]
    shape = (len(ufs), -1)
    on = expected_orders(cfg, SEED).orders.to_numpy().reshape(shape)
    out = {}
    for c, units in UNITS.items():
        off = expected_orders(cfg, SEED, Interventions(channel_off={c: ALL_WEEKS})).orders.to_numpy().reshape(shape)
        x = panel[units].to_numpy(float).reshape(shape)
        out[c] = float(np.mean([_adstock_hill_misfit(x[r], (on - off)[r]) for r in rows]))
    return out


def test_aggregate_shape_not_hill(world):
    """Spec 3.4: the departures from geometric adstock
    + Hill are in time (gamma kernels, tv spillover, brand memory), not in the
    shape over spend scale. On the full world, adstock + Hill fitted to the
    noiseless weekly contribution of tv, video and social misfits at least 5
    times as much as an in-form control (same channel, exponential kernel, no
    spillover, no memory). The static E3 Hill error is printed, not asserted."""
    true = _off_form_misfits(world.panel, CFG)
    control = _off_form_misfits(world.panel, _in_form(CFG))
    e3 = _e3_hill_errors(("tv", "video"))
    print("\noff-form misfit (relative RMSE, mean of 5 UFs), world / in-form control:")
    for c in UNITS:
        print(f"  {c}: {true[c]:.4f} / {control[c]:.4f} = {true[c] / control[c]:.1f}x")
    print("static E3 Hill error (max relative):", {c: round(v, 4) for c, v in e3.items()})
    for c in UNITS:
        assert true[c] >= 5 * control[c], (c, true[c], control[c])


def test_spillover_lifts_neighbors():
    """TV switched off in one UF lowers its neighbours' sales through the 0.15
    spillover; with spillover set to 0 the neighbours do not move at all."""
    uf, window = "GO", ("2024-03-04", "2024-06-24")
    neighbors = load_ufs().set_index("uf").neighbors[uf]
    off = Interventions(geo_tests=[GeoTest("tv_off_GO", "tv", [uf], *window, 0.0)])
    on_eo, off_eo = expected_orders(CFG, SEED), expected_orders(CFG, SEED, off)
    rows = on_eo.uf.isin(neighbors) & on_eo.week.between(*window)
    assert (off_eo.orders[rows] <= on_eo.orders[rows] + 1e-9).all()
    assert off_eo.orders[rows].sum() < on_eo.orders[rows].sum() * (1 - 1e-4)
    on_p, off_p = simulate(CFG, SEED).panel, simulate(CFG, SEED, off).panel
    assert off_p.sales[rows].sum() < on_p.sales[rows].sum()

    flat = load_config(CONFIG, "a")
    flat["channel_params"]["tv"]["spillover"] = 0.0
    flat_on, flat_off = expected_orders(flat, SEED), expected_orders(flat, SEED, off)
    np.testing.assert_array_equal(flat_off.orders[rows], flat_on.orders[rows])


def test_signal_loss_schedule(jworld):
    """The untracked share rises linearly by week from 0.25 (first
    week of 2022) to 0.55 (last week of 2024) and is flat in 2025; it is higher
    for tv, video and social than for search. The journeys follow it."""
    weeks = pd.date_range(*ALL_WEEKS, freq="7D")
    u = untracked_share(weeks, CFG["tracking"]["untracked"])
    last_2024 = weeks.get_loc(pd.Timestamp("2024-12-30"))
    assert u[0] == pytest.approx(0.25, abs=0.02)
    assert u[last_2024] == pytest.approx(0.55, abs=0.02)
    step = np.diff(u[: last_2024 + 1])
    assert step.min() > 0 and np.allclose(step, step[0])
    assert np.allclose(u[weeks.year == 2025], u[last_2024])
    search = channel_untracked(weeks, CFG, "search_brand")
    for top in ("tv", "video", "social"):
        assert (channel_untracked(weeks, CFG, top) > search).all(), top
    assert (channel_untracked(weeks, CFG, "search_generic") <= search + 1e-12).all()

    t = jworld.journeys
    for channel, event in (("tv", "impression"), ("search_brand", "click")):
        rows = t.filter(pc.and_(pc.equal(t["channel"], channel), pc.equal(t["event"], event)))
        rows = rows.select(["ts", "tracked"]).to_pandas()
        week = rows.ts.dt.normalize() - pd.to_timedelta(rows.ts.dt.day_of_week, unit="D")
        expected = pd.Series(channel_untracked(weeks, CFG, channel), index=weeks).loc[week].mean()
        assert (~rows.tracked).mean() == pytest.approx(expected, abs=0.02), channel


def test_affiliate_spend_follows_sales(world):
    """Spec 3.2: affiliate spend is commission x attributed sales, so it
    follows sales by construction (UF means removed, fit window)."""
    p = _fit(world.panel)
    assert _within_corr(p, "spend_affiliate", "sales") > 0.9


def _reaction_coefficient(w) -> float:
    """Two-way fixed effects (UF, week) slope of log planned spend on last
    week's hidden competitor promotion intensity, fit window."""
    d = w.panel.merge(w.hidden, on=["uf", "week"], validate="1:1")
    d["y"] = np.log(d[[f"spend_{c}" for c in PLANNED]].sum(axis=1))
    d["x"] = d.groupby("uf").competitor_promo.shift(1).fillna(0.0)
    d = _fit(d)
    for v in ("y", "x"):
        d[v] = d[v] - d.groupby("uf")[v].transform("mean") - d.groupby("week")[v].transform("mean") + d[v].mean()
    return float((d.x * d.y).sum() / (d.x**2).sum())


def test_competitor_hidden_and_reacted(world):
    """Spec 3.5: the competitor's promotion is hidden (not in the observed
    panel) and the media team raises planned spend in the weeks after it; the
    same world without the reaction shows no such rise beyond flighting noise."""
    obs = world.observed()
    assert not [c for c in obs.panel.columns if "compet" in c]
    assert "competitor_promo" in world.hidden.columns and world.hidden.competitor_promo.gt(0).mean() > 0.03
    reacted = _reaction_coefficient(world)
    calm = load_config(CONFIG, "a")
    calm["media"]["competitor_reaction"] = 0.0
    still = _reaction_coefficient(simulate(calm, SEED))
    # same flighting draws (common random numbers): the difference is the reaction
    assert reacted > 0.15 and reacted - still > 0.15
    assert abs(still) < 0.1


def test_rs_june_2024_spend_rise(world):
    """Spec 3.5: after the floods the team raises RS spend in June 2024."""
    p = world.panel.assign(planned=world.panel[[f"spend_{c}" for c in PLANNED]].sum(axis=1))
    june = p.week.between("2024-06-03", "2024-06-24")
    may = p.week.between("2024-05-06", "2024-05-27")
    ratio = p[june].groupby("uf").planned.sum() / p[may].groupby("uf").planned.sum()
    assert ratio["RS"] > 1.3 * ratio.drop("RS").median()


def test_ghost_holdout_share(jworld):
    """Ghost ads (Johnson et al. 2017): 10% of the people eligible for
    retargeting in the holdout weeks are logged as `ghost` and never served."""
    t = jworld.journeys
    rt = t.filter(pc.equal(t["channel"], "retarget")).select(["person_id", "event"]).to_pandas()
    shown = set(rt.person_id[rt.event == "impression"])
    ghost = set(rt.person_id[rt.event == "ghost"])
    assert len(shown) > 5000
    assert not shown & ghost
    assert len(ghost) / len(shown | ghost) == pytest.approx(0.10, abs=0.01)
    clicked = set(rt.person_id[rt.event == "click"])
    assert not clicked & ghost


def test_campaign_names_do_not_encode_channel(world):
    """Campaign names are messy UTM-style strings; the true channel is hidden and
    no simple rule on the channel id recovers it."""
    camp = world.campaigns
    assert list(camp.columns) == ["campaign_id", "name", "channel_true"]
    assert set(camp.channel_true) == set(CHANNELS)
    assert camp.campaign_id.is_unique and camp.name.nunique() > 0.95 * len(camp)
    by_id = camp.apply(lambda r: r.channel_true in r["name"].lower(), axis=1)
    assert by_id.mean() < 0.3
    assert "channel_true" not in world.observed().campaigns.columns


def test_no_hint_token_rule_recovers_the_channel():
    """The same names, read by their hint tokens: neither the best single token (its campaigns to
    their most common channel, the rest to the most common channel of all) nor all the tokens
    together, each given its best channel with the labels in hand, comes near the true channels."""
    camp = make_campaigns(CHANNELS, range(2022, 2026), stream(SEED, "campaigns"))
    low = camp.name.str.lower()
    has = {h: low.str.contains(rf"(?<![a-z0-9]){h}(?![a-z0-9])") for h in HINTS}
    has = {h: m for h, m in has.items() if m.any()}
    assert len(has) > 10

    def top(rows) -> tuple[str, int]:
        n = camp.channel_true[rows].value_counts()
        return n.index[0], int(n.iloc[0])

    single = {h: (top(m)[1] + top(~m)[1]) / len(camp) for h, m in has.items()}
    assert max(single.values()) < 0.3, single
    guess = pd.Series(top(slice(None))[0], index=camp.index)
    for h, m in has.items():
        guess[m] = top(m)[0]
    assert (guess == camp.channel_true).mean() < 0.4


def test_observed_allowlist_and_oracle_journeys(jworld, tmp_path):
    """Hidden state never reaches an estimator: observed() keeps an allowlist of
    panel columns and only the tracked journey rows; write() adds the oracle
    journeys_full.parquet (every row), labelled as such."""
    obs = jworld.observed()
    expected_cols = {"uf", "week", "brand_queries", "visits", "orders", "sales", "promo_depth", "grp_tv"}
    expected_cols |= {f"spend_{c}" for c in CHANNELS}
    expected_cols |= {f"impr_{c}" for c in ["video", "social", "retarget", "search_generic", "search_brand"]}
    expected_cols |= {f"clicks_{c}" for c in CHANNELS if c != "tv"}
    expected_cols |= {f"platform_conv_{c}" for c in CHANNELS if c != "tv"}
    assert set(obs.panel.columns) == expected_cols
    assert obs.hidden is None
    assert obs.journeys.column_names == ["person_id", "uf", "ts", "event", "channel", "value", "tracked"]
    assert pc.all(obs.journeys["tracked"]).as_py()
    full = jworld.journeys
    assert not pc.all(full["tracked"]).as_py()
    assert set(full.column("event").unique().to_pylist()) == {"impression", "click", "visit", "purchase", "ghost"}

    jworld.write(tmp_path)
    names = sorted(f.name for f in tmp_path.iterdir())
    assert names == ["campaigns.parquet", "journeys.parquet", "journeys_full.parquet", "panel.parquet"]
    oracle = pq.read_schema(tmp_path / "journeys_full.parquet").metadata[b"mixsim.view"].decode()
    assert oracle.startswith("oracle")
    observed = pq.read_schema(tmp_path / "journeys.parquet").metadata[b"mixsim.view"].decode()
    assert observed.startswith("observed")
    assert pq.read_metadata(tmp_path / "journeys_full.parquet").num_rows == full.num_rows
    assert pq.read_metadata(tmp_path / "journeys.parquet").num_rows == obs.journeys.num_rows


@pytest.mark.slow
def test_full_world_runtime():
    """Seconds for one full world (panel only) and with Monte Carlo sized
    journeys (200,000 people); printed for the runtime notes (pytest -s shows it)."""
    t0 = time.perf_counter()
    simulate(CFG, SEED)
    panel_s = time.perf_counter() - t0
    t0 = time.perf_counter()
    simulate(CFG, SEED, Interventions(journeys=True, journey_people=200_000))
    journeys_s = time.perf_counter() - t0
    print(f"\nfull world: panel {panel_s:.2f} s; with 200,000-person journeys {journeys_s:.2f} s")
    assert panel_s < 30 and journeys_s < 300
