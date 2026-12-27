"""Raw exports with field defects (spec 6.1), dbt marts on DuckDB that fix
them, reconciliation (6.2) and portable SQL.

One small world (5 UFs, 2022) is exported, built twice into one DuckDB file
(the careful arm in the schemas staging, intermediate and marts; the careless
arm, which skips dedup, the unit fix and the timezone fix, in the same names
prefixed `careless_`) and every test reads that file.

Recovery of a defect (rate 0.05): the share of the injected defect rows, as the
defect log lists them, that the build puts back to the clean value of the
reference copy written by `careful_truth=True` (to `_oracle/`, beside the raw dir). For tracking breaks the platform
conversions cannot be restored, so the share is of the broken UF-weeks the mart
flags (and sets to NULL). A bot click row counts as restored when it is flagged
and its cleaned clicks are within max(30%, 5 clicks) of the clean value.
"""
from __future__ import annotations

import json
import os
import shutil
import sys
from pathlib import Path

import duckdb
import jinja2
import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq
import pytest
import sqlglot
import yaml
from sqlglot.errors import ErrorLevel

from mixraw.raw import RATE, SOURCES, _add_bot_clicks, _hold_back_conversions, normalize_name, write_raw
from mixsim.anchors import ROOT
from mixsim.world import load_config, simulate

sys.path.insert(0, str(ROOT))
from scripts.build_marts import build  # noqa: E402

SEED = 11
HIDDEN = ["base_demand", "competitor_promo", "brand_memory", "channel_true", "true_channel",
          "consent", "intensity", "audience", "untracked", "response", "kernel"]
TOL = 0.005


def small_world():
    cfg = load_config(ROOT / "configs" / "world.yaml", "a")
    cfg["ufs"] = ["SP", "RJ", "BA", "AC", "RS"]
    cfg["end"] = "2022-12-26"
    return simulate(cfg, 7)


def tiny_journeys(path: Path) -> None:
    """Observed (tracked only) and oracle (all rows) journey files of a few people."""
    n = 40
    ts = pd.to_datetime("2024-10-01") + pd.to_timedelta(np.arange(n) * 3600, unit="s")
    full = pd.DataFrame({
        "person_id": np.arange(n, dtype="int32") // 4,
        "uf": pd.Categorical(["SP", "RJ"] * (n // 2)),
        "ts": ts,
        "event": pd.Categorical(["visit", "purchase"] * (n // 2)),
        "channel": pd.Categorical(["social", "direct"] * (n // 2)),
        "value": np.arange(n, dtype=float),
        "tracked": [i % 3 != 0 for i in range(n)],
    })
    pq.write_table(pa.Table.from_pandas(full, preserve_index=False), path / "journeys_full.parquet")
    pq.write_table(pa.Table.from_pandas(full[full.tracked], preserve_index=False), path / "journeys.parquet")


@pytest.fixture(scope="module")
def built(tmp_path_factory):
    base = tmp_path_factory.mktemp("raw_etl")
    world = small_world()
    raw = base / "raw"
    log = write_raw(world, raw, SEED, careful_truth=True)
    wdir = base / "world"
    wdir.mkdir()
    tiny_journeys(wdir)
    design = base / "design.yaml"
    design.write_text(yaml.safe_dump({"tests": [{
        "test_id": "TX", "channel": "social", "scale": 0.0, "start": "2022-03-07", "end": "2022-04-04",
        "ufs": ["SP"], "controls": ["RJ", "BA"], "exclude": ["RS"], "buffer": ["AC"]}]}))
    db = base / "m.duckdb"
    mapping = base / "_oracle" / "oracle_channel_mapping.csv"      # the oracle arm of the classification
    kw = dict(raw=raw, duckdb=db, world_dir=wdir, design=design, mapping=mapping, mapping_arm="oracle")
    out = {"careful": build(**kw, target_path=base / "t1"), "careless": build(**kw, careless=True, target_path=base / "t2")}
    return {"world": world, "raw": raw, "log": log, "db": db, "base": base, "wdir": wdir, "design": design,
            "kw": kw, "out": out}


def q(b, sql: str) -> pd.DataFrame:
    con = duckdb.connect(str(b["db"]), read_only=True)
    try:
        return con.execute(sql).df()
    finally:
        con.close()


def clean(b, name: str) -> pd.DataFrame:
    return pd.read_parquet(b["raw"].parent / "_oracle" / f"oracle_clean_{name}.parquet")


def _prefix(arm: str) -> str:
    return "careless_" if arm == "careless" else ""


def media(b, arm: str) -> pd.DataFrame:
    """Rows of int_media_daily summed by key (a pipeline that keeps duplicates
    shows them as a larger sum)."""
    df = q(b, f"select * from {_prefix(arm)}intermediate.int_media_daily")
    df["date"] = pd.to_datetime(df["date"])
    return df.groupby(["channel", "date", "uf", "campaign_id"], as_index=False).agg(
        spend_mart=("spend", "sum"), clicks_mart=("clicks", "sum"), conv_mart=("conversions", "sum"),
        bot_mart=("bot_flag", "max"), name_mart=("campaign_name_clean", "first"))


def erp(b, arm: str) -> pd.DataFrame:
    df = q(b, f"select * from {_prefix(arm)}intermediate.int_erp_daily")
    df["date"] = pd.to_datetime(df["date"])
    return df.rename(columns={"orders": "orders_mart", "sales": "sales_mart"})[["uf", "date", "orders_mart", "sales_mart"]]


def _cells(log: pd.DataFrame, defect: str) -> pd.DataFrame:
    d = log[log.defect == defect].copy()
    d["date"] = pd.to_datetime(d["date"])
    return d


KEY = ["channel", "date", "uf", "campaign_id"]


def _join_media(b, arm: str, defect: str) -> pd.DataFrame:
    """The injected rows of a defect with their clean values and what the build holds."""
    d = _cells(b["log"], defect)
    d = d[d.source.isin(["search", "social", "display", "affiliate"])][KEY]
    c = clean(b, "media_daily").drop(columns="source")
    c["date"] = pd.to_datetime(c["date"])
    return d.merge(c, on=KEY).merge(media(b, arm), on=KEY)


def _erp_join(b, arm: str, defect: str) -> pd.DataFrame:
    c = clean(b, "erp_daily").assign(date=lambda x: pd.to_datetime(x["date"]))
    d = _cells(b["log"], defect)
    d = d[d.source == "erp_sales"][["uf", "date"]]
    return d.merge(c, on=["uf", "date"]).merge(erp(b, arm), on=["uf", "date"])


def _erp_ok(e: pd.DataFrame) -> list[bool]:
    return list((e.orders == e.orders_mart) & ((e.sales - e.sales_mart).abs() < TOL))


def _tv_join(b, arm: str, defect: str) -> pd.DataFrame:
    tv = _cells(b["log"], defect)
    tv = tv[tv.source == "tv_grp"][["uf", "date", "campaign_id"]]
    got = q(b, f"select uf, week as date, campaign_id, sum(spend) as spend_mart, any_value(campaign_name_clean) as name_mart "
               f"from {_prefix(arm)}intermediate.int_tv_weekly group by 1, 2, 3")
    got["date"] = pd.to_datetime(got["date"])
    c = clean(b, "tv_weekly").rename(columns={"week": "date"}).assign(date=lambda x: pd.to_datetime(x["date"]))
    return tv.merge(c, on=["uf", "date", "campaign_id"]).merge(got, on=["uf", "date", "campaign_id"])


def recovery(b, arm: str) -> dict[str, float]:
    """Share of the injected rows of each defect that the build restored (see the module docstring)."""
    names = _clean_names(b)
    out = {}
    m, tv = _join_media(b, arm, "duplicate_spend"), _tv_join(b, arm, "duplicate_spend")
    out["duplicate_spend"] = _share(list((m.spend_mart - m.spend).abs() < TOL) + list((tv.spend_mart - tv.spend).abs() < TOL))
    m = _join_media(b, arm, "cents_vs_reais")
    out["cents_vs_reais"] = _share(list((m.spend_mart - m.spend).abs() < TOL))
    out["utc_shift"] = _share(_erp_ok(_erp_join(b, arm, "utc_shift")))
    m = _join_media(b, arm, "bot_clicks")
    out["bot_clicks"] = _share(list(m.bot_mart & ((m.clicks_mart - m.clicks).abs() <= np.maximum(0.3 * m.clicks, 5))))
    m, tv = _join_media(b, arm, "messy_names"), _tv_join(b, arm, "messy_names")
    out["messy_names"] = _share(list(m.name_mart == m.campaign_id.map(names)) + list(tv.name_mart == tv.campaign_id.map(names)))
    m = _join_media(b, arm, "late_restatement")
    out["late_restatement"] = _share(list(m.conv_mart == m.conversions) + _erp_ok(_erp_join(b, arm, "late_restatement")))
    t = _cells(b["log"], "tracking_break")
    flags = q(b, f"select uf, week, tracking_flag from {_prefix(arm)}marts.mmm_geo_week")
    flags["week"] = pd.to_datetime(flags["week"])
    hit = t.merge(flags, left_on=["uf", "date"], right_on=["uf", "week"], how="left")
    out["tracking_break"] = _share(list(hit.tracking_flag.fillna(False).astype(bool)))
    return out


def _share(oks) -> float:
    return float(np.mean(oks)) if len(oks) else float("nan")


def _clean_names(b) -> dict[str, str]:
    c = b["world"].campaigns
    return {r.campaign_id: normalize_name(r.name) for r in c.itertuples()}


# ---------------------------------------------------------------- the raw layer

def test_raw_exports_are_the_seven_generic_sources(built):
    raw = built["raw"]
    assert set(SOURCES) == {"search", "social", "display", "tv_grp", "affiliate", "erp_sales", "web_analytics"}
    for s in SOURCES:
        assert (raw / s / "batch_0000.csv").exists()
    text = " ".join(p.name for p in raw.rglob("*"))
    for brand in ("google", "meta", "facebook", "tiktok", "globo", "criteo", "amazon", "magalu"):
        assert brand not in text.lower()
    assert set(built["log"].defect) == {
        "duplicate_spend", "cents_vs_reais", "utc_shift", "tracking_break", "bot_clicks", "messy_names",
        "late_restatement", "invoice_clean"}


def test_clean_reference_sums_to_the_world_panel_exactly(built):
    """Before defects, each week split into days (and hours) adds back to the world."""
    p = built["world"].observed().panel.copy()
    p["week"] = pd.to_datetime(p["week"])
    m = clean(built, "media_daily")
    m["week"] = pd.to_datetime(m["date"]) - pd.to_timedelta(pd.to_datetime(m["date"]).dt.day_of_week, unit="D")
    for ch in ["video", "social", "retarget", "search_generic", "search_brand", "affiliate"]:
        got = m[m.channel == ch].groupby(["uf", "week"]).agg(
            s=("spend", "sum"), i=("impressions", "sum"), c=("clicks", "sum"), v=("conversions", "sum")).reset_index()
        j = p[["uf", "week", f"spend_{ch}", f"clicks_{ch}", f"platform_conv_{ch}"]].merge(got, on=["uf", "week"], how="left").fillna(0)
        assert np.abs(j[f"spend_{ch}"] - j.s).max() < TOL
        assert (j[f"clicks_{ch}"] == j.c).all()
        assert (j[f"platform_conv_{ch}"] == j.v).all()
        if f"impr_{ch}" in p:
            jj = p[["uf", "week", f"impr_{ch}"]].merge(got, on=["uf", "week"], how="left").fillna(0)
            assert (jj[f"impr_{ch}"] == jj.i).all()
    tv = clean(built, "tv_weekly").assign(week=lambda x: pd.to_datetime(x["week"]))
    j = p[["uf", "week", "spend_tv", "grp_tv"]].merge(tv.drop(columns="campaign_id"), on=["uf", "week"], how="left").fillna(0)
    assert np.abs(j.spend_tv - j.spend).max() < TOL and np.abs(j.grp_tv - j.grp).max() < 1e-6
    e = clean(built, "erp_daily")
    e["week"] = pd.to_datetime(e["date"]) - pd.to_timedelta(pd.to_datetime(e["date"]).dt.day_of_week, unit="D")
    g = e.groupby(["uf", "week"]).agg(o=("orders", "sum"), s=("sales", "sum")).reset_index()
    j = p[["uf", "week", "orders", "sales"]].merge(g, on=["uf", "week"])
    assert (j.orders == j.o).all() and np.abs(j.sales - j.s).max() < TOL
    assert len(j) == len(p)


def test_defects_are_injected_at_the_rate(built):
    log = built["log"]
    m = clean(built, "media_daily")
    n = {s: (m.source == s).sum() for s in ["search", "social", "display", "affiliate"]}
    for defect, source, base in [("bot_clicks", "search", n["search"]), ("messy_names", "social", n["social"]),
                                 ("duplicate_spend", "display", n["display"])]:
        got = ((log.defect == defect) & (log.source == source)).sum()
        assert 0.6 * RATE * base < got < 1.5 * RATE * base, (defect, got, RATE * base)


def test_write_raw_is_deterministic_and_keeps_hidden_state_out(built, tmp_path):
    a = write_raw(built["world"], tmp_path / "again", SEED)
    pd.testing.assert_frame_equal(a.reset_index(drop=True), built["log"].reset_index(drop=True))
    for s in SOURCES:
        assert (tmp_path / "again" / s / "batch_0000.csv").read_bytes() == (built["raw"] / s / "batch_0000.csv").read_bytes()
    assert not (tmp_path / "_oracle").exists() and not (tmp_path / "again" / "_truth").exists()
    cols = " ".join(pd.read_csv(p, nrows=1).columns.str.cat(sep=" ") for p in built["raw"].glob("*/batch_0000.csv"))
    for h in ("base_demand", "competitor", "brand_memory", "channel_true"):
        assert h not in cols


def test_defect_helpers_touch_only_their_own_rows():
    """The bot spike never lands on an affiliate row or a row without clicks; the first batch of a
    late row is lower than the true count, and rows with a broken tracking are never held back."""
    n = 4000
    m = pd.DataFrame({"source": np.resize(["search", "social", "display", "affiliate"], n),
                      "clicks": np.resize([0, 10, 25, 40, 60], n), "conv_x": np.resize([0, 2, 3, 9, 20, 7, 5], n),
                      "is_broken": np.arange(n) % 11 == 0})
    hit = _add_bot_clicks(m, SEED, RATE)
    assert hit.any() and not (hit & ((m.source == "affiliate") | (m.clicks == 0))).any()
    assert (m.clicks_x[hit] > 5 * m.clicks[hit]).all() and (m.clicks_x[~hit] == m.clicks[~hit]).all()
    late = _hold_back_conversions(m, SEED, RATE)
    assert late.any() and not (late & (m.is_broken | (m.conv_x < 3))).any()
    assert (m.conv_0[late] < m.conv_x[late]).all() and (m.conv_0[~late] == m.conv_x[~late]).all()
    assert not _add_bot_clicks(m, SEED, 0.0).any() and not _hold_back_conversions(m, SEED, 0.0).any()


# ---------------------------------------------------------------- one test per defect

def test_fixes_duplicate_spend(built):
    r = recovery(built, "careful")["duplicate_spend"]
    assert r >= 0.95, r


def test_fixes_cents_vs_reais(built):
    r = recovery(built, "careful")["cents_vs_reais"]
    assert r >= 0.95, r


def test_fixes_utc_day_shift(built):
    r = recovery(built, "careful")["utc_shift"]
    assert r >= 0.95, r


def test_fixes_bot_clicks(built):
    r = recovery(built, "careful")["bot_clicks"]
    assert r >= 0.95, r


def test_fixes_messy_names(built):
    r = recovery(built, "careful")["messy_names"]
    assert r >= 0.95, r


def test_fixes_late_data(built):
    r = recovery(built, "careful")["late_restatement"]
    assert r >= 0.95, r


def test_reconcile_platform_vs_erp_flags_broken_tracking(built):
    r = recovery(built, "careful")["tracking_break"]
    assert r >= 0.95, r
    flags = q(built, "select uf, week, tracking_flag from marts.mmm_geo_week")
    flags["week"] = pd.to_datetime(flags["week"])
    broken = {(x.uf, x.date) for x in _cells(built["log"], "tracking_break").itertuples()}
    flagged = {(x.uf, x.week) for x in flags[flags.tracking_flag.fillna(False).astype(bool)].itertuples()}
    assert len(broken) == 6                                  # 2 UFs x 3 weeks
    assert broken <= flagged
    # the first week of the world has no carry-in, so its platform conversions are low in the world
    # itself and the check flags it; nothing else is flagged, and each such week is low in the world too
    first = pd.Timestamp("2022-01-03")
    assert {w for _, w in flagged - broken} <= {first}
    recon = q(built, "select uf, week, ratio, ratio_ref from intermediate.int_recon_platform_erp")
    recon = recon[pd.to_datetime(recon.week) == first].set_index("uf")
    world0 = built["world"].observed().panel
    world0 = world0[world0.week == first].set_index("uf")
    true_ratio = world0.filter(like="platform_conv_").sum(axis=1) / world0.orders
    for uf, _ in flagged - broken:
        assert true_ratio[uf] < 0.5 * recon.ratio_ref[uf], uf
    mart = q(built, "select * from marts.mmm_geo_week where tracking_flag")
    per_channel = mart[[c for c in mart if c.startswith("platform_conv_") and c != "platform_conv_total"]]
    assert per_channel.isna().all().all()                    # not imputed, not left wrong
    assert mart.platform_conv_total.notna().all()            # the total as exported stays, for reconciliation
    p = built["world"].observed().panel[["uf", "week", "orders"]].rename(columns={"orders": "o"})
    got = q(built, "select uf, week, orders from marts.mmm_geo_week")
    got["week"] = pd.to_datetime(got["week"])
    j = got.merge(p, on=["uf", "week"])
    assert len(j) == len(got) and (j.orders == j.o).all()   # the ERP did not move


def test_careless_arm_misses_the_defects(built):
    careful, careless = recovery(built, "careful"), recovery(built, "careless")
    table = pd.DataFrame({"careful": careful, "careless": careless})
    print("\nrecovery by defect (share of injected rows restored)\n" + table.round(3).to_string())
    for k in ("duplicate_spend", "cents_vs_reais", "utc_shift"):
        assert careless[k] < 0.5 and careful[k] >= 0.95, k
    for k in ("messy_names", "tracking_break"):
        assert careless[k] >= 0.95                           # those fixes are not part of the careless switch
    assert careless["bot_clicks"] >= 0.8                     # flagged all the same; duplicates inflate some sums
    # the careless mart is wrong where the careful mart equals the world
    p = built["world"].observed().panel
    careful_sp = q(built, "select sum(spend_affiliate) s from marts.mmm_geo_week").s[0]
    careless_sp = q(built, "select sum(spend_affiliate) s from careless_marts.mmm_geo_week").s[0]
    assert abs(careful_sp - p.spend_affiliate.sum()) < 1.0
    assert careless_sp > 50 * p.spend_affiliate.sum()        # centavos read as reais


def test_mart_equals_the_world_panel_after_the_fixes(built):
    p = built["world"].observed().panel.copy()
    p["week"] = pd.to_datetime(p["week"]).dt.date
    m = q(built, "select * from marts.mmm_geo_week")
    m["week"] = pd.to_datetime(m["week"]).dt.date
    j = p.merge(m, on=["uf", "week"], suffixes=("_w", ""))
    assert len(j) == len(p) == len(m)
    ok = ~j.tracking_flag.astype(bool)
    for col in [c for c in p.columns if c not in ("uf", "week")]:
        if col.startswith("clicks_"):
            tol = np.maximum(0.3 * j[f"{col}_w"], 5)       # bot rows are re-estimated
            frac = ((j[col] - j[f"{col}_w"]).abs() <= tol)[ok].mean()
            assert frac >= 0.97, (col, frac)
        elif col.startswith("platform_conv_"):
            assert (j[col][ok] == j[f"{col}_w"][ok]).all(), col
        else:
            assert np.allclose(j[col].astype(float), j[f"{col}_w"].astype(float), atol=1e-4), col


def test_late_data_restatement_idempotent(built, tmp_path):
    """An incremental run that picks up the restated batch equals a full rebuild."""
    raw = tmp_path / "raw"
    (raw).mkdir()
    for s in (*SOURCES, "invoice"):
        (raw / s).mkdir()
        shutil.copy(built["raw"] / s / "batch_0000.csv", raw / s / "batch_0000.csv")
    kw = dict(built["kw"], raw=raw, duckdb=tmp_path / "inc.duckdb")
    build(**kw, incremental=True, target_path=tmp_path / "t")
    before = q({"db": kw["duckdb"]}, "select * from marts.mmm_geo_week order by uf, week")
    restated = [s for s in SOURCES if (built["raw"] / s / "batch_0001.csv").exists()]
    assert {"search", "erp_sales"} <= set(restated)
    for s in restated:
        shutil.copy(built["raw"] / s / "batch_0001.csv", raw / s / "batch_0001.csv")
    build(**kw, incremental=True, target_path=tmp_path / "t")                  # incremental
    after = q({"db": kw["duckdb"]}, "select * from marts.mmm_geo_week order by uf, week")
    full = q(built, "select * from marts.mmm_geo_week order by uf, week")
    pd.testing.assert_frame_equal(after, full)
    assert not before.equals(after)                          # the restatement did change weeks
    build(**kw, incremental=True, target_path=tmp_path / "t")                  # nothing new: nothing moves
    again = q({"db": kw["duckdb"]}, "select * from marts.mmm_geo_week order by uf, week")
    pd.testing.assert_frame_equal(again, full)
    rebuilt = build(**dict(kw, duckdb=tmp_path / "full.duckdb"), target_path=tmp_path / "t")   # default: full refresh
    assert rebuilt["ok"]
    pd.testing.assert_frame_equal(q({"db": tmp_path / "full.duckdb"}, "select * from marts.mmm_geo_week order by uf, week"), full)


# ---------------------------------------------------------------- classification seam

def _label_gain(df: pd.DataFrame, col: str) -> float:
    """How much better than always guessing the export's most common channel the values of `col`
    guess the true channel, over the rows (0 to 1)."""
    guess = df.groupby(col).true.agg(lambda t: t.value_counts().iloc[0]).sum() / len(df)
    return float(guess - df.true.value_counts().iloc[0] / len(df))


def test_no_export_column_reproduces_the_true_channel(built):
    """Value level, in the exports that hold more than one channel: no column with few values, constant
    or not within a campaign, tells the channels apart. A planted label, exact or present in 80% of
    the rows, is caught, so the check has power."""
    labels = dict(zip(built["world"].campaigns.campaign_id, built["world"].campaigns.channel_true))
    checked = set()
    for src in SOURCES:
        df = pd.concat([pd.read_csv(f, dtype=str) for f in sorted((built["raw"] / src).glob("batch_*.csv"))])
        if "campaign_id" not in df:
            continue
        df["true"] = df.campaign_id.map(labels)
        assert df.true.notna().all()
        if df.true.nunique() == 1:
            continue                                          # the export itself says the channel
        for col in df.columns.difference(["campaign_id", "campaign_name", "true"]):
            if df[col].nunique() <= 30:
                assert _label_gain(df, col) < 0.05, (src, col)
                checked.add((src, col))
        noisy = df.true.where(np.random.default_rng(0).random(len(df)) < 0.8, "other")
        assert _label_gain(df.assign(planted=df.true), "planted") > 0.05
        assert _label_gain(df.assign(planted=noisy), "planted") > 0.05
    assert checked >= {(s, c) for s in ("search", "display") for c in ("state", "loaded_at")}
    for h in ("campaign_type", "ad_format"):
        assert not any(h in pd.read_csv(f, nrows=1).columns for f in built["raw"].glob("*/batch_0000.csv"))
    assert not any((built["raw"]).rglob("*oracle*")) and not (built["raw"] / "_truth").exists()


def test_a_different_mapping_changes_the_mart(built, tmp_path):
    """The channel of a search or display campaign comes from the mapping file alone."""
    m = pd.read_csv(built["kw"]["mapping"])
    gen = m[m.channel == "search_generic"].campaign_id.iloc[0]
    brand = m[m.channel == "search_brand"].campaign_id.iloc[0]
    swapped = m.copy()
    swapped.loc[swapped.campaign_id == gen, "channel"] = "search_brand"
    swapped.loc[swapped.campaign_id == brand, "channel"] = "search_generic"
    path = tmp_path / "swapped.csv"
    swapped.to_csv(path, index=False)
    db = tmp_path / "s.duckdb"
    build(**dict(built["kw"], duckdb=db, mapping=path, mapping_arm="swapped"), target_path=tmp_path / "t")
    a = q(built, "select uf, week, spend_search_generic g, spend_search_brand b from marts.mmm_geo_week order by 1, 2")
    b = q({"db": db}, "select uf, week, spend_search_generic g, spend_search_brand b from marts.mmm_geo_week order by 1, 2")
    assert not np.allclose(a.g, b.g) and not np.allclose(a.b, b.b)
    assert np.allclose(a.g + a.b, b.g + b.b)                 # the same money, booked to the other channel
    # and the careful build with the oracle mapping is the world panel (test_mart_equals_the_world_panel_after_the_fixes)


def test_full_refresh_is_the_default_and_regenerated_raw_is_rebuilt(built, tmp_path):
    raw = tmp_path / "raw"
    world = built["world"]
    write_raw(world, raw, SEED, careful_truth=True)
    kw = dict(built["kw"], raw=raw, mapping=tmp_path / "_oracle" / "oracle_channel_mapping.csv")
    db = tmp_path / "r.duckdb"
    build(**dict(kw, duckdb=db), target_path=tmp_path / "t")
    write_raw(world, raw, SEED + 1, careful_truth=True)       # regenerated raw data, same loaded_at
    build(**dict(kw, duckdb=db), target_path=tmp_path / "t")
    build(**dict(kw, duckdb=tmp_path / "fresh.duckdb"), target_path=tmp_path / "t")
    sql = "select * from marts.mmm_geo_week order by uf, week"
    pd.testing.assert_frame_equal(q({"db": db}, sql), q({"db": tmp_path / "fresh.duckdb"}, sql))


def test_design_uf_missing_from_the_panel_fails_the_build(built, tmp_path, monkeypatch):
    """dbt relationships test: a design UF the panel lacks would be dropped silently by
    the inner join of the experiments mart. The caller's MIX_DUCKDB survives the build, failed or not."""
    monkeypatch.setenv("MIX_DUCKDB", "the caller's")
    design = tmp_path / "bad.yaml"
    design.write_text(yaml.safe_dump({"tests": [{
        "test_id": "TX", "channel": "social", "scale": 0.0, "start": "2022-03-07", "end": "2022-04-04",
        "ufs": ["SP"], "controls": ["RJ", "ZZ"], "exclude": [], "buffer": []}]}))
    with pytest.raises(RuntimeError, match="relationships"):
        build(**dict(built["kw"], duckdb=tmp_path / "b.duckdb", design=design), target_path=tmp_path / "t")
    assert os.environ["MIX_DUCKDB"] == "the caller's"


def test_schema_name_without_a_custom_schema_is_the_target_schema():
    """A model without a schema of its own goes to the target's schema, never to one called None."""
    src = (ROOT / "dbt" / "macros" / "generate_schema_name.sql").read_text(encoding="utf-8")
    for careless, prefix in ((False, ""), (True, "careless_")):
        env = jinja2.Environment()
        env.globals.update(var=lambda name, default=None, c=careless: c, target={"schema": "main"})
        macro = env.from_string(src).module.generate_schema_name
        assert macro("marts", None).strip() == f"{prefix}marts"
        assert macro(None, None).strip() == f"{prefix}main"


# ---------------------------------------------------------------- invoice reconciliation

PLATFORMS = {"search", "social", "display", "tv", "affiliate"}


def test_invoice_reconciliation_passes_in_the_careful_build(built):
    """Platform spend after staging, per platform and month, matches the finance invoice within
    0.5%. The invoice is clean in the raw layer and the dbt singular test runs in the careful build."""
    inv = pd.read_csv(built["raw"] / "invoice" / "batch_0000.csv")
    assert set(inv.platform) == PLATFORMS and len(inv) == 5 * inv.month.nunique() == 65   # 12 months and January 2023, where the last week spills
    assert set(built["log"][built["log"].defect == "invoice_clean"].source) == {"invoice"}
    r = q(built, "select * from intermediate.int_recon_spend_invoice")
    assert len(r) == len(inv) and not r.flag.any()
    assert (r.platform_spend - r.billed_spend).abs().max() < TOL
    clean_total = clean(built, "media_daily").spend.sum() + clean(built, "tv_weekly").spend.sum()
    assert abs(inv.billed_spend.sum() - clean_total) < 1.0   # the invoice is the world's true spend


def test_invoice_reconciliation_flags_the_careless_build(built):
    r = q(built, "select * from careless_intermediate.int_recon_spend_invoice")
    assert set(r[r.flag].platform) == PLATFORMS              # duplicates (4 exports) and centavos (affiliate)
    aff = r[r.platform == "affiliate"]
    assert (aff.platform_spend / aff.billed_spend).between(95, 120).all()


def test_platform_spend_in_a_month_the_invoice_lacks_fails_the_build(built, tmp_path):
    """Spend a platform reports for a month finance never billed is a mismatch, not a row to skip."""
    raw = tmp_path / "raw"
    shutil.copytree(built["raw"], raw)
    path = raw / "invoice" / "batch_0000.csv"
    inv = pd.read_csv(path, dtype=str)
    gone = (inv.platform == "social") & (inv.month == "2022-05-01")
    assert gone.sum() == 1
    inv[~gone].to_csv(path, index=False)
    with pytest.raises(RuntimeError, match="reconcile_platform_spend_vs_invoice"):
        build(**dict(built["kw"], raw=raw, duckdb=tmp_path / "i.duckdb"), target_path=tmp_path / "t")


# ---------------------------------------------------------------- marts

def test_marts_compile_bigquery_snowflake(built):
    compiled = built["out"]["careful"]["compiled"]
    files = sorted(list((compiled / "marts").glob("*.sql")) + list((compiled / "intermediate").glob("*.sql")))
    names = {f.stem for f in files}
    assert {"mmm_geo_week", "journeys", "experiments", "spend_plan"} <= names
    for f in files:
        sql = f.read_text(encoding="utf-8")
        for dialect in ("bigquery", "snowflake"):
            out = sqlglot.transpile(sql, read="duckdb", write=dialect, unsupported_level=ErrorLevel.RAISE)
            assert out and out[0], (f.name, dialect)


def test_no_hidden_state_reaches_a_mart(built):
    cols = q(built, "select table_schema, table_name, column_name from information_schema.columns "
                    "where table_schema in ('marts', 'careless_marts')")
    assert {"mmm_geo_week", "journeys", "experiments", "spend_plan"} <= set(cols.table_name)
    for h in HIDDEN:
        bad = cols[cols.column_name.str.lower().str.contains(h)]
        assert bad.empty, (h, bad.to_dict("records"))


def test_journeys_mart_is_tracked_only_and_never_reads_the_oracle(built):
    n_obs = pq.ParquetFile(built["wdir"] / "journeys.parquet").metadata.num_rows
    n_full = pq.ParquetFile(built["wdir"] / "journeys_full.parquet").metadata.num_rows
    assert n_obs < n_full
    j = q(built, "select count(*) n, bool_and(tracked) t from marts.journeys")
    assert j.n[0] == n_obs and bool(j.t[0])
    manifest = json.loads((built["out"]["careful"]["target"] / "manifest.json").read_text(encoding="utf-8"))
    nodes = manifest["nodes"]

    def upstream(uid: str, seen=None) -> set[str]:
        seen = seen if seen is not None else set()
        for dep in nodes[uid]["depends_on"]["nodes"]:
            if dep not in seen and dep in nodes:
                seen.add(dep)
                upstream(dep, seen)
        return seen

    for uid, node in nodes.items():
        if node["resource_type"] == "model" and node["config"].get("schema") == "marts":
            assert not any(u.endswith("stg_journeys_oracle") for u in upstream(uid)), node["name"]
    # the oracle is built only on request, into staging, and holds the untracked rows too
    assert "stg_journeys_oracle" not in set(q(built, "select table_name from information_schema.tables").table_name)
    withor = built["base"] / "oracle.duckdb"          # the untracked-journey oracle, not the channel mapping
    build(**dict(built["kw"], duckdb=withor), with_oracle=True, target_path=built["base"] / "t3")
    o = q({"db": withor}, "select count(*) n, sum((not tracked)::int) u from staging.stg_journeys_oracle")
    assert o.n[0] == n_full and o.u[0] > 0
    assert q({"db": withor}, "select count(*) n from marts.journeys").n[0] == n_obs


def test_experiments_mart_labels_arms_and_periods(built):
    e = q(built, "select * from marts.experiments")
    assert set(e.test_id) == {"TX"}
    arms = e.groupby("uf").arm.first().to_dict()
    assert arms == {"SP": "treated", "RJ": "control", "BA": "control", "RS": "excluded", "AC": "buffer"}
    sp = e[e.uf == "SP"].copy()
    sp["week"] = pd.to_datetime(sp["week"])
    assert (sp[sp.period == "test"].week.min(), sp[sp.period == "test"].week.max()) == (
        pd.Timestamp("2022-03-07"), pd.Timestamp("2022-04-04"))
    assert (sp.period.iloc[0], sp.period.iloc[-1]) == ("pre", "post")
    assert set(e.columns) >= {"orders", "sales", "spend_channel", "scale"}


def test_spend_plan_shares_add_to_one_per_year(built):
    s = q(built, "select * from marts.spend_plan")
    assert set(s.channel) == {"tv", "video", "social", "retarget", "search_generic", "search_brand", "affiliate"}
    assert np.allclose(s.groupby("year").share_of_year.sum(), 1.0)
    p = built["world"].observed().panel
    assert abs(s.realised_spend.sum() - p.filter(like="spend_").sum().sum()) < 1.0
