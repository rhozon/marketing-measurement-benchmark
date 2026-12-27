"""Raw exports of the simulated retailer with the field defects of spec 6.1.

`write_raw` turns one world into seven generic exports, as an analyst receives
them, and says which rows it spoiled:

- `search`, `social`, `display`, `affiliate`: daily by UF and campaign;
- `tv_grp`: weekly by UF (praca) and campaign;
- `erp_sales`: hourly by UF, timestamps with their UTC offset;
- `web_analytics`: daily by UF.

Daily split (the world is weekly). Each UF-week of a channel goes to one or two
live campaigns of that channel (shares Dirichlet(2, 2)) and to the seven days
by a weekday profile times a lognormal(0, 0.15) draw, all seeded. Spend (in
centavos), impressions, clicks and conversions are cut by a multinomial or a
largest-remainder rule, clicks following the impressions of the cell and
conversions following the clicks, so every weekly sum equals the world's value
exactly before a defect is injected. ERP orders and sales go to the 168 hours
of the week the same way (day profile times a diurnal profile).

Defects, each injected at `RATE` of the rows unless noted:

- `duplicate_spend`: a row of search, social, display or tv_grp exported twice;
- `cents_vs_reais`: the whole affiliate export reports the commission in
  centavos (`unit` = centavos), the others in reais;
- `utc_shift`: a UF-week of the ERP exported with UTC timestamps (`Z`) where the
  rest holds -03:00, which moves evening sales to the next day and, on
  Sundays, the next week;
- `tracking_break`: two UFs, three weeks, the platform conversions fall to 5% of
  their value while the ERP does not (fixed count, not a rate);
- `bot_clicks`: a click spike on a search, social or display row;
- `messy_names`: the campaign name of a row spelled differently (case, spaces,
  separators, a utm prefix);
- `late_restatement`: platform conversions and ERP weeks first exported
  low (batch 0) and corrected by a later batch (batch 1, later `loaded_at`).

An eighth file, `invoice` (not a platform export), is the finance record of the
billed spend by platform (search, social, display, tv, affiliate) and month, in
reais, from the world's true spend. No defect touches it; the log lists it as
`invoice_clean`. The dbt reconciliation compares platform spend to it.

The campaign labels (`channel_true`) only decide which export a campaign
appears in. No export field is derived from them: a search export does not say
whether a campaign is brand or generic, a display export not whether it is video
or remarketing, so the channel of those campaigns comes from a campaign-to-channel
mapping (classification rules or embeddings, or the oracle labels), see
`scripts/build_marts.py --mapping`. With `careful_truth` the oracle files go to
`_oracle/`, a folder beside `outdir`, never inside it: the clean copies, the
labels, the oracle mapping and the defect log.
"""
from __future__ import annotations

import json
import re
from pathlib import Path

import numpy as np
import pandas as pd

from mixsim import campaigns as mixcampaigns
from mixsim.anchors import ROOT
from mixsim.world import World, load_config, stream

RATE = 0.05
SOURCES = ("search", "social", "display", "tv_grp", "affiliate", "erp_sales", "web_analytics")
DAILY = ("search", "social", "display", "affiliate")
BOT_SOURCES = ("search", "social", "display")
DUP_SOURCES = ("search", "social", "display", "tv_grp")
CHANNEL_SOURCE = {"search_generic": "search", "search_brand": "search", "social": "social",
                  "video": "display", "retarget": "display", "affiliate": "affiliate"}
DAY_PROFILE = np.array([1.05, 1.00, 0.98, 0.97, 1.00, 0.93, 1.07])           # Monday to Sunday
ERP_DAY_PROFILE = np.array([1.10, 1.00, 0.97, 0.97, 1.00, 0.92, 1.04])
HOUR_PROFILE = np.array([0.3, 0.2, 0.15, 0.1, 0.1, 0.15, 0.3, 0.6, 0.9, 1.1, 1.2, 1.2, 1.1, 1.1, 1.1, 1.1,
                         1.2, 1.3, 1.5, 1.7, 1.9, 1.8, 1.4, 0.8])
BATCH_LOADED = (3, 17)          # days after the last day of the world, 06:00
PRELIM = (0.6, 0.9)             # a restated platform count was first exported at this share
PRELIM_ERP = (0.85, 0.97)
BREAK_KEEP = 0.05               # tracking break: share of conversions still counted
LOG_COLUMNS = ["defect", "source", "channel", "uf", "date", "campaign_id", "detail"]


# ---------------------------------------------------------------- names

def normalize_name(name: str) -> str:
    """Campaign name in its clean form: lower case, trimmed, utm prefix removed,
    every run of other characters one underscore. The dbt macros `collapse_name` and
    `finish_name` (dbt/macros/mix.sql) do the same."""
    s = re.sub(r"^utm[^a-z0-9]+campaign=", "", name.strip().lower())
    return re.sub(r"[^a-z0-9]+", "_", s).strip("_")


def _mangle(name: str, rng: np.random.Generator) -> str:
    """The same campaign spelled another way: case, spaces, separators, a utm prefix."""
    kind = int(rng.integers(5))
    if kind == 0:
        return name.upper()
    if kind == 1:
        return name.title() if name != name.title() else name.lower()
    if kind == 2:
        return f" {name} "
    if kind == 3:
        return re.sub(r"[_|-]+", " ", name)
    return name if name.lower().startswith("utm") else f"utm_campaign={name}"


# ---------------------------------------------------------------- the world from disk

def load_world(world_dir: Path) -> World:
    """The canonical world of a directory written by `World.write`, with the
    campaign labels the generator hides rebuilt from the world's seed (the same
    stream `simulate` uses), checked against the names on disk."""
    d = Path(world_dir)
    meta = json.loads((d / "world.json").read_text(encoding="utf-8"))
    cfg = load_config(ROOT / "configs" / "world.yaml", meta["scenario"])
    panel = pd.read_parquet(d / "panel.parquet")
    years = range(pd.Timestamp(cfg["start"]).year, pd.Timestamp(cfg["end"]).year + 1)
    camps = mixcampaigns.make_campaigns(list(cfg["active"]), years, stream(int(meta["seed"]), "campaigns"))
    disk = pd.read_parquet(d / "campaigns.parquet")
    if not camps[["campaign_id", "name"]].equals(disk[["campaign_id", "name"]]):
        raise ValueError(f"{d}: campaigns.parquet does not match the world seed {meta['seed']}")
    return World(panel=panel, hidden=None, journeys=None, campaigns=camps, cfg=cfg)


# ---------------------------------------------------------------- splitting a week

def _apportion(total: int, p: np.ndarray) -> np.ndarray:
    """Integer parts of `total` in proportion to `p`, largest remainder, summing exactly."""
    if total == 0:
        return np.zeros(len(p), dtype=np.int64)
    raw = total * p / p.sum()
    base = np.floor(raw).astype(np.int64)
    short = int(total - base.sum())
    if short:
        base[np.argsort(-(raw - base), kind="stable")[:short]] += 1
    return base


def _multinomial(rng: np.random.Generator, n: int, p: np.ndarray) -> np.ndarray:
    if n == 0:
        return np.zeros(len(p), dtype=np.int64)
    p = p / p.sum()
    return rng.multinomial(n, p)


def _live_campaigns(camps: pd.DataFrame, channel: str, years: list[int], rng: np.random.Generator) -> dict[int, list[str]]:
    """Campaigns of a channel by year: the shuffled list cut in as many chunks as years."""
    ids = camps.loc[camps.channel_true == channel, "campaign_id"].to_numpy()
    chunks = np.array_split(ids[rng.permutation(len(ids))], len(years))
    return {y: [str(i) for i in (ch if len(ch) else ids)] for y, ch in zip(years, chunks)}


def _media_clean(panel: pd.DataFrame, camps: pd.DataFrame, channels: list[str], seed: int) -> pd.DataFrame:
    """Clean daily rows of the six online channels."""
    weeks = panel.week.to_numpy("datetime64[D]")
    ufs = panel.uf.to_numpy()
    years = sorted({int(pd.Timestamp(w).year) for w in np.unique(weeks)})
    out = []
    for c in channels:
        rng = stream(seed, f"raw/split/{c}")
        live = _live_campaigns(camps, c, years, stream(seed, f"raw/live/{c}"))
        spend = np.rint(panel[f"spend_{c}"].to_numpy() * 100).astype(np.int64)
        impr = panel[f"impr_{c}"].to_numpy().astype(np.int64) if f"impr_{c}" in panel else np.zeros(len(panel), np.int64)
        clicks = panel[f"clicks_{c}"].to_numpy().astype(np.int64)
        conv = panel[f"platform_conv_{c}"].to_numpy().astype(np.int64)
        cols = {k: [] for k in ("date", "uf", "campaign_id", "spend_cents", "impressions", "clicks", "conversions")}
        for i in range(len(panel)):
            if not (spend[i] or impr[i] or clicks[i] or conv[i]):
                continue
            ids = live[int(pd.Timestamp(weeks[i]).year)]
            m = 1 if len(ids) == 1 or rng.random() < 0.6 else 2
            pick = rng.choice(len(ids), size=m, replace=False)
            share = np.ones(1) if m == 1 else rng.dirichlet([2.0, 2.0])
            wd = DAY_PROFILE * rng.lognormal(0.0, 0.15, 7)
            p = (share[:, None] * (wd / wd.sum())[None, :]).ravel()
            s = _apportion(int(spend[i]), p)
            im = _multinomial(rng, int(impr[i]), p)
            cl = _multinomial(rng, int(clicks[i]), im / im.sum() if im.sum() else p)
            cv = _multinomial(rng, int(conv[i]), cl / cl.sum() if cl.sum() else p)
            keep = (s + im + cl + cv) > 0
            k = np.arange(m * 7)[keep]
            cols["date"].append(weeks[i] + (k % 7).astype("timedelta64[D]"))
            cols["uf"].append(np.full(len(k), ufs[i], dtype=object))
            cols["campaign_id"].append(np.array([ids[pick[j // 7]] for j in k], dtype=object))
            for name, v in (("spend_cents", s), ("impressions", im), ("clicks", cl), ("conversions", cv)):
                cols[name].append(v[keep])
        df = pd.DataFrame({k: np.concatenate(v) if v else np.array([]) for k, v in cols.items()})
        df.insert(0, "channel", c)
        out.append(df)
    m = pd.concat(out, ignore_index=True)
    m["date"] = pd.to_datetime(m["date"])
    m.insert(0, "source", m.channel.map(CHANNEL_SOURCE))
    return m.sort_values(["source", "channel", "date", "uf", "campaign_id"], kind="stable").reset_index(drop=True)


def _tv_clean(panel: pd.DataFrame, camps: pd.DataFrame, seed: int) -> pd.DataFrame:
    weeks = panel.week.to_numpy("datetime64[D]")
    years = sorted({int(pd.Timestamp(w).year) for w in np.unique(weeks)})
    live = _live_campaigns(camps, "tv", years, stream(seed, "raw/live/tv"))
    rng = stream(seed, "raw/split/tv")
    spend = np.rint(panel["spend_tv"].to_numpy() * 100).astype(np.int64)
    grp = panel["grp_tv"].to_numpy().astype(float)
    rows = []
    for i in range(len(panel)):
        if not (spend[i] or grp[i]):
            continue
        ids = live[int(pd.Timestamp(weeks[i]).year)]
        rows.append((weeks[i], panel.uf.iat[i], ids[int(rng.integers(len(ids)))], float(grp[i]), int(spend[i])))
    tv = pd.DataFrame(rows, columns=["week", "uf", "campaign_id", "grp", "spend_cents"])
    tv["week"] = pd.to_datetime(tv["week"])
    return tv


def _erp_clean(panel: pd.DataFrame, seed: int) -> dict:
    """Hourly orders and sales of every UF-week, (n_cells, 168)."""
    rng = stream(seed, "raw/split/erp")
    n = len(panel)
    orders = panel["orders"].to_numpy().astype(np.int64)
    cents = np.rint(panel["sales"].to_numpy() * 100).astype(np.int64)
    o = np.zeros((n, 168), np.int64)
    s = np.zeros((n, 168), np.int64)
    for i in range(n):
        wd = ERP_DAY_PROFILE * rng.lognormal(0.0, 0.1, 7)
        p = ((wd / wd.sum())[:, None] * (HOUR_PROFILE / HOUR_PROFILE.sum())[None, :]).ravel()
        o[i] = _multinomial(rng, int(orders[i]), p)
        s[i] = _apportion(int(cents[i]), o[i] / o[i].sum() if o[i].sum() else p)
    return {"orders": o, "cents": s}


def _web_clean(panel: pd.DataFrame, seed: int) -> pd.DataFrame:
    rng = stream(seed, "raw/split/web")
    weeks = panel.week.to_numpy("datetime64[D]")
    visits = panel["visits"].to_numpy().astype(np.int64)
    bq = panel["brand_queries"].to_numpy().astype(np.int64)
    rows = []
    for i in range(len(panel)):
        wd = DAY_PROFILE * rng.lognormal(0.0, 0.1, 7)
        wd = wd / wd.sum()
        v, b = _multinomial(rng, int(visits[i]), wd), _multinomial(rng, int(bq[i]), wd)
        for d in range(7):
            rows.append((weeks[i] + np.timedelta64(d, "D"), panel.uf.iat[i], int(v[d]), int(b[d])))
    out = pd.DataFrame(rows, columns=["date", "uf", "sessions", "brand_queries"])
    out["date"] = pd.to_datetime(out["date"])
    return out


# ---------------------------------------------------------------- formatting

def _brl(cents: np.ndarray) -> np.ndarray:
    c = np.asarray(cents, dtype=np.int64)
    return np.char.add(np.char.add((c // 100).astype(str), "."), np.char.zfill((c % 100).astype(str), 2))


def _day(s: pd.Series) -> pd.Series:
    return s.dt.strftime("%Y-%m-%d")


def _write_csv(df: pd.DataFrame, path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(path, index=False, lineterminator="\n")


def _media_export(src: str, x: pd.DataFrame, conv: np.ndarray, loaded: str) -> pd.DataFrame:
    """One daily export from rows `x` (with `name_x`, `clicks_x`) and the conversions to print."""
    base = pd.DataFrame({"date": _day(x.date), "state": x.uf.to_numpy(), "campaign_id": x.campaign_id.to_numpy(),
                         "campaign_name": x.name_x.to_numpy()})
    cost = _brl(x.spend_cents.to_numpy())
    if src == "search":
        base["cost"] = cost
        base["impressions"] = x.impressions.to_numpy()
        base["clicks"] = x.clicks_x.to_numpy()
        base["conversions"] = conv
    elif src == "social":
        base["amount_spent"] = cost
        base["impressions"] = x.impressions.to_numpy()
        base["link_clicks"] = x.clicks_x.to_numpy()
        base["results"] = conv
    elif src == "display":
        base["spend"] = cost
        base["impressions"] = x.impressions.to_numpy()
        base["clicks"] = x.clicks_x.to_numpy()
        base["post_click_conversions"] = conv
    else:
        base["commission"] = x.spend_cents.to_numpy()          # centavos, whole source
        base["unit"] = "centavos"
        base["clicks"] = x.clicks_x.to_numpy()
        base["sales_count"] = conv
    base["loaded_at"] = loaded
    return base


def _dup_rows(df: pd.DataFrame, take: np.ndarray) -> pd.DataFrame:
    return pd.concat([df, df[take]], ignore_index=True)


# ---------------------------------------------------------------- the defects

def _break_tracking(m: pd.DataFrame, panel: pd.DataFrame, seed: int) -> list[tuple[str, pd.Timestamp]]:
    """Tracking break: in two UFs, three weeks each, the platform conversions fall to
    `BREAK_KEEP`. Adds `week`, `is_broken` and `conv_x` to `m`; returns the broken UF-weeks."""
    wk = np.sort(panel.week.unique())
    rb = stream(seed, "raw/defect/tracking")
    ufs = np.sort(panel.uf.unique())
    broken = set()
    for u in rb.choice(ufs, size=min(2, len(ufs)), replace=False):
        lo, hi = (6, len(wk) - 9) if len(wk) >= 20 else (0, max(len(wk) - 3, 1))
        s0 = int(rb.integers(lo, max(hi, lo + 1)))
        broken |= {(str(u), pd.Timestamp(wk[s0 + k])) for k in range(3)}
    m["week"] = m.date - pd.to_timedelta(m.date.dt.day_of_week, unit="D")
    m["is_broken"] = [(u, w) in broken for u, w in zip(m.uf, m.week)]
    m["conv_x"] = m.conversions.to_numpy()
    sel = m.is_broken.to_numpy()
    m.loc[sel, "conv_x"] = rb.binomial(m.conversions[sel].to_numpy(), BREAK_KEEP)
    return sorted(broken)


def _add_bot_clicks(m: pd.DataFrame, seed: int, rate: float) -> np.ndarray:
    """Bot clicks: a click spike on search, social and display rows. Adds `clicks_x` to `m`;
    returns the rows hit."""
    rbot = stream(seed, "raw/defect/bot")
    elig = m.source.isin(BOT_SOURCES).to_numpy() & (m.clicks.to_numpy() > 0)
    hit = (rbot.random(len(m)) < rate) & elig
    extra = np.ceil(m.clicks.to_numpy() * rbot.uniform(5, 30, len(m))).astype(np.int64) + rbot.integers(50, 400, len(m))
    m["clicks_x"] = m.clicks.to_numpy() + np.where(hit, extra, 0)
    return hit


def _respell_names(df: pd.DataFrame, names: dict[str, str], rng: np.random.Generator, rate: float) -> np.ndarray:
    """Messy names: adds `name_x`, the campaign's name, respelled on the rows hit; returns them."""
    df["name_x"] = df.campaign_id.map(names)
    hit = rng.random(len(df)) < rate
    df.loc[hit, "name_x"] = [_mangle(n, rng) for n in df.name_x[hit]]
    return hit


def _hold_back_conversions(m: pd.DataFrame, seed: int, rate: float) -> np.ndarray:
    """Late restatement: adds `conv_0`, the conversions of the first batch, low on the rows hit
    (`conv_x` holds the corrected count); returns them."""
    rl = stream(seed, "raw/defect/late")
    elig = m.source.isin(DAILY).to_numpy() & ~m.is_broken.to_numpy() & (m.conv_x.to_numpy() >= 3)
    rest = (rl.random(len(m)) < rate) & elig
    u = rl.uniform(*PRELIM, len(m))
    prelim = np.minimum(np.floor(m.conv_x.to_numpy() * u).astype(np.int64), m.conv_x.to_numpy() - 1)
    m["conv_0"] = np.where(rest, prelim, m.conv_x.to_numpy())
    return rest


def _erp_batches(panel: pd.DataFrame, erp: dict, seed: int, rate: float,
                 loaded: list[str]) -> tuple[list[pd.DataFrame], np.ndarray, np.ndarray]:
    """The hourly ERP export: some UF-weeks with UTC timestamps, others first exported low and
    restated in batch 1. Returns the batches and the two flags by UF-week."""
    ru = stream(seed, "raw/defect/utc")
    n = len(panel)
    utc = ru.random(n) < rate
    erest = stream(seed, "raw/defect/erp_late").random(n) < rate
    wk0 = panel.week.to_numpy("datetime64[s]")
    stamp = wk0[:, None] + (np.arange(168) * 3600).astype("timedelta64[s]")[None, :]
    stamp = np.where(utc[:, None], stamp + np.timedelta64(3 * 3600, "s"), stamp)
    text = np.char.add(np.datetime_as_string(stamp, unit="s"), np.where(utc[:, None], "Z", "-03:00"))
    discount = np.repeat(panel.promo_depth.to_numpy(), 168)

    def erp_frame(orders: np.ndarray, cents: np.ndarray, rows: np.ndarray, stamp_loaded: str) -> pd.DataFrame:
        return pd.DataFrame({"ts": text[rows].ravel(), "state": np.repeat(panel.uf.to_numpy()[rows], 168),
                             "orders": orders[rows].ravel(), "net_sales": _brl(cents[rows].ravel()),
                             "discount_depth": discount.reshape(n, 168)[rows].ravel(), "loaded_at": stamp_loaded})

    o_all, c_all = erp["orders"], erp["cents"]
    o0 = np.where(erest[:, None], np.floor(o_all * stream(seed, "raw/defect/erp_prelim").uniform(*PRELIM_ERP, (n, 1))).astype(np.int64), o_all)
    c0 = np.where(erest[:, None], np.rint(c_all * np.where(o_all > 0, o0 / np.maximum(o_all, 1), 1.0)).astype(np.int64), c_all)
    erp_batches = [erp_frame(o0, c0, np.arange(n), loaded[0])]
    if erest.any():
        erp_batches.append(erp_frame(o_all, c_all, np.flatnonzero(erest), loaded[1]))
    return erp_batches, utc, erest


# ---------------------------------------------------------------- write_raw

def write_raw(world: World, outdir: Path, seed: int, careful_truth: bool = False) -> pd.DataFrame:
    """Write the seven exports of `world` under `outdir/<source>/batch_NNNN.csv`
    and return the defect log (`LOG_COLUMNS`, one row per spoiled export row,
    or per UF-day or UF-week for the ERP and tracking defects).

    `careful_truth=True` also writes `outdir.parent/_oracle/`: the defect-free copy of
    every export at its own grain, the campaign labels, the oracle channel mapping (`campaign_id, channel`) and the
    log, which the
    tests use to score how much of each defect a pipeline restores. The
    exports never carry any of it. `world` is the generator's world: its
    campaigns hold `channel_true`, which only picks the export a campaign is
    reported in (`mixraw.load_world` rebuilds it for a world read from disk)."""
    return _write(world, Path(outdir), seed, careful_truth, RATE)


def _write(world: World, outdir: Path, seed: int, careful_truth: bool, rate: float) -> pd.DataFrame:
    if "channel_true" not in world.campaigns:
        raise ValueError("write_raw needs the generator's campaigns (with channel_true); see mixraw.load_world")
    panel = world.observed().panel.sort_values(["uf", "week"], kind="stable").reset_index(drop=True)
    camps = world.campaigns
    channels = [c for c in world.cfg["active"] if c != "tv"]
    names = dict(zip(camps.campaign_id, camps.name))
    last = pd.Timestamp(panel.week.max()) + pd.Timedelta(days=6)
    loaded = [(last + pd.Timedelta(days=d)).strftime("%Y-%m-%d") + " 06:00:00" for d in BATCH_LOADED]

    m = _media_clean(panel, camps, channels, seed)
    tv = _tv_clean(panel, camps, seed)
    erp = _erp_clean(panel, seed)
    web = _web_clean(panel, seed)
    logs: list[pd.DataFrame] = []

    def log(defect: str, df: pd.DataFrame, source=None, detail: str = "") -> None:
        d = pd.DataFrame({"defect": defect, "source": source if source is not None else df["source"].to_numpy(),
                          "channel": df["channel"].to_numpy() if "channel" in df else None,
                          "uf": df["uf"].to_numpy(), "date": pd.to_datetime(df["date"]).to_numpy(),
                          "campaign_id": df["campaign_id"].to_numpy() if "campaign_id" in df else None,
                          "detail": detail})
        logs.append(d[LOG_COLUMNS])

    broken = _break_tracking(m, panel, seed)
    logs.append(pd.DataFrame({"defect": "tracking_break", "source": "platforms", "channel": None,
                              "uf": [u for u, _ in broken], "date": [w for _, w in broken],
                              "campaign_id": None, "detail": "platform conversions at 5%, ERP intact"})[LOG_COLUMNS])
    log("bot_clicks", m[_add_bot_clicks(m, seed, rate)], detail="clicks inflated by bot traffic")

    rn = stream(seed, "raw/defect/names")
    hit, hit_tv = _respell_names(m, names, rn, rate), _respell_names(tv, names, rn, rate)
    log("messy_names", m[hit], detail="campaign name respelled")
    log("messy_names", tv[hit_tv].rename(columns={"week": "date"}).assign(source="tv_grp", channel="tv"),
        detail="campaign name respelled")
    # the affiliate export, whole
    log("cents_vs_reais", m[m.source == "affiliate"], detail="commission in centavos")
    log("late_restatement", m[_hold_back_conversions(m, seed, rate)],
        detail="conversions restated upward in batch 1")

    # ---- the media exports
    exports: dict[str, list[pd.DataFrame]] = {}
    rd = stream(seed, "raw/defect/dup")
    for src in DAILY:
        x = m[m.source == src].reset_index(drop=True)
        b0 = _media_export(src, x, x.conv_0.to_numpy(), loaded[0])
        take = (rd.random(len(x)) < rate) & (x.spend_cents.to_numpy() > 0) if src in DUP_SOURCES else np.zeros(len(x), bool)
        log("duplicate_spend", x[take], detail="row exported twice")
        batch = [_dup_rows(b0, take)]
        rs = (x.conv_0.to_numpy() != x.conv_x.to_numpy())
        if rs.any():
            batch.append(_media_export(src, x[rs], x.conv_x.to_numpy()[rs], loaded[1]))
        exports[src] = batch

    # ---- tv
    tvx = pd.DataFrame({"week_start": _day(tv.week), "state": tv.uf.to_numpy(), "campaign_id": tv.campaign_id.to_numpy(),
                        "campaign_name": tv.name_x.to_numpy(), "grp": tv.grp.to_numpy(),
                        "investment": _brl(tv.spend_cents.to_numpy()), "loaded_at": loaded[0]})
    take = (rd.random(len(tv)) < rate) & (tv.spend_cents.to_numpy() > 0)
    log("duplicate_spend", tv[take].rename(columns={"week": "date"}).assign(source="tv_grp", channel="tv"),
        detail="row exported twice")
    exports["tv_grp"] = [_dup_rows(tvx, take)]

    exports["erp_sales"], utc, erest = _erp_batches(panel, erp, seed, rate, loaded)

    def block_days(flag: np.ndarray) -> pd.DataFrame:
        idx = np.flatnonzero(flag)
        return pd.DataFrame({"uf": np.repeat(panel.uf.to_numpy()[idx], 7),
                             "date": (panel.week.to_numpy("datetime64[D]")[idx][:, None]
                                      + np.arange(7).astype("timedelta64[D]")[None, :]).ravel()})

    log("utc_shift", block_days(utc), source="erp_sales", detail="timestamps in UTC")
    log("late_restatement", block_days(erest), source="erp_sales", detail="week restated upward in batch 1")

    # ---- web analytics
    wx = pd.DataFrame({"date": _day(web.date), "state": web.uf.to_numpy(), "sessions": web.sessions.to_numpy(),
                       "brand_queries": web.brand_queries.to_numpy(), "loaded_at": loaded[0]})
    exports["web_analytics"] = [wx]

    inv = _invoice(m, tv, loaded[0])
    logs.append(pd.DataFrame({"defect": "invoice_clean", "source": "invoice", "channel": inv.platform.to_numpy(),
                              "uf": None, "date": pd.to_datetime(inv.month).to_numpy(), "campaign_id": None,
                              "detail": "finance record, no defect"})[LOG_COLUMNS])
    outdir.mkdir(parents=True, exist_ok=True)
    _write_csv(inv, outdir / "invoice" / "batch_0000.csv")
    for src in SOURCES:
        for k, df in enumerate(exports[src]):
            _write_csv(df, outdir / src / f"batch_{k:04d}.csv")

    defect_log = pd.concat(logs, ignore_index=True)
    defect_log["date"] = pd.to_datetime(defect_log["date"])
    defect_log = defect_log.sort_values(["defect", "source", "uf", "date", "campaign_id"], kind="stable").reset_index(drop=True)

    if careful_truth:
        _write_oracle(outdir.parent / "_oracle", m, tv, erp, panel, web, camps, defect_log)
    return defect_log


def _invoice(m: pd.DataFrame, tv: pd.DataFrame, loaded: str) -> pd.DataFrame:
    """Billed spend by platform and month (reais), from the clean spend, one row for every month
    of the world and every platform."""
    a = pd.DataFrame({"platform": m.source.to_numpy(), "month": m.date.dt.strftime("%Y-%m-01").to_numpy(),
                      "cents": m.spend_cents.to_numpy()})
    b = pd.DataFrame({"platform": "tv", "month": tv.week.dt.strftime("%Y-%m-01").to_numpy(),
                      "cents": tv.spend_cents.to_numpy()})
    both = pd.concat([a, b], ignore_index=True)
    months = sorted(both.month.unique())
    full = pd.MultiIndex.from_product([sorted(set(both.platform) | {"tv"}), months], names=["platform", "month"])
    g = both.groupby(["platform", "month"]).cents.sum().reindex(full, fill_value=0).reset_index()
    out = pd.DataFrame({"platform": g.platform, "month": g.month, "billed_spend": _brl(g.cents.to_numpy()),
                        "loaded_at": loaded})
    return out


def _write_oracle(tdir: Path, m: pd.DataFrame, tv: pd.DataFrame, erp: dict, panel: pd.DataFrame,
                 web: pd.DataFrame, camps: pd.DataFrame, log: pd.DataFrame) -> None:
    tdir.mkdir(parents=True, exist_ok=True)
    cm = m[["source", "channel", "date", "uf", "campaign_id", "impressions", "clicks", "conversions"]].copy()
    cm["spend"] = m.spend_cents.to_numpy() / 100.0
    cm.to_parquet(tdir / "oracle_clean_media_daily.parquet", index=False)
    t = tv[["week", "uf", "campaign_id", "grp"]].copy()
    t["spend"] = tv.spend_cents.to_numpy() / 100.0
    t.to_parquet(tdir / "oracle_clean_tv_weekly.parquet", index=False)
    n = len(panel)
    days = panel.week.to_numpy("datetime64[D]")[:, None] + np.arange(7).astype("timedelta64[D]")[None, :]
    o = erp["orders"].reshape(n, 7, 24).sum(axis=2)
    c = erp["cents"].reshape(n, 7, 24).sum(axis=2)
    pd.DataFrame({"uf": np.repeat(panel.uf.to_numpy(), 7), "date": pd.to_datetime(days.ravel()),
                  "orders": o.ravel(), "sales": c.ravel() / 100.0}).to_parquet(tdir / "oracle_clean_erp_daily.parquet", index=False)
    web.to_parquet(tdir / "oracle_clean_web_daily.parquet", index=False)
    camps.to_csv(tdir / "oracle_campaign_labels.csv", index=False)
    camps[["campaign_id", "channel_true"]].rename(columns={"channel_true": "channel"}).to_csv(
        tdir / "oracle_channel_mapping.csv", index=False)
    log.to_csv(tdir / "oracle_defect_log.csv", index=False)
