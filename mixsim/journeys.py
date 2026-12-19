"""Person-level journeys (spec 3.3): a stratified sample of people, followed
day by day over the journey window (Q4 2024).

The journeys sample the same per-person response the panel integrates in
closed form, from the world's own state (in-market share and its transitions,
exposures by UF and week, coverage, touches, order values). Each sampled
person has, per channel, an audience membership and a gamma intensity; each
week an in-market state, browsing visits, exposures, clicks, brand searches,
affiliate portal clicks and purchases. Purchases of a UF-week, scaled by
population over sample, therefore match the panel's sales within Monte Carlo
error.

Rows: person_id, uf, ts, event, channel, value, tracked. Events are
impression (value = exposures that day, channel = medium), click, visit
(channel = referrer: one of the seven channels, `direct` or
`organic_search`), purchase (value = order value in R$, channel = the
referrer of the visit it follows) and ghost (retargeting holdout, Johnson,
Lewis and Nubbemeyer 2017: value = the impressions the person would have been
served). `tracked` follows the week's untracked share: a person with
consent level U is tracked on a channel while U >= untracked x the channel's
untracked_mult (site rows use 1).

The full table is the oracle (`journeys_full.parquet`): never an estimator
input. `observed_view` keeps the tracked rows only.

Draws: weekly state, exposures and purchases come from fixed-size uniforms per
block of people (Poisson by inversion), so worlds under different
interventions stay coupled; days, seconds, click splits and order values use
draws whose size follows the counts.
"""
from __future__ import annotations

import json

import numpy as np
import pandas as pd
import pyarrow as pa

from mixsim import response
from mixsim.anchors import load_ufs

COLUMNS = ["person_id", "uf", "ts", "event", "channel", "value", "tracked"]
EVENTS = ["impression", "click", "visit", "purchase", "ghost"]
SITE = ["direct", "organic_search"]
ORACLE_VIEW = "oracle: every journey row, tracked or not; for the no-signal-loss arm only, never an estimator input"
OBSERVED_VIEW = "observed: tracked journey rows only"
DIRECT_SHARE = 0.55        # browsing visits typed in or bookmarked; the rest come from non-brand organic search
DAY = 86_400
EV = {e: i for i, e in enumerate(EVENTS)}


def sample_sizes(pop: pd.Series, n: int) -> pd.Series:
    """People sampled per UF: proportional to population, largest remainder."""
    share = pop.astype(float) / float(pop.sum()) * n
    base = np.floor(share.to_numpy()).astype(np.int64)
    order = np.argsort(-(share.to_numpy() - base), kind="stable")
    base[order[: n - int(base.sum())]] += 1
    return pd.Series(base, index=pop.index, name="people")


def observed_view(table: pa.Table) -> pa.Table:
    """Tracked rows only, labelled as the observed view."""
    t = table.filter(table["tracked"])
    return t.replace_schema_metadata({**(t.schema.metadata or {}), b"mixsim.view": OBSERVED_VIEW.encode()})


def is_oracle(table: pa.Table) -> bool:
    return (table.schema.metadata or {}).get(b"mixsim.view", b"").decode() == ORACLE_VIEW


def simulate_journeys(state: dict, cfg: dict, rng, n_people: int) -> pa.Table:
    """Journeys of `n_people` people sampled across the scenario's UFs, as a
    pyarrow table sorted by person and time (the oracle view). The journey
    window is cut to the scenario's weeks."""
    channels = {c: cfg["channel_params"][c] for c in cfg["active"]}
    weeks = state["weeks"]
    jp = cfg["journeys"]
    d0 = max(pd.Timestamp(jp["start"]), pd.Timestamp(cfg["start"]))
    d1 = min(pd.Timestamp(jp["end"]), pd.Timestamp(cfg["end"]) + pd.Timedelta(days=6))
    if d0 > d1:
        raise ValueError(f"journey window {jp['start']} to {jp['end']} is outside the scenario's weeks")
    t_a = int(weeks.searchsorted(d0, side="right")) - 1
    t_b = int(weeks.searchsorted(d1, side="right")) - 1
    lags = max([channels[c]["kernel"]["max_lag"] for c in channels] + [0])
    t0 = t_a - lags - 1          # lagged exposures and last week's visits
    if t0 < 0:
        raise ValueError(f"the journey window needs {lags + 1} weeks of the grid before it")
    span = _Span(weeks=weeks, t0=t0, t_a=t_a, t_b=t_b, d0=int(d0.timestamp()),
                 d1=int((d1 + pd.Timedelta(days=1)).timestamp()))
    referrers = list(channels) + SITE
    pop = load_ufs().set_index("uf")["pop"].loc[cfg["ufs"]]
    sizes = sample_sizes(pop, n_people)
    block = int(jp["block_people"])
    batches = []
    offset = 0
    uf_dict = pa.array(list(cfg["ufs"]))
    for ui, uf in enumerate(cfg["ufs"]):
        u = state["uf_codes"].index(uf)
        for b, start in enumerate(range(0, int(sizes[uf]), block)):
            n = min(block, int(sizes[uf]) - start)
            rows = _block(state, cfg, channels, referrers, span, u, n,
                          lambda purpose, uf=uf, b=b: rng(f"journeys/{uf}/{b}/{purpose}"))
            rows["person_id"] = (rows["person_id"] + offset + start).astype(np.int32)
            batches.append(_batch(rows, ui, uf_dict, referrers))
        offset += int(sizes[uf])
    meta = {
        b"mixsim.view": ORACLE_VIEW.encode(),
        b"mixsim.sample_per_uf": json.dumps({k: int(v) for k, v in sizes.items()}).encode(),
        b"mixsim.window": f"{d0.date()}/{d1.date()}".encode(),
    }
    table = pa.Table.from_batches(batches) if batches else _schema().empty_table()
    return table.replace_schema_metadata(meta)


class _Span:
    """The weeks a block simulates: t0..t_b on the grid; t_a..t_b are logged
    (the earlier weeks carry the memory of lagged exposures and the state)."""

    def __init__(self, weeks, t0, t_a, t_b, d0, d1):
        self.t0, self.t_a, self.t_b, self.d0, self.d1 = t0, t_a, t_b, d0, d1
        self.cols = slice(t0, t_b + 1)
        self.log = slice(t_a - t0, t_b - t0 + 1)
        self.n_t = t_b - t0 + 1
        self.n_log = t_b - t_a + 1
        self.week_s = weeks[t_a:t_b + 1].to_numpy().astype("datetime64[s]").astype(np.int64)   # Mondays, seconds


def _poisson(u: np.ndarray, mu: np.ndarray) -> np.ndarray:
    """Poisson counts by inversion of uniforms u (any shape, mu broadcast)."""
    mu = np.broadcast_to(mu, u.shape)
    out = np.zeros(u.shape, np.int32)
    idx = np.flatnonzero(mu > 0)
    uu, mm = u.reshape(-1)[idx], mu.reshape(-1)[idx]
    pp = np.exp(-mm)
    ff = pp.copy()
    keep = uu > ff
    idx, uu, mm, pp, ff = idx[keep], uu[keep], mm[keep], pp[keep], ff[keep]
    k = 1
    flat = out.reshape(-1)
    while idx.size:
        pp = pp * mm / k
        ff = ff + pp
        done = (uu <= ff) | (k >= 10_000)
        flat[idx[done]] = k
        keep = ~done
        idx, uu, mm, pp, ff = idx[keep], uu[keep], mm[keep], pp[keep], ff[keep]
        k += 1
    return out


def _block(state: dict, cfg: dict, channels: dict, referrers: list[str], span: _Span, u: int, n: int,
           rng) -> dict:
    """Rows of one block of n people of UF index u, as numpy columns."""
    cols = span.cols
    mk = state["market"]
    shape = (n, span.n_t)
    log = span.log
    ev = _Events(span, referrers)

    # in-market state and browsing visits, every simulated week
    q, phi, psi = mk["q"][u, cols], mk["phi"][u, cols], mk["psi"][u, cols]
    us = rng("state").random(shape, dtype=np.float32)
    s = np.empty(shape, bool)
    s[:, 0] = us[:, 0] < q[0]
    for t in range(1, span.n_t):
        s[:, t] = np.where(s[:, t - 1], us[:, t] < phi[t], us[:, t] < psi[t])
    browse = _poisson(rng("browse").random(shape, dtype=np.float32), np.where(s, mk["v_in"][u, cols], mk["v_out"][u, cols]))
    sl = s[:, log]
    rate = sl / mk["rho"]                                  # base purchases of in-market people
    side = rng("side")                                     # days, seconds, splits, values
    ev.visits(browse[:, log], None, side, site=True)

    exposures: dict[str, np.ndarray] = {}                  # per-person term (1 - exp(-b N))^power, fixed audiences
    member: dict[str, np.ndarray] = {}
    form = cfg["response_form"]["reach_threshold"]
    for c, p in channels.items():
        if p["buy"] not in ("grp", "impressions"):
            continue
        rp = p["response"]
        member[c] = rng(f"member_{c}").random(n) < state["member"][c][u]
        lam = rng(f"lambda_{c}").gamma(rp["k"], 1.0 / rp["k"], n)
        m = state["exposure"][c][u, cols]
        cnt = _poisson(rng(f"expo_{c}").random(shape, dtype=np.float32), lam[:, None] * m[None, :])
        cnt[~member[c]] = 0
        w = response.kernel_weights(p["kernel"])
        big_n = sum(w[l] * cnt[:, log.start - l:log.stop - l] for l in range(len(w)))
        power, a = (form["power"], rp["a"] * form["a_scale"]) if c in form["channels"] else (1, rp["a"])
        exposures[c] = (1.0 - np.exp(-rp["b"] * big_n)) ** power
        rate = rate + a * exposures[c]
        ev.impressions(c, cnt[:, log], side, ctr=p.get("ctr"))

    for c, p in channels.items():
        rp = p["response"]
        if p["buy"] == "retarget_impressions":
            elig = np.zeros((n, span.n_log), bool)
            elig[:] = browse[:, log.start - 1:log.stop - 1] > 0
            held = state[c]["holdout"][span.t_a:span.t_b + 1]
            ghost = elig & (rng(f"ghost_{c}").random(n)[:, None] < held[None, :])
            lam = rng(f"lambda_{c}").gamma(rp["k"], 1.0 / rp["k"], n)
            m = state[c]["m"][u, span.t_a:span.t_b + 1]
            cnt = _poisson(rng(f"expo_{c}").random((n, span.n_log), dtype=np.float32), lam[:, None] * m[None, :])
            cnt[~elig] = 0
            shown = np.where(ghost, 0, cnt)
            rate = rate + rp["a"] * (1.0 - np.exp(-rp["b"] * shown))
            ev.impressions(c, shown, side, ctr=p["ctr"])
            ev.impressions(c, np.where(ghost, cnt, 0), side, ctr=None, event="ghost")
        elif p["buy"] == "generic_clicks":
            mem = rng(f"member_{c}").random(n) < state["member"][c][u]
            lam = rng(f"lambda_{c}").gamma(rp["k"], 1.0 / rp["k"], n)
            th = np.where(sl, state[c]["theta_in"][u, span.t_a:span.t_b + 1], state[c]["theta_out"][u, span.t_a:span.t_b + 1])
            m = state["exposure"][c][u, span.t_a:span.t_b + 1]
            cnt = _poisson(rng(f"expo_{c}").random((n, span.n_log), dtype=np.float32), lam[:, None] * th * m[None, :])
            cnt[~mem] = 0
            rate = rate + rp["a"] * (1.0 - np.exp(-rp["b"] * cnt))
            ev.impressions(c, cnt, side, ctr=p["ctr"])
        elif p["buy"] == "brand_clicks":
            rate = rate + _brand(state, cfg, c, p, span, u, n, sl, exposures, member, rng, side, ev)
        elif p["buy"] == "commission":
            mem = rng(f"member_{c}").random(n) < state["member"][c][u]
            lam = rng(f"lambda_{c}").gamma(rp["k"], 1.0 / rp["k"], n)
            tt = np.where(sl, state[c]["t_in"][u, span.t_a:span.t_b + 1], state[c]["t_out"][u, span.t_a:span.t_b + 1])
            cnt = _poisson(rng(f"expo_{c}").random((n, span.n_log), dtype=np.float32), lam[:, None] * tt)
            cnt[~mem] = 0
            rate = rate + rp["a"] * (1.0 - np.exp(-rp["b"] * cnt))
            ev.portal_clicks(c, cnt, side)

    buys = _poisson(rng("purchases").random((n, span.n_log), dtype=np.float32), rate)
    aov = state["aov"][u, span.t_a:span.t_b + 1]
    ev.purchases(buys, aov, cfg["journeys"]["order_value_sd"], "affiliate" if "affiliate" in channels else None, side)
    return ev.finish(rng("consent").random(n), state["untracked"][span.t_a:span.t_b + 1], channels)


def _brand(state: dict, cfg: dict, c: str, p: dict, span: _Span, u: int, n: int, sl: np.ndarray,
           exposures: dict, member: dict, rng, side, ev) -> np.ndarray:
    """Brand searches, paid ads, clicks and the paid ad's extra purchases."""
    br = state["brand"]
    wk = slice(span.t_a, span.t_b + 1)
    noise = br["noise"][u, wk]
    driven = np.zeros((n, span.n_log))
    tv_part = np.zeros((n, span.n_log))
    for d, w in br["drive"].items():
        part = noise * w * exposures[d] * member[d][:, None]
        driven += part
        if d == "tv":
            tv_part = part
    sigma = sl * br["sigma_in"][u, wk] + driven
    sps = br["sps"]
    searcher = rng(f"searcher_{c}").random((n, span.n_log), dtype=np.float32) < np.minimum(sigma / sps, 1.0)
    rp = p["response"]
    lam = rng(f"lambda_{c}").gamma(rp["k"], 1.0 / rp["k"], n)
    cov = br["coverage"][u, :]
    searches = _poisson(rng(f"expo_{c}").random((n, span.n_log), dtype=np.float32), lam[:, None] * sps)
    searches[~searcher] = 0
    w = response.kernel_weights(p["kernel"])
    i, t = np.nonzero(searcher)          # a searcher may make no search this week and still carry lagged ads
    k = searches[i, t]
    # one row per search: paid ad shown, then the click it gets
    si = np.repeat(np.arange(len(i)), k)
    paid = side.random(len(si)) < cov[span.t_a + t[si]]
    paid_n = np.bincount(si, weights=paid, minlength=len(i))
    big_n = w[0] * paid_n
    for lag in range(1, len(w)):
        big_n = big_n + w[lag] * side.poisson(lam[i] * sps * cov[span.t_a + t - lag])
    gain = rp["a"] * (1.0 - np.exp(-rp["b"] * big_n))
    strength = br["strength"]
    if strength:
        gain = gain * (1.0 + strength * tv_part[i, t] / sigma[i, t])
    extra = np.zeros((n, span.n_log))
    extra[i, t] = gain
    uc = side.random(len(si))
    paid_click = paid & (uc < p["ctr_paid"])
    organic = np.where(paid, (uc >= p["ctr_paid"]) & (uc < p["ctr_organic_no_ad"]), uc < p["ctr_organic_no_ad"])
    ev.searches(c, i[si], t[si], paid, paid_click, organic, side)
    # the paid ad's extra visits (conv_per_visit orders per visit)
    more = side.poisson(gain / p["conv_per_visit"])
    ev.visits_at(np.repeat(i, more), np.repeat(t, more), c, side)
    return extra


class _Events:
    """Collects rows of one block; days and seconds within the week, then the
    rows outside the journey window are dropped."""

    def __init__(self, span: _Span, referrers: list[str]):
        self.span = span
        self.ch = {c: i for i, c in enumerate(referrers)}
        self.parts: list[tuple] = []          # (person, ts, event, channel, value)
        self.visit_parts: list[tuple] = []    # (person, week, ts, channel) for purchase hosts

    def _ts(self, t: np.ndarray, day: np.ndarray, sec: np.ndarray) -> np.ndarray:
        return self.span.week_s[t] + day.astype(np.int64) * DAY + sec.astype(np.int64)

    def _add(self, person, ts, event, channel, value):
        self.parts.append((person.astype(np.int32), ts, np.full(len(person), EV[event], np.int8),
                           np.broadcast_to(np.asarray(channel, np.int8), len(person)).copy(),
                           np.broadcast_to(np.asarray(value, float), len(person)).copy()))

    def _visit(self, person, t, ts, channel):
        self._add(person, ts, "visit", channel, 1.0)
        self.visit_parts.append((person, t, ts, np.broadcast_to(np.asarray(channel, np.int8), len(person)).copy()))

    def visits(self, counts: np.ndarray, channel, side, site: bool = False) -> None:
        i, t = np.nonzero(counts)
        k = counts[i, t]
        i, t = np.repeat(i, k), np.repeat(t, k)
        ts = self._ts(t, side.integers(0, 7, len(i)), side.integers(0, DAY, len(i)))
        if site:
            ch = np.where(side.random(len(i)) < DIRECT_SHARE, self.ch["direct"], self.ch["organic_search"])
        else:
            ch = self.ch[channel]
        self._visit(i, t, ts, ch)

    def visits_at(self, i, t, channel: str, side) -> None:
        ts = self._ts(t, side.integers(0, 7, len(i)), side.integers(0, DAY, len(i)))
        self._visit(i, t, ts, self.ch[channel])

    def impressions(self, c: str, counts: np.ndarray, side, ctr: float | None, event: str = "impression") -> None:
        """One row per person-day with the day's exposures; clicks (ctr) follow
        a random exposure by seconds and lead to a visit."""
        i, t = np.nonzero(counts)
        if not len(i):
            return
        k = counts[i, t]
        e_pw = np.repeat(np.arange(len(i)), k)
        day = side.integers(0, 7, len(e_pw))
        sec = side.integers(0, DAY, len(e_pw))
        key = e_pw.astype(np.int64) * 7 + day
        order = np.lexsort((sec, key))
        first = np.r_[True, key[order][1:] != key[order][:-1]]
        rows = order[first]
        n_day = np.diff(np.r_[np.flatnonzero(first), len(order)])
        pw = e_pw[rows]
        self._add(i[pw], self._ts(t[pw], day[rows], sec[rows]), event, self.ch[c], n_day.astype(float))
        if ctr:
            clicked = side.random(len(e_pw)) < ctr
            ts = self._ts(t[e_pw[clicked]], day[clicked], np.minimum(sec[clicked] + side.integers(5, 120, clicked.sum()),
                                                                         DAY - 2))
            who, wk = i[e_pw[clicked]], t[e_pw[clicked]]
            self._add(who, ts, "click", self.ch[c], 1.0)
            self._visit(who, wk, ts + 1, self.ch[c])

    def portal_clicks(self, c: str, counts: np.ndarray, side) -> None:
        i, t = np.nonzero(counts)
        k = counts[i, t]
        i, t = np.repeat(i, k), np.repeat(t, k)
        ts = self._ts(t, side.integers(0, 7, len(i)), side.integers(0, DAY - 1, len(i)))
        self._add(i, ts, "click", self.ch[c], 1.0)
        self._visit(i, t, ts + 1, self.ch[c])

    def searches(self, c: str, i, t, paid, paid_click, organic, side) -> None:
        day = side.integers(0, 7, len(i))
        sec = side.integers(0, DAY - 2, len(i))
        ts = self._ts(t, day, sec)
        self._add(i[paid], ts[paid], "impression", self.ch[c], 1.0)
        self._add(i[paid_click], ts[paid_click], "click", self.ch[c], 1.0)
        self._visit(i[paid_click], t[paid_click], ts[paid_click] + 1, self.ch[c])
        self._visit(i[organic], t[organic], ts[organic] + 1, self.ch["organic_search"])

    def purchases(self, buys: np.ndarray, aov: np.ndarray, sd: float, affiliate: str | None, side) -> None:
        """Each purchase follows a visit of its week by 1 to 30 minutes (same
        day): the last affiliate visit when the person clicked a portal that
        week (the network then claims it), else the week's last visit, else a
        new direct visit."""
        i, t = np.nonzero(buys)
        k = buys[i, t]
        i, t = np.repeat(i, k), np.repeat(t, k)
        if not len(i):
            return
        key = i.astype(np.int64) * self.span.n_log + t
        vp = np.concatenate([v[0] for v in self.visit_parts]).astype(np.int64)
        vt = np.concatenate([v[1] for v in self.visit_parts]).astype(np.int64)
        vts = np.concatenate([v[2] for v in self.visit_parts])
        vch = np.concatenate([v[3] for v in self.visit_parts])
        vkey = vp * self.span.n_log + vt
        host_ts = np.full(len(i), -1, np.int64)
        host_ch = np.full(len(i), self.ch["direct"], np.int8)
        for subset in ([vch == self.ch[affiliate]] if affiliate else []) + [np.ones(len(vkey), bool)]:
            kk, tt, cc = vkey[subset], vts[subset], vch[subset]
            if not len(kk):          # a small block may have no affiliate visit at all
                continue
            order = np.lexsort((tt, kk))
            kk, tt, cc = kk[order], tt[order], cc[order]
            last = np.r_[kk[1:] != kk[:-1], True]
            kk, tt, cc = kk[last], tt[last], cc[last]
            pos = np.searchsorted(kk, key)
            found = (pos < len(kk)) & (kk[np.minimum(pos, len(kk) - 1)] == key) & (host_ts < 0)
            host_ts[found] = tt[pos[found]]
            host_ch[found] = cc[pos[found]]
        new = host_ts < 0
        if new.any():
            ts_new = self._ts(t[new], side.integers(0, 7, new.sum()), side.integers(0, DAY - 1, new.sum()))
            self._visit(i[new], t[new], ts_new, self.ch["direct"])
            host_ts[new] = ts_new
        end_of_day = host_ts - (host_ts - self.span.week_s[t]) % DAY + DAY - 1
        ts = np.minimum(host_ts + side.integers(60, 1801, len(i)), end_of_day)
        value = aov[t] * np.exp(sd * side.standard_normal(len(i)) - 0.5 * sd**2)
        self._add(i, ts, "purchase", host_ch, value)

    def finish(self, consent: np.ndarray, untracked: np.ndarray, channels: dict) -> dict:
        person, ts, event, channel, value = (np.concatenate(x) for x in zip(*self.parts))
        keep = (ts >= self.span.d0) & (ts < self.span.d1)
        person, ts, event, channel, value = person[keep], ts[keep], event[keep], channel[keep], value[keep]
        week = np.clip((ts - self.span.week_s[0]) // (7 * DAY), 0, self.span.n_log - 1)
        mult = np.ones(len(self.ch))
        for c, i in self.ch.items():
            if c in channels:
                mult[i] = channels[c]["untracked_mult"]
        media_row = event != EV["visit"]
        media_row &= event != EV["purchase"]
        row_mult = np.where(media_row, mult[channel], 1.0)
        tracked = consent[person] >= np.minimum(untracked[week] * row_mult, 1.0)
        order = np.lexsort((ts, person))
        return {"person_id": person[order], "ts": ts[order], "event": event[order], "channel": channel[order],
                "value": value[order], "tracked": tracked[order]}


def _schema() -> pa.Schema:
    return pa.schema([
        ("person_id", pa.int32()),
        ("uf", pa.dictionary(pa.int8(), pa.string())),
        ("ts", pa.timestamp("s")),
        ("event", pa.dictionary(pa.int8(), pa.string())),
        ("channel", pa.dictionary(pa.int8(), pa.string())),
        ("value", pa.float64()),
        ("tracked", pa.bool_()),
    ])


def _batch(rows: dict, ui: int, uf_dict: pa.Array, referrers: list[str]) -> pa.RecordBatch:
    n = len(rows["person_id"])
    return pa.RecordBatch.from_arrays([
        pa.array(rows["person_id"], pa.int32()),
        pa.DictionaryArray.from_arrays(pa.array(np.full(n, ui, np.int8)), uf_dict),
        pa.array(rows["ts"], pa.timestamp("s")),
        pa.DictionaryArray.from_arrays(pa.array(rows["event"]), pa.array(EVENTS)),
        pa.DictionaryArray.from_arrays(pa.array(rows["channel"]), pa.array(referrers)),
        pa.array(rows["value"], pa.float64()),
        pa.array(rows["tracked"], pa.bool_()),
    ], names=COLUMNS)

