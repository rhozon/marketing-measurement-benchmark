"""Campaign names as an analyst finds them in an ad export (spec 3.3).

Each channel runs a few campaigns a year (always on, seasonal flights, tests),
named by different people over the years in UTM style: mixed separators and
case, Portuguese and English tokens, dates in several formats, version
suffixes. A few tokens hint at the buy (prospecting, lookalike, coupon,
keyword) but they are shared between channels and often missing, so no rule
on the name recovers the true channel without error. `channel_true` is hidden:
`World.observed()` drops it.
"""
from __future__ import annotations

import numpy as np
import pandas as pd

FLIGHTS = ["always_on", "aon", "black_friday", "bf", "natal", "xmas", "dia_das_maes", "maes", "volta_as_aulas",
           "aniversario", "liquida", "outono", "inverno", "verao", "lancamento", "q4_push", "esquenta",
           "cyber_monday", "dia_dos_pais", "pascoa"]
GOALS = ["awareness", "alcance", "reach", "consideracao", "trafego", "conversao", "conv", "vendas", "perf",
         "branding", "upper", "mid", "lower", "full_funnel"]
# hint tokens and the channels where they show up (each hint spans channels)
HINTS = {
    "prospecting": ["social", "video", "search_generic", "tv"],
    "lookalike": ["social", "video", "retarget"],
    "rmkt": ["retarget", "social", "search_brand"],
    "remarketing": ["retarget", "video"],
    "kw": ["search_generic", "search_brand"],
    "exact": ["search_brand", "search_generic"],
    "dsa": ["search_generic", "retarget"],
    "cupom": ["affiliate", "social", "search_brand"],
    "cashback": ["affiliate", "retarget"],
    "parceiros": ["affiliate", "video"],
    "15s": ["tv", "video", "social"],
    "30s": ["tv", "video"],
    "praca": ["tv", "affiliate"],
    "nacional": ["tv", "search_generic", "video"],
    "dinamico": ["retarget", "search_generic", "social"],
    "marca": ["search_brand", "tv", "social"],
}
AUDIENCES = ["br", "sul", "sudeste", "ne", "capitais", "interior", "18_34", "25_54", "mulheres", "geral",
             "base_clientes", "novos", "all"]
SEPS = ["_", "-", "|", "_", "__"]


def make_campaigns(channels: list[str], years, rng: np.random.Generator) -> pd.DataFrame:
    """Campaigns (campaign_id, name, channel_true) of the active channels over
    `years`: 3 to 7 per channel and year, in a shuffled order."""
    rows = []
    for c in channels:
        hints = [h for h, where in HINTS.items() if c in where]
        for y in years:
            for _ in range(int(rng.integers(3, 8))):
                rows.append((_name(rng, hints, int(y)), c))
    order = rng.permutation(len(rows))
    ids = rng.choice(16**8, size=len(rows), replace=False)
    names = _dedupe([rows[i][0] for i in order], rng)
    return pd.DataFrame({
        "campaign_id": [f"cmp{v:08x}" for v in ids],
        "name": names,
        "channel_true": [rows[i][1] for i in order],
    })


def _name(rng: np.random.Generator, hints: list[str], year: int) -> str:
    sep = SEPS[int(rng.integers(len(SEPS)))]
    parts = [str(rng.choice(FLIGHTS))]
    if rng.random() < 0.6:
        parts.append(str(rng.choice(GOALS)))
    if hints and rng.random() < 0.45:
        parts.append(str(rng.choice(hints)))
    if rng.random() < 0.5:
        parts.append(str(rng.choice(AUDIENCES)))
    parts.append(_date(rng, year))
    if rng.random() < 0.4:
        parts.append(f"v{int(rng.integers(1, 6))}")
    if rng.random() < 0.3:
        parts.insert(0, "utm" + sep + "campaign=" if rng.random() < 0.3 else "cmp")
    name = sep.join(p for p in parts if p)
    style = rng.random()
    if style < 0.25:
        name = name.upper()
    elif style < 0.4:
        name = name.title()
    return name


def _date(rng: np.random.Generator, year: int) -> str:
    month = int(rng.integers(1, 13))
    kind = int(rng.integers(4))
    if kind == 0:
        return f"{year}{month:02d}"
    if kind == 1:
        return f"{month:02d}{year % 100:02d}"
    if kind == 2:
        return f"{year % 100:02d}"
    return f"{year}-{month:02d}"


def _dedupe(names: list[str], rng: np.random.Generator) -> list[str]:
    """Same name twice gets a short random suffix, as exports do."""
    seen: set[str] = set()
    out = []
    for n in names:
        while n in seen:
            n = f"{n}_{int(rng.integers(100, 1000))}"
        seen.add(n)
        out.append(n)
    return out
