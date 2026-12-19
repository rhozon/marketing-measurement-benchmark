"""The campaign table an analyst can build from the raw exports: id, clean name, export of origin.

It never reads the oracle: the true channel is not in it. The export says only what the platform
can hold (a search export holds brand and generic search, a display export holds video and
retarget), which the classification may use (ruling R52).
"""
from __future__ import annotations

from pathlib import Path

import pandas as pd

from mixraw import normalize_name

# export folder -> channels that export can hold
PLATFORMS = {
    "search": ["search_brand", "search_generic"],
    "display": ["retarget", "video"],
    "social": ["social"],
    "affiliate": ["affiliate"],
    "tv_grp": ["tv"],
}


def campaign_table(raw_dir: Path) -> pd.DataFrame:
    """One row per campaign_id: `campaign_id`, `name` (the cleanest spelling: the most frequent
    cleaned name in the export), `platform` (export folder). Sorted by campaign_id."""
    rows = []
    for platform in PLATFORMS:
        files = sorted((Path(raw_dir) / platform).glob("*.csv"))
        d = pd.concat([pd.read_csv(f, usecols=["campaign_id", "campaign_name"], dtype=str) for f in files])
        d["name"] = d.campaign_name.map(normalize_name)
        modal = (d.groupby(["campaign_id", "name"]).size().rename("n").reset_index()
                 .sort_values(["campaign_id", "n", "name"], ascending=[True, False, True])
                 .drop_duplicates("campaign_id"))
        rows.append(modal[["campaign_id", "name"]].assign(platform=platform))
    return pd.concat(rows, ignore_index=True).sort_values("campaign_id").reset_index(drop=True)
