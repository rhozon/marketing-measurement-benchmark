import os
import re
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from mixclass import embed_names
from mixclass.campaigns import PLATFORMS, campaign_table
from mixclass.embed import REVISION

RAW = Path(os.environ.get("MIX_DATA", Path.home() / "data" / "marketing-measurement")) / "world-v1" / "a" / "raw"
needs_raw = pytest.mark.skipif(not RAW.exists(), reason="world-v1 raw exports not written")


def test_embed_shape_and_norm():
    names = ["black friday kw exact", "natal rmkt dinamico", "15s praca nacional", "natal rmkt dinamico"]
    e = embed_names(names)
    assert e.shape == (4, 384)
    assert np.allclose(np.linalg.norm(e, axis=1), 1.0, atol=1e-4)
    assert np.allclose(e[1], e[3], atol=1e-5)          # same name, same vector
    assert not np.allclose(e[0], e[1], atol=1e-3)      # different names differ


def test_model_revision_is_pinned_to_a_commit():
    assert re.fullmatch(r"[0-9a-f]{40}", REVISION)


def test_platform_channels_are_the_same_in_r():
    """The table of what each export can hold is written twice, here and in r/mixfit/R/classify.R."""
    src = (Path(__file__).resolve().parents[1] / "r" / "mixfit" / "R" / "classify.R").read_text(encoding="utf-8")
    body = re.search(r"^PLATFORM_CHANNELS <- list\((.*?)^\)", src, re.S | re.M).group(1)
    in_r = {k: re.findall(r'"(\w+)"', v) for k, v in re.findall(r'^\s*(\w+) = (c\([^)]*\)|"\w+")', body, re.M)}
    assert in_r == PLATFORMS


def test_embed_empty_list():
    assert embed_names([]).shape == (0, 384)


@needs_raw
def test_campaign_table_one_row_per_campaign_with_platform_and_clean_name():
    t = campaign_table(RAW)
    assert t.campaign_id.is_unique and t.name.is_unique
    assert set(t.platform) == set(PLATFORMS)
    assert len(t) == 155
    # names are the cleaned modal spelling, not a respelled variant
    assert (t.name == t.name.str.lower()).all() and not t.name.str.contains(r"[^a-z0-9_]").any()
    assert not t.name.str.startswith("utm").any()


@needs_raw
def test_campaign_table_has_no_hidden_label():
    assert "channel_true" not in campaign_table(RAW).columns


MAPS = Path(__file__).resolve().parents[1] / "results" / "classify"


@needs_raw
@pytest.mark.parametrize("arm", ["prior_only", "rules", "embed", "embed_reviewed"])
def test_mapping_covers_search_and_display_with_channels_the_export_can_hold(arm):
    m = pd.read_csv(MAPS / f"mapping_{arm}.csv")
    assert list(m.columns) == ["campaign_id", "channel"]
    assert m.campaign_id.is_unique and m.channel.notna().all()
    t = campaign_table(RAW).merge(m, on="campaign_id", how="left")
    assert t.channel.notna().all()                                   # every campaign of every export
    for platform, allowed in PLATFORMS.items():
        assert set(t.channel[t.platform == platform]) <= set(allowed), platform
