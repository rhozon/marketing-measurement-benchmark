"""Design world of the geo tests: scenario a, seed 20261216,
no intervention, weeks before 2024-01-01 only."""
import json

import pandas as pd

from mixsim.anchors import load_ufs
from mixsim.interventions import Interventions
from mixsim.world import load_config, simulate
from scripts import design_world as dw


def test_design_panel_is_the_no_test_world_before_2024():
    cfg = load_config(dw.CONFIG, dw.SCENARIO)
    panel, ctrl = dw.design_panel(cfg, dw.DESIGN_SEED)
    assert panel.week.max() < pd.Timestamp("2024-01-01") <= panel.week.max() + pd.Timedelta(days=7)
    assert ctrl.week.max() == panel.week.max()
    assert panel.uf.nunique() == 27 and len(panel) == 27 * 104
    full = simulate(cfg, dw.DESIGN_SEED, Interventions()).observed().panel
    pre = full[full.week < pd.Timestamp("2024-01-01")].reset_index(drop=True)
    pd.testing.assert_frame_equal(panel, pre)
    assert {"pop", "internet_share", "pmc_demand"} <= set(ctrl.columns)
    assert ctrl.groupby("uf").internet_share.nunique().eq(1).all()


def test_written_design_files_hold_no_test_week_and_no_hidden_state(tmp_path, monkeypatch):
    """What r/design_tests.R reads, on five UFs: no week from 2024 on in either file, public columns
    only, the IBGE values as they are, and nothing that a change made from 2024 on could move."""
    cfg = load_config(dw.CONFIG, dw.SCENARIO)
    cfg["ufs"] = ["AC", "BA", "RJ", "RS", "SP"]
    monkeypatch.setattr(dw, "load_config", lambda *a: cfg)
    dw.main(["--out", str(tmp_path)])
    panel, ctrl = (pd.read_parquet(tmp_path / f"{f}.parquet") for f in ("panel", "controls"))
    meta = json.loads((tmp_path / "world.json").read_text(encoding="utf-8"))
    assert meta["interventions"] == "none" and meta["seed"] == dw.DESIGN_SEED
    assert (meta["first_week"], meta["last_week"]) == ("2022-01-03", "2023-12-25")
    for f in (panel, ctrl):
        assert f.week.max() == pd.Timestamp("2023-12-25") and len(f) == 5 * 104
    assert not {"base_demand", "competitor_promo", "brand_memory"} & (set(panel) | set(ctrl))
    ibge = load_ufs().set_index("uf")
    first = ctrl.groupby("uf").first()
    assert (first["pop"] == ibge["pop"].loc[first.index]).all()
    assert (first.internet_share == ibge.internet_share.loc[first.index]).all()
    off = Interventions(channel_off={"tv": ("2024-01-01", "2025-12-29"), "social": ("2024-01-01", "2025-12-29")})
    later = simulate(cfg, dw.DESIGN_SEED, off).observed().panel
    pd.testing.assert_frame_equal(later[later.week < pd.Timestamp("2024-01-01")].reset_index(drop=True), panel,
                                  check_dtype=False)
