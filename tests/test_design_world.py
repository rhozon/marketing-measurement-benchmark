"""Design world of the geo tests (Task 5, ruling R5): scenario a, seed 20261216,
no intervention, weeks before 2024-01-01 only."""
import pandas as pd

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
