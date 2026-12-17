"""Truth by intervention on the pilot world (spec 3.6)."""
import math

from mixsim.anchors import ROOT
from mixsim.truth import truth_iroas
from mixsim.types import Truth
from mixsim.world import load_config

CFG = load_config(ROOT / "configs" / "world.yaml", "pilot")
WINDOW_2024 = ("2024-01-01", "2024-12-30")


def test_truth_mcse_small():
    """Brand search has the smallest true effect of the pilot channels, so its
    iROAS is the hardest to pin down: 20 reps must put the Monte Carlo error
    under 5% of the value."""
    t = truth_iroas(CFG, seed=11, channel="search_brand", n_rep=20, window=WINDOW_2024)
    assert isinstance(t, Truth)
    assert t.value > 0 and math.isfinite(t.mcse)
    assert 0 < t.mcse < 0.05 * t.value, t
