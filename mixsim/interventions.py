"""Interventions on the world: channels switched off, spend scaled, geo tests, 2025 plans."""
from __future__ import annotations

import math
from dataclasses import dataclass, field
from pathlib import Path

import pandas as pd
import yaml

EXPERIMENTS = Path(__file__).resolve().parents[1] / "configs" / "experiments.yaml"


def _check_window(start: str, end: str, where: str) -> None:
    """Dates are inclusive week Mondays with start on or before end: a weekday
    other than Monday would move the window to the next Monday unnoticed."""
    s, e = pd.Timestamp(start), pd.Timestamp(end)
    for name, day in (("start", s), ("end", e)):
        if day.day_of_week != 0:
            raise ValueError(f"{where}: {name} {day.date()} is a {day.day_name()}, expected a week Monday")
    if s > e:
        raise ValueError(f"{where}: start {s.date()} is after end {e.date()}")


def _check_scale(value: float, where: str) -> None:
    if not (math.isfinite(value) and value >= 0):
        raise ValueError(f"{where}: scale {value!r}, expected a finite number >= 0")


@dataclass
class GeoTest:
    """A geo experiment: `channel` spend times `scale` in `ufs` for weeks start..end.

    Dates are inclusive week Mondays (ISO strings). `scale=0` switches the channel
    off, `scale=1.5` is +50%. For search_brand the scale applies to the share of
    brand queries that show the paid ad, which cannot exceed 1 (the world raises
    when an intervention would push it above 1).
    """

    test_id: str
    channel: str
    ufs: list[str]
    start: str
    end: str
    scale: float

    def __post_init__(self):
        _check_window(self.start, self.end, f"geo test {self.test_id}")
        _check_scale(self.scale, f"geo test {self.test_id}")


@dataclass
class Interventions:
    """What `simulate` changes relative to the media team's plan.

    - `channel_off`: channel to (start, end) week Mondays, spend is zero in those weeks in every UF.
    - `spend_scale`: channel to factor applied to its spend in every week and UF.
    - `geo_tests`: experiments applied on top (see `GeoTest`).
    - `plan_2025`: channel to total 2025 spend in R$, replacing the team's 2025 budget.
      Brand search has no budget (spend is CPC x clicks): its ad coverage in 2025
      scales by plan / nominal 2025 budget, so its realised spend is near the plan.
      Affiliates scale their touches the same way; their spend follows sales.
    - `journeys`, `journey_people`: person-level journeys (full world only).

    Every random draw is shared with the no-intervention world (common random
    numbers), so an intervention changes only what it touches.
    """

    channel_off: dict[str, tuple[str, str]] = field(default_factory=dict)
    spend_scale: dict[str, float] = field(default_factory=dict)
    geo_tests: list[GeoTest] = field(default_factory=list)
    plan_2025: dict[str, float] | None = None
    journeys: bool = False
    journey_people: int = 2_000_000

    def __post_init__(self):
        for c, (start, end) in self.channel_off.items():
            _check_window(start, end, f"channel_off {c}")
        for c, s in self.spend_scale.items():
            _check_scale(s, f"spend_scale {c}")
        for c, v in (self.plan_2025 or {}).items():
            if not (math.isfinite(v) and v >= 0):
                raise ValueError(f"plan_2025 {c}: {v!r}, expected a finite R$ amount >= 0")


def load_experiments(path: Path = EXPERIMENTS) -> list[GeoTest]:
    """The geo tests of configs/experiments.yaml (written by r/design_tests.R,
    ruling R6): treated UFs, dates and scale of each test. Controls, buffer and
    the draw rule stay in the file for the estimators; they do not change the
    world."""
    with open(path, encoding="utf-8") as f:
        raw = yaml.safe_load(f)
    return [GeoTest(t["test_id"], t["channel"], [str(u) for u in t["ufs"]], str(t["start"]), str(t["end"]),
                    float(t["scale"])) for t in raw["tests"]]
