"""Interventions on the world: channels switched off, spend scaled, geo tests, 2025 plans."""
from __future__ import annotations

from dataclasses import dataclass, field


@dataclass
class GeoTest:
    """A geo experiment: `channel` spend times `scale` in `ufs` for weeks start..end.

    Dates are inclusive week Mondays (ISO strings). `scale=0` switches the channel
    off, `scale=1.5` is +50%. For search_brand the scale applies to the share of
    brand queries that show the paid ad, which cannot exceed 1.
    """

    test_id: str
    channel: str
    ufs: list[str]
    start: str
    end: str
    scale: float


@dataclass
class Interventions:
    """What `simulate` changes relative to the media team's plan.

    - `channel_off`: channel to (start, end), spend is zero in those weeks in every UF.
    - `spend_scale`: channel to factor applied to its spend in every week and UF.
    - `geo_tests`: experiments applied on top (see `GeoTest`).
    - `plan_2025`: channel to total 2025 spend in R$, replacing the team's 2025 budget.
      Brand search has no budget (spend is CPC x clicks): its ad coverage in 2025
      scales by plan / nominal 2025 budget, so its realised spend is near the plan.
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
