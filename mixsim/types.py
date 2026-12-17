"""Small shared types."""
from __future__ import annotations

from dataclasses import dataclass


@dataclass
class Truth:
    """A true quantity and its Monte Carlo standard error over reps."""

    value: float
    mcse: float
