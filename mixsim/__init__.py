"""mixsim: semi-synthetic Brazilian retailer with IBGE anchors and a known truth."""
import os
from pathlib import Path

__version__ = "0.1.0"

# Generated data never default into the repo (it sits inside Google Drive).
MIX_DATA = Path(os.environ.get("MIX_DATA", Path.home() / "data" / "marketing-measurement"))
