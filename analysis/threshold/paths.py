"""Paths shared by the TESS detection-statistic checks."""

from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
CACHE = ROOT / ".threshold-inputs"
OUT = ROOT / "checks/threshold"
SOURCES = ROOT / "sources"
