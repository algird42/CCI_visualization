"""CCI visualization pipeline: loaders, cell-type vocabulary, CCI helpers."""
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
RAW = ROOT / "data" / "raw"
PROCESSED = ROOT / "data" / "processed"
