"""Replay the single-model scoring proposal against the Design 4 antigen targets."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "presentation-rank-support"))
from rerank import cli

if __name__ == "__main__":
    cli(HERE)
