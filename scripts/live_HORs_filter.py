#!/usr/bin/env python3
"""Compatibility wrapper; prefer the installed stv command for full pipelines."""
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from stv.compat import main

if __name__ == "__main__":
    main("live_HORs_filter")
