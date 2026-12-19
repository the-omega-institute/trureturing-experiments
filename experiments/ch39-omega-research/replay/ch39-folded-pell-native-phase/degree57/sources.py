"""Paths shared by the degree-57 replays."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
DEGREE56 = HERE.parent / "degree56"
DEGREE54_INPUTS = HERE.parent / "degree54" / "inputs"
MODEL = DEGREE54_INPUTS / "positive" / "inputs" / "model"
PINNED = MODEL / "pinned.lean"
TRACE_SOURCE = MODEL / "u1_chart.py"
PROJECTIVE_SOURCE = DEGREE54_INPUTS / "bounds" / "inputs" / "r643-c46-independent" / "exact_c46.py"
INTERVAL_SOURCE = DEGREE54_INPUTS / "bounds" / "inputs" / "interval.py"
POSITIVE_56 = DEGREE56 / "inputs" / "positive.json"
UNIFORM_56 = DEGREE56 / "inputs" / "uniform.json"
RANKING_57 = HERE / "expected-ranking.json"

sys.path.insert(0, str(DEGREE56))
