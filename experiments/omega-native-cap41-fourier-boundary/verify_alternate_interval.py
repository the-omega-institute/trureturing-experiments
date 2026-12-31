"""Check a closed matching interval for an already guard-verified alternate table."""
from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path
import sys

if not __debug__ or len(sys.argv) != 3:
    raise SystemExit("Use python3 -I -B verify_alternate_interval.py verify_alternate_table.py stationary-cap41-native.py")
verifier, kernel = (Path(file).resolve() for file in sys.argv[1:])
sys.argv = [str(verifier),str(kernel)]
result = run_path(str(verifier))
base = result["base"]
lo, hi = Q("0.000715"), Q("0.000725")
weights = [base["pairing"](row, lo, hi) for row in result["inverse"]]
mass = sum(w.hi for w in weights)*hi/(41*base["M"].lo)
assert min(w.lo for w in weights) > Q(3, 10_000)
assert mass < Q(1, 50)
print(f"Exact 23-station match across [{lo}, {hi}] on the same alternate table.")
