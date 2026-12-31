"""Exact 22-station separation close to zero span at cap 41."""
from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path
import sys

root = Path(__file__).resolve().parent
if not __debug__ or len(sys.argv) != 2:
    raise SystemExit("Use python3 -I -B verify_small_window.py stationary-cap41-native.py")
kernel = Path(sys.argv[1]).resolve()
prior = root / "verify.py"
sys.argv = [str(prior), str(kernel)]
r = run_path(str(prior))
I = r["I"]
cosine = r["cosine"]
log = r["log"]
zeros = tuple(map(Q, """1/41 1/14 3/41 2/17 3/25 1/6 7/41 3/14 8/37 6/23
5/19 4/13 9/29 5/14 14/39 2/5 15/37 14/31 5/11 1/2""".split()))
frequencies = r["frequencies"][1:]
assert len(zeros) == 20 and all(q in frequencies for q in zeros)
assert zeros[0] == frequencies[0] and zeros[-1] == frequencies[-1]
assert all(frequencies.index(b) - frequencies.index(a) == 1
           for a, b in zip(zeros[1:-1:2], zeros[2:-1:2], strict=True))
# The exact factors give zero at each listed node. The other nodes are checked below.
polynomial = [I(-1), I(1)]
for node in zeros:
    polynomial = r["multiply_linear"](polynomial, -cosine(node), 1)
normal = [-a for a in polynomial[1:]]
slope = -sum((j * a for j, a in enumerate(normal, 1)), I(0))
assert slope.lo > 0
normal = [a / slope for a in normal]
assert len(normal) == 21
assert min(r["separator_lower"](normal, q) for q in frequencies if q not in zeros) > 0

cap = 41
upper = Q("5.5e-11")
delta = upper / cap
weighted_norm = sum(j*j*r["abs_upper"](a) for j,a in enumerate(normal,1))
ramp = -sum((j*a for j,a in enumerate(normal,1)),I(0))
assert ramp.lo > 0 and ramp.lo/(2*upper)>Q(2,cap)*weighted_norm
value = r["pairing"](normal,upper,upper)
assert value.hi < 0
print(f"Every stationary native 22-station Gram is excluded for 0 < T <= {upper}.")

# Quantitative version of the existing period-cap binary circular-block construction.
# Increasing concavity of the deficit sequence is implied by the pinned cusp.
assert 20 == cap//2 and 20*delta < Q(1,250)
assert Q(1,40)-4*delta > 0
assert (log(I(1/delta))/2-r["cusp"]-(log(I(20))+1)/2-80*delta).lo > 0
assert log(I(1/delta)).lo > 1
assert cap*delta*(log(I(1/delta)).hi/2+2*delta)/(2*r["M"].lo) < 1
print(f"The 20 circular-block cycles match 21 stations for 0 < T <= {upper}.")
