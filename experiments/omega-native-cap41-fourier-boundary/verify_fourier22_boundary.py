"""Check the Fourier relaxation's exact 22-station onset and native gap."""
from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path
import sys

if not __debug__ or len(sys.argv) != 2:
    raise SystemExit("Use python3 -I -B verify_fourier22_boundary.py stationary-cap41-native.py")
directory = Path(__file__).resolve().parent
kernel = Path(sys.argv[1]).resolve()
prior = directory / "verify_small_window.py"
sys.argv = [str(prior), str(kernel)]
small = run_path(str(prior))

base, nodes, normal = small["r"], small["zeros"], small["normal"]
lo, hi = Q("5.57e-11"), Q("5.58e-11")
assert small["ramp"].lo/(2*hi) > Q(2, 41)*small["weighted_norm"]
assert base["pairing"](normal, lo, lo).hi < 0
assert base["pairing"](normal, hi, hi).lo > 0
cross_left = Q("5.574e-11")
cross_right = Q("5.576e-11")
assert base["pairing"](normal, cross_left, cross_left).hi < 0
assert base["pairing"](normal, cross_right, cross_right).lo > 0

def weights(points):
    inverse, perturbation, _ = base["inverse_enclosure"](points)
    return base["fourier_weights"](inverse, perturbation, lo, hi)

face = weights(nodes)
assert min(weight.lo for weight in face) > Q(7, 100)
assert sum(weight.hi for weight in face)*hi/(41*base["M"].lo) < Q(1, 10**8)
order41 = [i for i, q in enumerate(nodes) if q.denominator == 41]
assert [nodes[i] for i in order41] == [Q(h, 41) for h in (1, 3, 7)]
assert sum(face[i].lo for i in order41) > 98
print(f"The 22-station Fourier relaxation first matches at its unique facet root in ({cross_left}, {cross_right}).")

# A freshly added node off the facet covers an explicit right-hand interval.
q = Q(1, 22)
assert q not in nodes and q in small["frequencies"]
extended = weights((*nodes, q))
assert min(weight.lo for weight in extended[:-1]) > 0
assert sum(max(weight.hi, 0) for weight in extended)*hi/(41*base["M"].lo) < 1
print(f"Additional node {q} gives a matching law from the root through {hi}.")

# The same binary block construction remains available at the new right endpoint.
delta = hi/41
I, log, cusp = base["I"], base["log"], base["cusp"]
assert 20*delta < Q(1, 250) and Q(1, 40)-4*delta > 0
assert (log(I(1/delta))/2-cusp-(log(I(20))+1)/2-80*delta).lo > 0
assert log(I(1/delta)).lo > 1
assert 41*delta*(log(I(1/delta)).hi/2+2*delta)/(2*base["M"].lo) < 1
