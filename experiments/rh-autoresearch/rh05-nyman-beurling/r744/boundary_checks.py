"""Exact boundary regressions for original-prefix Abel and strict infinite grids."""
from fractions import Fraction as Q
from pathlib import Path
import hashlib, json
checks = 0
def ck(p):
    global checks
    assert p
    checks += 1
# Original prefixes may have opposite endpoint signs, even on a singleton.
K, L, q = 1, 2, Q(2, 3)
X = [0, -1, 1]
g = lambda n: n*q**n
lhs = sum((X[n]-X[n-1])*g(n) for n in range(K+1, L+1))
ck(lhs == 2*g(2))
ck(lhs > 2*g(2)-g(2))
# A tied peak must not produce a strict-variation assertion.
ck(g(2) == g(3))
for K, L in [(1,2), (1,3), (2,6), (4,9)]:
    for q in [Q(1,10), Q(1,2), Q(2,3), Q(5,6), Q(99,100)]:
        vals = [n*q**n for n in range(K+1,L+1)]
        variation = vals[0]+vals[-1]+sum(abs(a-b) for a,b in zip(vals, vals[1:]))
        ck(variation == 2*max(vals))
        ck(variation <= 2*L)
# For j=J-k, k>=1, the endpoint-excluding infinite sum is T^p*q/(1-q).
for J in [-3, 0, 2]:
    T = Q(2)**J
    for p in [1,2,3]:
        q = Q(1,2)**p
        complete = T**p*q/(1-q)
        finite = sum(T**p*q**k for k in range(1,8))
        remainder = T**p*q**8/(1-q)
        ck(finite+remainder == complete)
        ck(T**p/(1-q) == complete+T**p)
# Equality B-rho=0 already rules out a strictly negative upper certificate.
for B, rho in [(Q(1),Q(1)), (Q(2),Q(1))]:
    ck(B-rho >= 0)
    for u in [-rho, 0, rho]: ck(B-u >= 0)
out = {'program_sha256': hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
       'checks': checks, 'strict_grid_includes_acquired_endpoint': False,
       'equality_stopping_threshold_blocks_strict_negativity': True,
       'Lean_acceptance_claimed': False}
Path(__file__).with_suffix('.json').write_text(json.dumps(out, indent=2)+'\n')
print('checks', checks)
