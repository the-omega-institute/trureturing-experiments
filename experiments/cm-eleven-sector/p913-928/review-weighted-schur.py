"""Independent exact diagnostics for the R253 weighted Schur reduction; no Lean claim."""
from fractions import Fraction as F
from itertools import product
from math import isqrt
from pathlib import Path
import hashlib
import json
import random

B = Path(__file__).parent
assertions = 0

def check(p):
    global assertions
    assertions += 1
    assert p

def ceil_sqrt(n):
    k = isqrt(n)
    return k + (k*k < n)

def bounds(R):
    n = len(R)
    S = [[sum(R[i][k]*R[k][j] for k in range(n)) for j in range(n)] for i in range(n)]
    w = [max(1, ceil_sqrt(S[i][i])) for i in range(n)]
    U = [[2*abs(S[i][j]) for j in range(n)] for i in range(n)]
    sums = [sum(U[i][j]*w[j] for j in range(n)) for i in range(n)]
    b0 = max(map(sum, U), default=0)
    bw = max(((sums[i]+w[i]-1)//w[i] for i in range(n)), default=0)
    return S, U, w, b0, bw

worse = better = 0
first_worse = first_better = None
matrices = 0
for a, b, c in product(range(-6, 7), repeat=3):
    R = [[a, b], [b, c]]
    S, U, w, b0, bw = bounds(R)
    matrices += 1
    check(all(v > 0 for v in w))
    for bound in [b0, bw, min(b0, bw)]:
        t = F(bound, 2)
        # Exact PSD criterion for t I - R^2 verifies the spectral upper bound.
        check(t >= S[0][0] and t >= S[1][1])
        check((t-S[0][0])*(t-S[1][1]) >= S[0][1]**2)
    if bw > b0:
        worse += 1
        first_worse = first_worse or dict(R=R, S=S, weights=w, B0=b0, Bw=bw)
    if bw < b0:
        better += 1
        first_better = first_better or dict(R=R, S=S, weights=w, B0=b0, Bw=bw)

rng = random.Random(253)
for trial in range(500):
    n = rng.randrange(1, 7)
    R = [[0]*n for _ in range(n)]
    for i in range(n):
        for j in range(i, n):
            R[i][j] = R[j][i] = rng.randrange(-10, 11)
    S, U, w, b0, bw = bounds(R)
    x = [F(rng.randrange(-20, 21), rng.randrange(1, 8)) for _ in range(n)]
    y = [F(rng.randrange(-20, 21), rng.randrange(1, 8)) for _ in range(n)]
    left = sum(F(U[i][j])*abs(y[i])*abs(x[j]) for i in range(n) for j in range(n))
    young = sum(F(U[i][j], 2)*(F(w[j], w[i])*y[i]**2+F(w[i], w[j])*x[j]**2)
                for i in range(n) for j in range(n))
    check(left <= young)
    # Checks the exact double-sum reindexing, including both weights.
    check(young == sum(F(sum(U[i][j]*w[j] for j in range(n)), 2*w[i])*(x[i]**2+y[i]**2)
                       for i in range(n)))
    check(young <= F(bw, 2)*sum(z*z for z in x+y))
    for i in range(n):
        for j in range(n):
            check(2*w[i]*w[j]*abs(x[j])*abs(y[i]) <=
                  w[j]**2*y[i]**2+w[i]**2*x[j]**2)

# Native accumulation audit on genuinely complex Hermitian matrices.
def cadd(a, b):
    return (a[0]+b[0], a[1]+b[1])

def cmul(a, b):
    return (a[0]*b[0]-a[1]*b[1], a[0]*b[1]+a[1]*b[0])

def chord(z):
    x, y = sorted(map(abs, z), reverse=True)
    if 12*y <= 5*x:
        v = F(2*x)+F(2*y, 5)
    elif 4*y <= 3*x:
        v = F(7*x+4*y, 4)
    else:
        v = F(53*x+46*y, 35)
    return (v.numerator+v.denominator-1)//v.denominator

for trial in range(300):
    n = rng.randrange(1, 8)
    R = [[(0, 0)]*n for _ in range(n)]
    for i in range(n):
        for j in range(i, n):
            re = rng.randrange(-10, 11)
            im = 0 if i == j else rng.randrange(-10, 11)
            R[i][j], R[j][i] = (re, im), (re, -im)
    S = [[(0, 0)]*n for _ in range(n)]
    for i in range(n):
        for j in range(n):
            for k in range(n):
                S[i][j] = cadd(S[i][j], cmul(R[i][k], R[k][j]))
    weights = [max(1, ceil_sqrt(S[i][i][0])) for i in range(n)]
    for i in range(n):
        check(S[i][i] == (sum(re*re+im*im for re, im in R[i]), 0))
    U = [[chord(z) for z in row] for row in S]
    rows, weighted = [0]*n, [0]*n
    for i in range(n):
        for j in range(i, n):
            up = U[i][j]
            check(up >= 0 and up*up >= 4*(S[i][j][0]**2+S[i][j][1]**2))
            rows[i] += up
            weighted[i] += up*weights[j]
            if i != j:
                rows[j] += up
                weighted[j] += up*weights[i]
    check(rows == list(map(sum, U)))
    check(weighted == [sum(U[i][j]*weights[j] for j in range(n)) for i in range(n)])
    bw = max((weighted[i]+weights[i]-1)//weights[i] for i in range(n))
    for i in range(n):
        check(weighted[i] <= bw*weights[i])

counter_R = [[1, 1, 1], [1, 0, 0], [1, 0, -1]]
counter_S, counter_U, counter_w, counter_b0, counter_bw = bounds(counter_R)
check(counter_S == [[3, 1, 0], [1, 1, 1], [0, 1, 2]])
check(counter_w == [2, 1, 2] and counter_b0 == 8 and counter_bw == 10)

# Scalar gate, exact leastness, and same-input monotonicity.
gate_cases = 0
for W, H, B0, Bw in product(range(1, 5), range(25), range(18), range(18)):
    Beff = min(B0, Bw)
    roots = []
    for bound in [B0, Beff]:
        J = ceil_sqrt(2*bound*W*W)
        k = ceil_sqrt((H+J+1)//2)
        d = 2*k*k-H
        check(d >= 0 and d*d >= 2*bound*W*W)
        if k:
            previous = 2*(k-1)**2-H
            check(previous < 0 or previous*previous < 2*bound*W*W)
        roots.append(k)
    check(roots[1] <= roots[0])
    staged_r = ceil_sqrt((B0+1)//2)
    staged_k = ceil_sqrt((2*W*staged_r+H+1)//2)
    check(roots[0] <= staged_k)
    gate_cases += 1

# Sharp scalar equality for the weighted theorem; zero row and indefinite R are allowed.
for a in range(-20, 21):
    S, U, w, b0, bw = bounds([[a]])
    check(F(min(b0, bw), 2) == a*a)
check(bounds([[0, 0], [0, 0]])[2] == [1, 1])
check(bounds([[0, 1], [1, 0]])[0] == [[1, 0], [0, 1]])

sources = [Path('/Users/macstudio/omega/trureturing/.lake/packages/mathlib/Mathlib/Analysis/CStarAlgebra/Matrix.lean'),
           Path('/Users/macstudio/omega/trureturing/.lake/packages/mathlib/Mathlib/Analysis/InnerProductSpace/LinearMap.lean'),
           Path('/Users/macstudio/omega/trureturing/.lake/packages/mathlib/Mathlib/LinearAlgebra/Matrix/Hermitian.lean')]
report = dict(status='pass', assertions=assertions, exact_two_by_two_matrices=matrices,
              weighted_bound_worse=worse, weighted_bound_better=better,
              first_worse=first_worse, first_better=first_better,
              rational_bilinear_trials=500, complex_native_accumulation_trials=300,
              prescribed_weight_counterexample=dict(R=counter_R, S=counter_S, weights=counter_w,
                                                   B0=counter_b0, Bw=counter_bw),
              scalar_gate_cases=gate_cases,
              audited_implementation_sha256={name:hashlib.sha256((B/name).read_bytes()).hexdigest()
                  for name in ['r253-fourth-power.cpp', 'r253-fourth-check.py']},
              source_sha256={str(p):hashlib.sha256(p.read_bytes()).hexdigest() for p in sources},
              proof_status='mathematical review with finite exact diagnostics; not Lean acceptance')
(B/'review-weighted-schur.json').write_text(json.dumps(report, indent=2)+'\n')
print(json.dumps(report, indent=2))
