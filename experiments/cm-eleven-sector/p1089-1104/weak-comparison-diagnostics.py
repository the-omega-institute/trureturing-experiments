"""Exact finite diagnostics for the weak symmetric comparison theorem.

Principal minors use a separate Leibniz determinant, not Schur elimination.
These supporting computations do not replace the general proof or Lean.
"""
from pathlib import Path
from fractions import Fraction as F
from itertools import combinations, permutations, product
from math import gcd, lcm
import hashlib, json, random, time

B = Path(__file__).parent
assertions = 0
def check(value):
    global assertions
    assertions += 1
    assert value

def action(a, x):
    return [sum((u*v for u, v in zip(row, x)), F()) for row in a]

def quadratic(a, x):
    return sum((u*v for u, v in zip(x, action(a, x))), F())

def det(a):
    n = len(a)
    total = F()
    for p in permutations(range(n)):
        sign = (-1)**sum(p[i] > p[j] for i in range(n) for j in range(i+1, n))
        value = F(sign)
        for i in range(n):
            value *= a[i][p[i]]
        total += value
    return total

def minors_psd(a):
    return all(det([[a[i][j] for j in ix] for i in ix]) >= 0
               for k in range(1, len(a)+1) for ix in combinations(range(len(a)), k))

def rank(a):
    a = [list(row) for row in a]
    n = len(a); k = 0
    for col in range(n):
        pivot = next((i for i in range(k, n) if a[i][col]), None)
        if pivot is None:
            continue
        a[k], a[pivot] = a[pivot], a[k]
        div = a[k][col]; a[k] = [x/div for x in a[k]]
        for i in range(n):
            if i != k:
                mul = a[i][col]; a[i] = [u-mul*v for u, v in zip(a[i], a[k])]
        k += 1
    return k

def weights(a):
    """Return a rational positive weak witness, or reject an indefinite Z matrix."""
    n = len(a)
    if not n:
        return []
    pivot = a[0][0]; b = a[0][1:]
    if pivot < 0 or (pivot == 0 and any(b)):
        return None
    c = [row[1:] for row in a[1:]]
    if pivot == 0:
        v = weights(c)
        return None if v is None else [F(1)] + v
    s = [[c[i][j]-b[i]*b[j]/pivot for j in range(n-1)] for i in range(n-1)]
    v = weights(s)
    if v is None:
        return None
    first = -sum((u*x for u, x in zip(b, v)), F())/pivot if any(b) else F(1)
    return [first] + v

def components(a):
    todo = set(range(len(a))); groups = []
    while todo:
        group = {min(todo)}; todo -= group; queue = list(group)
        while queue:
            i = queue.pop()
            found = {j for j in todo if a[i][j] < 0}
            todo -= found; group |= found; queue.extend(found)
        groups.append(sorted(group))
    return groups

cases = accepted = singular = rejected = 0
def inspect(a):
    global cases, accepted, singular, rejected
    a = [[F(x) for x in row] for row in a]; n = len(a); cases += 1
    check(all(a[i][j] == a[j][i] and (i == j or a[i][j] <= 0)
              for i in range(n) for j in range(n)))
    psd = minors_psd(a); w = weights(a)
    check(psd == (w is not None))
    if w is None:
        rejected += 1
        return
    accepted += 1
    check(min(w) > 0)
    residual = action(a, w); check(min(residual) >= 0)
    # Clear all denominators, then divide by the common numerator gcd.
    scale = lcm(*(x.denominator for x in w))
    integers = [int(x*scale) for x in w]; common = gcd(*integers)
    integers = [x//common for x in integers]
    check(min(integers) > 0 and min(action(a, integers)) >= 0)
    groups = components(a); zero_groups = [g for g in groups if all(residual[i] == 0 for i in g)]
    nullity = n-rank(a); check(nullity == len(zero_groups))
    singular += nullity > 0
    for group in zero_groups:
        v = [w[i] if i in group else F() for i in range(n)]
        check(not any(action(a, v)))
    for x in [[F(2*i-n, i+1) for i in range(n)],
              [F((-1)**i*(i+2), i+1) for i in range(n)]]:
        potential = sum((residual[i]*x[i]*x[i]/w[i] for i in range(n)), F())
        graph = sum((-a[i][j]*w[i]*w[j]*(x[i]/w[i]-x[j]/w[j])**2
                     for i in range(n) for j in range(i+1, n)), F())
        check(quadratic(a, x) == potential+graph >= 0)

start = time.monotonic()
for n, diagonal_values, edge_values in [(1, range(-1, 5), range(1)),
                                       (2, range(-1, 5), range(4)),
                                       (3, range(5), range(4))]:
    edges = list(combinations(range(n), 2))
    for diagonal in product(diagonal_values, repeat=n):
        for values in product(edge_values, repeat=len(edges)):
            a = [[F() for _ in range(n)] for _ in range(n)]
            for i in range(n): a[i][i] = F(diagonal[i])
            for (i, j), value in zip(edges, values): a[i][j] = a[j][i] = -F(value)
            inspect(a)

rng = random.Random(280)
for _ in range(512):
    n = 4; a = [[F() for _ in range(n)] for _ in range(n)]
    for i in range(n): a[i][i] = F(rng.randrange(10), rng.randrange(1, 5))
    for i, j in combinations(range(n), 2): a[i][j] = a[j][i] = -F(rng.randrange(4), rng.randrange(1, 5))
    inspect(a)

# Explicit nonconstant singular kernel, a positive singleton, and an isolated zero.
mixed = [[4, -2, 0, 0], [-2, 1, 0, 0], [0, 0, 3, 0], [0, 0, 0, 0]]
inspect(mixed)
check(weights([[F(4), F(-2)], [F(-2), F(1)]]) == [F(1, 2), F(1)])
check(action([[F(4), F(-2)], [F(-2), F(1)]], [F(1), F(1)]) == [F(2), F(-1)])
positive = [[F(2), F(-1)], [F(-1), F(2)]]
check(action(positive, weights(positive)) == [F(0), F(3, 2)])
check(action(positive, [F(1), F(1)]) == [F(1), F(1)])
# The Z sign and symmetry hypotheses are essential to the equivalence.
non_z = [[F(1), F(2)], [F(2), F(1)]]
check(action(non_z, [F(1), F(1)]) == [F(3), F(3)] and quadratic(non_z, [F(1), F(-1)]) < 0)
non_symmetric = [[F(1), F(-4)], [F(0), F(1)]]
check(action(non_symmetric, [F(4), F(1)]) == [F(0), F(1)] and quadratic(non_symmetric, [F(1), F(1)]) < 0)
check(weights([[F(0), F(-1)], [F(-1), F(2)]]) is None)

report = dict(status='pass',cases=cases,psd_cases=accepted,singular_psd_cases=singular,
              indefinite_cases=rejected,exact_assertions=assertions,seconds=time.monotonic()-start,
              source_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
              independent_criterion='all principal minors via Leibniz determinants',
              native_5632_Schur_or_LDL_run=False,Lean_verified=False,external_executables_called=False)
(B/'weak-comparison-diagnostics.json').write_text(json.dumps(report,indent=2)+'\n')
print(json.dumps(report,indent=2))
