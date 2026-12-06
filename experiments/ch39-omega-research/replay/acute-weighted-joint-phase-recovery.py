"""Exact weighted full-law stability for the information-minimal ten joint pairs."""

from collections import defaultdict
from itertools import product

from flint import arb, ctx, fmpz_mat
import numpy as np


def mul(q, p):
    a, b, c, d = q
    e, f, g, h = p
    return (a*e-b*f-c*g-d*h, a*f+b*e+c*h-d*g,
            a*g-b*h+c*e+d*f, a*h+b*g-c*f+d*e)


def bar(q):
    return q[0], -q[1], -q[2], -q[3]


def canonical_pair(a, b):
    sign = 1 if next(x for x in a if x) > 0 else -1
    return tuple(sign*x for x in a), tuple(sign*x for x in b)


def compose(g, h):
    a = mul(g[0], h[0])
    b = mul(g[1], h[1])
    assert all(x % 2 == 0 for x in a+b)
    return canonical_pair(tuple(x//2 for x in a), tuple(x//2 for x in b))


def inverse(g):
    return canonical_pair(bar(g[0]), bar(g[1]))


def apply(g, q):
    result = mul(mul(g[0], q), bar(g[1]))
    assert all(x % 4 == 0 for x in result)
    return tuple(x//4 for x in result)


def dot(q, p):
    return sum(a*b for a, b in zip(q, p))


trigrams = [(1,) + sign for sign in product((-1, 1), repeat=3)]
gates = list(product(trigrams, repeat=2))
gate_set = set(gates)
probe = (1, 2, 4, 17)
assert dot(probe, probe) == 310


def acute_edges(target):
    first = gates
    second = {compose(inverse(g), target) for g in gates}
    end = apply(target, probe)
    states = {g: apply(g, probe) for g in set(first) | second}
    edges = []
    for u in first:
        for v in sorted(second):
            if compose(v, inverse(u)) not in gate_set:
                continue
            a, b = states[u], states[v]
            clock = dot(probe, a), dot(a, b), dot(b, end)
            if all(0 < d < 310 for d in clock):
                edges.append((u, v, clock))
    return edges


reference = (37,50,-39,-33)
modulus = 1402
pairs = np.array([(1047,343),(1379,65),(1098,1383),(748,649),(241,1264),
                  (918,480),(1231,1062),(1081,1228),(1321,1342),(1270,542)],
                 dtype=np.int64)
S, Q = 2**22, 2**40
ctx.prec = 100
cosines, sines = [], []
for k in range(modulus):
    theta = 2*arb.pi()*k/modulus
    si, co = theta.sin_cos()
    co, si = co*S, si*S
    c, s = round(float(co)), round(float(si))
    assert abs(co-c) < 1 and abs(si-s) < 1
    cosines.append(c)
    sines.append(s)
cosines, sines = np.array(cosines, dtype=np.int64), np.array(sines, dtype=np.int64)

# Each weighted map [alpha*D; P] has the same ten phase pairs but
# measures the stacked base-law discrepancy in a weighted Euclidean norm.
# The exact certificate proves separately a gain for alpha=32 and 64.
settings = ((32, 9, 8192, 33), (64, 23, 16384, 37))
for target, gate in enumerate(gates):
    edges = acute_edges(gate)
    n = len(edges)
    incidences = defaultdict(list)
    for j, (u,v,clock) in enumerate(edges):
        for key in ((0,u),(1,v),(2,clock)):
            incidences[key].append(j)
    incidence = np.zeros((len(incidences),n), dtype=np.int64)
    for i, row in enumerate(incidences.values()):
        incidence[i,row] = 1
    base_gram = incidence.T@incidence
    assert np.max(base_gram) <= 3
    labels = np.array([(abs(dot(reference,apply(u,probe))),
                        abs(dot(reference,apply(v,probe)))) for u,v,_ in edges], dtype=np.int64)
    exponents = (pairs@labels.T) % modulus
    phase = np.concatenate((cosines[exponents],sines[exponents]))
    phase_gram = phase.T@phase
    assert 3*64**2*S**2+20*(S+1)**2 < 2**63
    for alpha, numerator, denominator, lower_milli in settings:
        gram = alpha**2*S**2*base_gram+phase_gram
        factor = np.linalg.cholesky(gram.astype(float)/S**2-np.eye(n)*numerator/denominator)
        C = fmpz_mat(np.rint(factor*Q).astype(np.int64).tolist())
        residual = (Q**2//S**2)*fmpz_mat(gram.tolist())-C*C.transpose()
        offset = Q**2*numerator//denominator
        assert offset*denominator == Q**2*numerator
        for i in range(n):
            residual[i,i] -= offset
        assert max(sum(abs(residual[i,j]) for j in range(n)) for i in range(n))*2**20 < Q**2
        lower = (arb(numerator)/denominator-arb(1)/2**20).sqrt()-arb(20*n).sqrt()/S
        assert lower > arb(lower_milli)/1000
    print(f"target {target}: both weighted Gram certificates passed", flush=True)

assert arb(37)/1000-2*arb(5400).sqrt()*arb(100)/500000 > arb(1)/140
print("Uniform full-map gain >.033 for alpha=32 and >.037 for alpha=64.")
print("At H_gap=100, w<=1/500000, alpha=64 actual gain >1/140.")
