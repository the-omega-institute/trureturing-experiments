"""Exact finite Fourier certificate for both acute intermediate marginals."""

from collections import Counter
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


# Each target has at most 44 active intermediate signed states. The absolute
# calibrated scalar labels separate them individually in both prefix blocks.
reference = (37, 50, -39, -33)
assert dot(reference, reference) == 6479
modulus = 1402
supports = set()
counts = [Counter(), Counter()]
for target in gates:
    edges = acute_edges(target)
    for slot in (0, 1):
        states = {apply(edge[slot], probe) for edge in edges}
        labels = tuple(sorted(abs(dot(reference, state)) for state in states))
        assert len(set(labels)) == len(states)
        assert all(0 < label < modulus for label in labels)
        counts[slot][len(labels)] += 1
        supports.add(labels)
assert counts == [Counter({44:46, 43:16, 42:2})]*2
assert len(supports) == 83

frequencies = (9, 41, 67, 72, 73, 138, 139, 163, 216, 277, 328,
               334, 405, 415, 418, 424, 429, 470, 492, 532, 573, 593)
assert len(frequencies) == 22
S, Q = 2**18, 2**32
ctx.prec = 100
cosines, sines = [], []
for k in range(modulus):
    angle = 2*arb.pi()*k/modulus
    co = angle.cos()*S
    si = angle.sin()*S
    c, s = round(float(co)), round(float(si))
    assert abs(co-c) < 1 and abs(si-s) < 1
    cosines.append(c)
    sines.append(s)

# The floating factor is only a proposal. The integer residual certificate
# proves the Gram lower bound for each of the 83 distinct supports.
for support in sorted(supports):
    n = len(support)
    rows = [[S]*n]
    for values in (cosines, sines):
        for k in frequencies:
            rows.append([values[k*x % modulus] for x in support])
    A = fmpz_mat(rows)
    gram = A.transpose()*A
    candidate = np.array([[int(gram[i,j])/S**2 for j in range(n)] for i in range(n)])
    factor = np.linalg.cholesky(candidate-np.eye(n)/256)
    C = fmpz_mat([[round(float(factor[i,j])*Q) for j in range(n)] for i in range(n)])
    residual = (Q**2//S**2)*gram-C*C.transpose()
    for i in range(n):
        row_sum = sum(abs(int(residual[i,j])-(Q**2//256 if i == j else 0))
                      for j in range(n))
        assert row_sum < Q**2//2**20

# Ideal lower gain is sqrt(1/256-1/2^20)-44/S > 3/50.
assert (arb(1)/256-arb(1)/2**20).sqrt()-arb(44)/S > arb(3)/50
print('All 64 terminal labels, both marginals:', counts)
print('83 distinct supports; 22 complex frequencies with mass row; certified ideal gain > 3/50.')
