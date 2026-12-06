"""Exact full ordered-clock and intermediate-marginal ambiguity certificates."""

from collections import Counter, defaultdict
from itertools import product

from flint import fmpz_mat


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


def ambiguity_dimension(edges):
    incidences = defaultdict(list)
    for i, (u, v, clock) in enumerate(edges):
        for label in (("first", u), ("second", v), ("clock", clock)):
            incidences[label].append(i)
    remaining = set(range(len(edges)))
    while True:
        singleton_columns = set()
        for columns in incidences.values():
            active = remaining.intersection(columns)
            if len(active) == 1:
                singleton_columns.update(active)
        if not singleton_columns:
            break
        remaining -= singleton_columns
    ordered = sorted(remaining)
    rows = [[int(j in row) for j in ordered] for row in incidences.values()
            if remaining.intersection(row)]
    rank = fmpz_mat(rows).rank() if ordered else 0
    return len(ordered), len(ordered)-rank


histogram = Counter()
for i, target in enumerate(gates):
    edges = acute_edges(target)
    remaining, nullity = ambiguity_dimension(edges)
    histogram[nullity] += 1
    if i == 0:
        assert len(edges) == 452
        assert len({clock for _, _, clock in edges}) == 394
        assert remaining == 84 and nullity == 14
assert histogram == {0:20, 12:2, 13:12, 14:12, 15:2, 16:6, 17:6, 19:4}


def path_data(words):
    paths = []
    clocks = []
    for word in words:
        state = probe
        prefix = gates[word[0]]
        path, values = [], []
        for step, index in enumerate(word):
            next_state = apply(gates[index], state)
            overlap = dot(state, next_state)
            assert 0 < overlap < 310
            values.append(overlap)
            path.append(next_state)
            if step:
                prefix = compose(gates[index], prefix)
            state = next_state
        assert prefix == gates[0]
        paths.append(tuple(path))
        clocks.append(tuple(values))
    return paths, clocks


first_paths, first_clocks = path_data(((0,31,32), (31,32,0), (32,48,31)))
second_paths, second_clocks = path_data(((0,32,31), (31,40,32), (32,31,0)))
for tick in range(3):
    assert Counter(path[tick] for path in first_paths) == Counter(
        path[tick] for path in second_paths)
assert Counter(first_clocks) == Counter(second_clocks)
assert Counter(first_paths) != Counter(second_paths)
print("Ordered-clock ambiguity kernel histogram:", sorted(histogram.items()))
print("Six strictly acute paths: same full ordered clock law and all state marginals.")

# Universal ten-pair phase completion of the remaining kernel.
from flint import arb, ctx, fmpq, nmod_mat
from math import isqrt

pairs = [(1047,343), (1379,65), (1098,1383), (748,649), (241,1264),
         (918,480), (1231,1062), (1081,1228), (1321,1342), (1270,542)]
modulus = 1402
prime = 12619
root = 512
assert all(prime % j for j in range(2, isqrt(prime)+1))
assert pow(root, modulus, prime) == 1
assert pow(root, modulus//2, prime) != 1 and pow(root, 2, prime) != 1
powers = [pow(root, k, prime) for k in range(modulus)]
reference = (37,50,-39,-33)
assert dot(reference, reference) == 6479
scale = 2**18
ctx.prec = 100
cosine_values, sine_values = [], []
for k in range(modulus):
    theta = 2*arb.pi()*k/modulus
    co, si = theta.cos()*scale, theta.sin()*scale
    co_integer, si_integer = round(float(co)), round(float(si))
    assert abs(co-co_integer) < 1 and abs(si-si_integer) < 1
    cosine_values.append(co_integer)
    sine_values.append(si_integer)


def positive_definite(matrix):
    a = [[fmpq(matrix[i,j]) for j in range(matrix.ncols())]
         for i in range(matrix.nrows())]
    for k in range(len(a)):
        pivot = a[k][k]
        if pivot <= 0:
            return False
        for i in range(k+1, len(a)):
            for j in range(k+1, len(a)):
                a[i][j] -= a[i][k]*a[k][j]/pivot
    return True


certified_targets = 0
for target in gates:
    edges = acute_edges(target)
    incidences = defaultdict(list)
    for i, (u, v, clock) in enumerate(edges):
        for key in (("first",u), ("second",v), ("clock",clock)):
            incidences[key].append(i)
    remaining = set(range(len(edges)))
    while True:
        removed = set()
        for columns in incidences.values():
            active = remaining.intersection(columns)
            if len(active) == 1:
                removed.update(active)
        if not removed:
            break
        remaining -= removed
    columns = sorted(remaining)
    if not columns:
        continue
    rows = [[int(j in row) for j in columns] for row in incidences.values()
            if remaining.intersection(row)]
    basis, dimension = fmpz_mat(rows).nullspace()
    if not dimension:
        continue
    basis = fmpz_mat([[basis[i,j] for j in range(dimension)]
                     for i in range(len(columns))])
    labels = [
        (abs(dot(reference, apply(edges[j][0], probe))),
         abs(dot(reference, apply(edges[j][1], probe))))
        for j in columns
    ]
    phase_modular = []
    phase_integer = []
    for r,s in pairs:
        exponents = [(r*x+s*y) % modulus for x,y in labels]
        phase_modular.append([(powers[k]+powers[-k % modulus]) % prime for k in exponents])
        phase_modular.append([(powers[k]-powers[-k % modulus]) % prime for k in exponents])
        phase_integer.append([cosine_values[k] for k in exponents])
        phase_integer.append([sine_values[k] for k in exponents])
    assert nmod_mat(rows+phase_modular, prime).rank() == len(columns)
    projected = fmpz_mat(phase_integer)*basis
    difference = 8192*(projected.transpose()*projected) - (
        len(pairs)*scale**2*(basis.transpose()*basis))
    assert positive_definite(difference)
    assert 2*len(columns)*10000**2 < scale**2
    assert 8192*101**2 < 100000000
    certified_targets += 1
assert certified_targets == 44
print("Ten common joint phase pairs: exact rank and singular lower bound 0.01 on all nonzero kernels.")

# A combined stability certificate even when the three base laws are noisy.
# The numerical factor proposes an integer certificate. The residual uses
# exact int64 Gram multiplication and arbitrary precision integer products.
import numpy as np

scale = 2**22
factor_scale = 2**36
denominator = factor_scale**2
cosine_values, sine_values = [], []
for k in range(modulus):
    theta = 2*arb.pi()*k/modulus
    co, si = theta.cos()*scale, theta.sin()*scale
    co_integer, si_integer = round(float(co)), round(float(si))
    assert abs(co-co_integer) < 1 and abs(si-si_integer) < 1
    cosine_values.append(co_integer)
    sine_values.append(si_integer)
cosine_values = np.array(cosine_values, dtype=np.int64)
sine_values = np.array(sine_values, dtype=np.int64)
pair_array = np.array(pairs, dtype=np.int64)
for target in gates:
    edges = acute_edges(target)
    dimension = len(edges)
    incidences = defaultdict(list)
    for i, (u, v, clock) in enumerate(edges):
        for key in (("first",u), ("second",v), ("clock",clock)):
            incidences[key].append(i)
    incidence = np.array([[int(j in row) for j in range(dimension)]
                          for row in incidences.values()], dtype=np.int64)
    labels = np.array([
        (abs(dot(reference,apply(u,probe))), abs(dot(reference,apply(v,probe))))
        for u,v,_ in edges
    ], dtype=np.int64)
    exponents = (pair_array@labels.T) % modulus
    integer_phase = np.concatenate((cosine_values[exponents], sine_values[exponents]))
    assert len(incidence)*scale**2 + 20*int(np.max(np.abs(integer_phase)))**2 < 2**63
    gram = (incidence.T@incidence)*scale**2 + integer_phase.T@integer_phase
    numerical_factor = np.linalg.cholesky(
        gram.astype(float)/scale**2 - np.eye(dimension)/2**19)
    integer_factor = fmpz_mat(np.rint(numerical_factor*factor_scale).astype(np.int64).tolist())
    factor_gram = integer_factor*integer_factor.transpose()
    residual = (denominator//scale**2)*fmpz_mat(gram.tolist()) - factor_gram
    for i in range(dimension):
        residual[i,i] -= denominator//2**19
    row_bound = max(sum(abs(residual[i,j]) for j in range(dimension))
                    for i in range(dimension))
    assert row_bound*2**21 < denominator
    # Lower singular value > sqrt(2^-19-2^-21) minus the phase
    # quantization error, which is below 1/10000.
    assert 20*dimension*10000**2 < scale**2
    assert 3*10000**2 > 2**21*11**2
print("All 64 combined noisy-law matrices: singular lower bound 0.001.")
