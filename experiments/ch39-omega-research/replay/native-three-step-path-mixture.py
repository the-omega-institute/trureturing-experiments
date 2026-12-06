"""Exact signed Hurwitz three-step prefix graph and joint analyzer."""

from itertools import product
from fractions import Fraction


def mul(q, p):
    a, b, c, d = q
    e, f, g, h = p
    return (a*e-b*f-c*g-d*h, a*f+b*e+c*h-d*g,
            a*g-b*h+c*e+d*f, a*h+b*g-c*f+d*e)


def bar(q):
    return q[0], -q[1], -q[2], -q[3]


def projective(q):
    return q if next(x for x in q if x) > 0 else tuple(-x for x in q)


def pair_canon(a, b):
    sign = 1 if next(x for x in a if x) > 0 else -1
    return tuple(sign*x for x in a), tuple(sign*x for x in b)


def compose(g, h):
    a = mul(g[0], h[0])
    b = mul(g[1], h[1])
    assert all(x % 2 == 0 for x in a+b)
    return pair_canon(tuple(x//2 for x in a), tuple(x//2 for x in b))


def inverse(g):
    return pair_canon(bar(g[0]), bar(g[1]))


def apply(g, q):
    result = mul(mul(g[0], q), bar(g[1]))
    assert all(x % 4 == 0 for x in result)
    return tuple(x//4 for x in result)


trigrams = [(1,) + sign for sign in product((-1, 1), repeat=3)]
gates = list(product(trigrams, repeat=2))
gate_set = set(gates)


def prefix_graph(target):
    second = {compose(inverse(g), target) for g in gates}
    edges = {(u, v) for u in gates for v in second
             if compose(v, inverse(u)) in gate_set}
    return {u for u, _ in edges}, {v for _, v in edges}, edges


def connected(first, second, edges):
    adjacent = {('first', u): [] for u in first}
    adjacent.update({('second', v): [] for v in second})
    for u, v in edges:
        adjacent['first', u].append(('second', v))
        adjacent['second', v].append(('first', u))
    visited = set()
    stack = [next(iter(adjacent))]
    while stack:
        key = stack.pop()
        if key in visited:
            continue
        visited.add(key)
        stack.extend(adjacent[key])
    return len(visited) == len(adjacent)


for target in gates:
    first, second, edges = prefix_graph(target)
    assert len(first) == len(second) == 64
    assert len(edges) == 1224 and connected(first, second, edges)
    assert len(edges) - len(first) - len(second) + 1 == 1097

probe = (1, 2, 4, 17)
words = ((0, 39, 24), (0, 33, 30), (1, 38, 24), (1, 37, 30))
states = []
for word in words:
    current = probe
    path = []
    for gate in word:
        current = apply(gates[gate], current)
        path.append(current)
    assert compose(gates[word[2]], compose(gates[word[1]], gates[word[0]])) == gates[0]
    states.append(path)
assert states[0][0] == states[1][0] and states[2][0] == states[3][0]
assert states[0][1] == states[2][1] and states[1][1] == states[3][1]
assert len({s[2] for s in states}) == 1
assert len({(s[0], s[1]) for s in states}) == 4

# Direct projective orbit of the legal probe and a calibrated scalar reference.
units = [tuple(2*s*int(i == j) for i in range(4))
         for j in range(4) for s in (-1, 1)]
units.extend(product((-1, 1), repeat=4))
orbit = {projective(apply((a, b), probe)) for a in units for b in units}
assert len(orbit) == 144
assert all(sum(x*x for x in q) == 310 for q in orbit)
reference = (37, 50, -39, -33)
assert sum(x*x for x in reference) == 6479
levels = sorted({abs(sum(x*y for x, y in zip(reference, q))) for q in orbit})
assert len(levels) == 144 and max(levels) == 1401
assert min(b-a for a, b in zip(levels, levels[1:])) == 1

for target in gates:
    first, second, edges = prefix_graph(target)
    def label(g):
        return abs(sum(x*y for x, y in zip(reference, apply(g, probe))))
    assert len({label(u) for u in first}) == 64
    assert len({label(v) for v in second}) == 64
    assert len({(label(u), label(v)) for u, v in edges}) == 1224

print("All 64 terminal graphs: 64 + 64 vertices, 1224 edges, connected.")
print("Marginal kernel dimension: 1097.")
print("Four integer paths and 144-outcome calibrated joint analyzer verified.")

from collections import Counter
from math import prod

acute_mixtures = (
    ((0,31,32), (6,57,0), (16,42,5)),
    ((0,58,5), (6,25,32), (16,47,0)),
)
mixture_states = []
mixture_overlaps = []
for words in acute_mixtures:
    all_states = []
    all_overlaps = []
    for word in words:
        current = probe
        path = []
        dots = []
        target = gates[word[0]]
        for step, gate in enumerate(word):
            next_state = apply(gates[gate], current)
            overlap = sum(x*y for x, y in zip(current, next_state))
            assert 0 < overlap < 310
            dots.append(overlap)
            path.append(next_state)
            if step:
                target = compose(gates[gate], target)
            current = next_state
        assert target == gates[0]
        all_states.append(path)
        all_overlaps.append(dots)
    mixture_states.append(all_states)
    mixture_overlaps.append(all_overlaps)
for step in range(3):
    assert Counter(path[step] for path in mixture_states[0]) == Counter(
        path[step] for path in mixture_states[1])
    assert Counter(dots[step] for dots in mixture_overlaps[0]) == Counter(
        dots[step] for dots in mixture_overlaps[1])
assert Counter(prod(dots) for dots in mixture_overlaps[0]) == Counter(
    prod(dots) for dots in mixture_overlaps[1])
assert Counter(tuple(path[:2]) for path in mixture_states[0]) != Counter(
    tuple(path[:2]) for path in mixture_states[1])

identity = ((2,0,0,0), (2,0,0,0))
reachable = [{identity}]
path_counts = {identity: 1}
for n in range(1, 8):
    next_counts = Counter()
    for state, count in path_counts.items():
        for gate in gates:
            next_counts[compose(gate, state)] += count
    path_counts = dict(next_counts)
    reachable.append(set(path_counts))
    E = 8**n - (-4)**n
    O = 2*4**n - 2*(-2)**n
    assert all(288*path_counts.get(target, 0) == E*E+O*O for target in gates)
assert [len(x) for x in reachable] == [1, 64, 287, 288, 288, 288, 288, 288]

for n in (4, 5, 6, 7):
    # The general formulas apply to every terminal in the native set.
    target = gates[0]
    layers = [
        reachable[t] & {compose(inverse(q), target) for q in reachable[n-t]}
        for t in range(n+1)
    ]
    vertices = sum(len(layer) for layer in layers)
    edges = sum(
        compose(gate, state) in layers[t+1]
        for t in range(n) for state in layers[t] for gate in gates
    )
    observed_rank = edges - vertices + 2
    expected_rank = {4: 7894, 5: 25923}.get(n, 18144*n-64798)
    assert observed_rank == expected_rank
    print(f"Length {n}: adjacent-law rank {observed_rank}.")
print("Acute equal-clock mixture and path count formulas verified.")

# Information-minimal phase pairs after exact first/second marginals.
# Modular evaluation of roots of unity gives an exact algebraic rank
# certificate for the real/imaginary Fourier rows at the ideal targets.
import random
import numpy as np
from flint import nmod_mat

K = 1402
prime = 12619
root = 512
assert all(prime % d for d in range(2, int(prime**0.5)+1))
assert pow(root, K, prime) == 1
assert pow(root, K//2, prime) != 1
assert pow(root, K//701, prime) != 1
powers = np.array([pow(root, k, prime) for k in range(K)], dtype=np.int64)

rng = random.Random(20261206)
frequency_pairs = []
seen = {(0, 0)}
while len(frequency_pairs) < 549:
    pair = rng.randrange(1, K), rng.randrange(1, K)
    opposite = tuple(-x % K for x in pair)
    if pair in seen or opposite in seen or pair == opposite:
        continue
    frequency_pairs.append(pair)
    seen.update((pair, opposite))


def grid_label(g):
    return abs(sum(x*y for x, y in zip(reference, apply(g, probe))))


for target in gates:
    first, second, edge_set = prefix_graph(target)
    edges = sorted(edge_set)
    labels = np.array([(grid_label(u), grid_label(v)) for u, v in edges],
                      dtype=np.int64)
    rows = [[int(e[0] == u) for e in edges] for u in sorted(first)]
    rows.extend([int(e[1] == v) for e in edges] for v in sorted(second))
    for r, s in frequency_pairs:
        exponent = (r*labels[:,0] + s*labels[:,1]) % K
        rows.append(((powers[exponent] + powers[-exponent % K]) % prime).tolist())
        rows.append(((powers[exponent] - powers[-exponent % K]) % prime).tolist())
    assert nmod_mat(rows, prime).rank() == 1224

print("549 exact joint frequency pairs attain the minimum for all 64 terminal gates.")

# Practical conditioning witness on terminal 0. Numerical Cholesky only
# proposes a factor; the certificate uses exact int64 matrix products and
# a rigorously bounded trigonometric quantization.
from flint import arb, ctx

first, second, edge_set = prefix_graph(gates[0])
edges = sorted(edge_set)
labels = np.array([(grid_label(u), grid_label(v)) for u, v in edges],
                  dtype=np.int64)
dimension = len(labels)
sample_count = 1024
scale = 2**18
factor_scale = 2**20
denominator = sample_count * scale**2
rng = random.Random(20261207)
sample_pairs = np.array([(rng.randrange(K), rng.randrange(K))
                         for _ in range(sample_count)], dtype=np.int64)
exponents = (sample_pairs @ labels.T) % K

ctx.prec = 100
cosine_integers = []
sine_integers = []
for k in range(K):
    theta = 2*arb.pi()*k/K
    cosine = theta.cos()*scale
    sine = theta.sin()*scale
    cosine_integer = round(float(cosine))
    sine_integer = round(float(sine))
    assert abs(cosine-cosine_integer) < 1
    assert abs(sine-sine_integer) < 1
    cosine_integers.append(cosine_integer)
    sine_integers.append(sine_integer)
integer_rows = np.concatenate((
    np.array(cosine_integers, dtype=np.int64)[exponents],
    np.array(sine_integers, dtype=np.int64)[exponents],
), axis=0)
assert 2*sample_count*int(np.max(np.abs(integer_rows)))**2 < 2**63
integer_gram = integer_rows.T @ integer_rows

# Exact certificate for G >= (1/32 - residual_bound) I:
# G = L_int L_int^T / Q^2 + I/32 + R/denominator.
floating_gram = integer_gram.astype(float)/denominator
factor = np.linalg.cholesky(floating_gram - np.eye(dimension)/32)
integer_factor = np.rint(factor*factor_scale).astype(np.int64)
assert dimension*int(np.max(np.abs(integer_factor)))**2 < 2**63
factor_gram = integer_factor @ integer_factor.T
assert denominator % factor_scale**2 == 0 and denominator % 32 == 0
factor_multiplier = denominator // factor_scale**2
assert (int(np.max(np.abs(integer_gram))) +
        factor_multiplier*int(np.max(np.abs(factor_gram))) +
        denominator//32 < 2**63)
residual = integer_gram - factor_multiplier*factor_gram
residual[np.diag_indices(dimension)] -= denominator//32
assert dimension*int(np.max(np.abs(residual))) < 2**63
residual_bound = int(np.max(np.sum(np.abs(residual), axis=1)))
assert 1000*residual_bound < denominator
# 1/32 - 1/1000 > (17/100)^2; the phase quantization loss
# is < 1/1000, leaving an actual singular lower bound of 0.169.
assert Fraction(1,32) - Fraction(1,1000) > Fraction(17,100)**2
assert 2*dimension*1000**2 < scale**2
print("1024-pair practical phase design: certified singular lower bound 0.169.")
