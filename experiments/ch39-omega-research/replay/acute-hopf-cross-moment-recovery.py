"""Minimal two-axis Hopf cross moments on acute ordered-clock path fibres."""

from collections import Counter, defaultdict
from itertools import product, combinations_with_replacement

from flint import fmpq, fmpz_mat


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


# The Hopf projections use two orthogonal unit imaginary axes i and j.
# On an integer probe image, q e qbar/310 is a normalized unit vector.
def hopf(q, axis_count):
    return tuple(value for axis in range(1, axis_count+1)
                 for value in mul(mul(q, tuple(int(k == axis) for k in range(4))),bar(q))[1:])


def outer(u,v):
    return [a*b for a in u for b in v]


def rows(columns):
    return [list(row) for row in zip(*columns)]


def positive_definite(matrix):
    n = matrix.nrows()
    a = [[fmpq(matrix[i,j]) for j in range(n)] for i in range(n)]
    for k in range(n):
        pivot = a[k][k]
        if pivot <= 0:
            return False
        for i in range(k+1,n):
            for j in range(k+1,n):
                a[i][j] -= a[i][k]*a[k][j]/pivot
    return True

selected = (1,2,5,6,7,10,11,14,16,21,23,24,26,27,29,30,32,33,34)
assert len(set(selected)) == 19
histograms = {name: Counter() for name in ("base", "relative", "bilinear", "degree3", "hopf1", "hopf2", "selected")}
quadratics = tuple(combinations_with_replacement(range(4),2))
for target, gate in enumerate(gates):
    edges = acute_edges(gate)
    incidence = defaultdict(set)
    for j,(u,v,clock) in enumerate(edges):
        for label in ((0,u),(1,v),(2,clock)):
            incidence[label].add(j)
    active = set(range(len(edges)))
    while True:
        forced = set().union(*(row&active for row in incidence.values() if len(row&active)==1))
        if not forced:
            break
        active -= forced
    if not active:
        for histogram in histograms.values():
            histogram[0] += 1
        continue
    ids = sorted(active)
    D = [[int(j in row) for j in ids] for row in incidence.values() if row&active]
    U = [apply(edges[j][0],probe) for j in ids]
    V = [apply(edges[j][1],probe) for j in ids]
    relative = rows([mul(bar(u),v) for u,v in zip(U,V)])
    bilinear = rows([outer(u,v) for u,v in zip(U,V)])
    cubics = rows([outer(u,[v[i]*v[j] for i,j in quadratics]) +
                   outer([u[i]*u[j] for i,j in quadratics],v) for u,v in zip(U,V)])
    single = rows([outer(hopf(u,1),hopf(v,1)) for u,v in zip(U,V)])
    double = rows([outer(hopf(u,2),hopf(v,2)) for u,v in zip(U,V)])
    chosen = [double[i] for i in selected]
    observations = {"base": [], "relative": relative, "bilinear": bilinear,
                    "degree3": bilinear+cubics, "hopf1": single,
                    "hopf2": double, "selected": chosen}
    for name, extra in observations.items():
        rank = fmpz_mat(D+extra).rank()
        histograms[name][len(ids)-rank] += 1
    kernel, d = fmpz_mat(D).nullspace()
    B = fmpz_mat([[kernel[i,j] for j in range(d)] for i in range(len(ids))])
    assert d <= 19 and d > 0
    assert (fmpz_mat(D)*B).is_zero()
    C = fmpz_mat(chosen)*B
    # Stronger than rank: ideal unnormalized least gain >1/40 on ker D.
    assert positive_definite(1600*(C.transpose()*C)-310**4*(B.transpose()*B))
    print(f"target {target}: residual dimension {d}, exact Hopf gain passed",flush=True)
expected = {"base": {0:20,12:2,13:12,14:12,15:2,16:6,17:6,19:4},
            "relative": {0:20,10:2,11:12,12:12,13:2,14:6,15:6,17:4},
            "bilinear": {0:20,2:2,3:12,4:12,5:2,6:6,7:6,9:4},
            "degree3": {0:64}, "hopf1": {0:20,3:2,4:12,5:12,6:2,7:6,8:6,10:4},
            "hopf2": {0:64}, "selected": {0:64}}
assert histograms == expected
print({name:dict(sorted(h.items())) for name,h in histograms.items()},flush=True)
print("All 64 terminals: 19 fixed two-axis Hopf cross moments are information-minimal; exact gain >1/40 on the base-law kernel.")
