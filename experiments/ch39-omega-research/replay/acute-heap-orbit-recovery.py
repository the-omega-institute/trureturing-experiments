"""Exact endpoint-stabilizing heap-orbit kernels and minimal directional recovery."""

from collections import Counter, defaultdict
from itertools import product, permutations, combinations

from flint import fmpq_mat, fmpz_mat
from math import lcm
from fractions import Fraction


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


# The full SO(4) orbit of an ordered quadruple is determined by its
# Gram matrix and oriented 4-volume. The endpoint inner product is fixed.
perms = [(p, (-1)**sum(p[i] > p[j] for j in range(4) for i in range(j)))
         for p in permutations(range(4))]


def det(points):
    return sum(sign*points[0][p[0]]*points[1][p[1]]*points[2][p[2]]*points[3][p[3]]
               for p,sign in perms)


def hopf(q, axis):
    return mul(mul(q,tuple(int(k == axis) for k in range(4))),bar(q))[1:]


def classification_rows(keys):
    groups = defaultdict(set)
    for i,key in enumerate(keys):
        groups[key].add(i)
    return [[int(i in group) for i in range(len(keys))] for group in groups.values()]


def primitive_kernel_basis(rows, width):
    matrix, rank = fmpq_mat(rows).rref()
    pivots = [next(j for j in range(width) if matrix[i,j]) for i in range(rank)]
    basis = []
    for j in sorted(set(range(width))-set(pivots)):
        coeff = {j:1}
        for i,pivot in enumerate(pivots):
            if matrix[i,j]:
                coeff[pivot] = -matrix[i,j]
        scale = lcm(*(int(x.denominator) for x in coeff.values()))
        basis.append({i:int(x*scale) for i,x in coeff.items()})
    return basis


histograms = {name: Counter() for name in ("base", "gram", "oriented", "volume")}
basis_count = 0
witness = None
minimum_squared_gain = Fraction(1)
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
    n = len(ids)
    D = [[int(j in row) for j in ids] for row in incidence.values() if row&active]
    end = apply(gate,probe)
    states = [(apply(edges[j][0],probe),apply(edges[j][1],probe)) for j in ids]
    gram = [(edges[j][2],dot(probe,v),dot(u,end)) for j,(u,v) in zip(ids,states)]
    volumes = [det((probe,u,v,end)) for u,v in states]
    oriented = [(key,volume) for key,volume in zip(gram,volumes)]
    orbit_rows = D+classification_rows(oriented)
    for name,extra in (("base",[]),("gram",classification_rows(gram)),
                       ("oriented",classification_rows(oriented)),("volume",classification_rows(volumes))):
        histograms[name][n-fmpz_mat(D+extra).rank()] += 1
    # A zero-marginal nonzero support of <=5 in a simple bipartite graph
    # can only be an alternating rectangle. All such rectangles are tested.
    graph = defaultdict(dict)
    for j,key in zip(ids,oriented):
        u,v,_ = edges[j]
        graph[u][v] = key
    for left,right in combinations(graph.values(),2):
        for v,w in combinations(left.keys()&right.keys(),2):
            assert Counter((left[v],right[w])) != Counter((left[w],right[v]))
    basis = primitive_kernel_basis(orbit_rows,n)
    basis_count += len(basis)
    for coeff in basis:
        assert len(coeff)==6 and all(abs(c)==1 for c in coeff.values())
        assert all(volumes[i]==0 for i in coeff)
        assert all(sum(row[i]*c for i,c in coeff.items())==0 for row in orbit_rows)
        assert sum(states[i][0]==end for i in coeff)==2
        assert sum(states[i][1]==probe for i in coeff)==2
        assert all(states[i]!=(end,probe) for i in coeff)
    if len(basis)==2:
        assert not (set(basis[0]) & set(basis[1]))
    if target==0 and basis:
        coeff=basis[0]
        witness=[]
        for i,c in coeff.items():
            u,v,_=edges[ids[i]]
            word=(gates.index(u),gates.index(compose(v,inverse(u))),gates.index(compose(gate,inverse(v))))
            witness.append((word,gram[i],volumes[i],c))
    # Every pair of distinct scalar cross components within ANY fixed axis
    # resolves the residual kernel. Check every exact 2-by-d minor system.
    for axis in (1,2,3):
        cross = [[hopf(u,axis)[a]*hopf(v,axis)[b] for u,v in states]
                 for a in range(3) for b in range(3)]
        restrictions = [[sum(row[i]*c for i,c in coeff.items()) for coeff in basis] for row in cross]
        if basis:
            for a,b in combinations(range(9),2):
                assert fmpz_mat([restrictions[a],restrictions[b]]).rank()==len(basis)
            if axis==1:
                first, second = restrictions[2], restrictions[6]
                square_sum = sum(x*x for x in first+second)
                if len(basis)==1:
                    lower = Fraction(square_sum,6*310**4)
                else:
                    determinant = first[0]*second[1]-first[1]*second[0]
                    lower = Fraction(determinant**2,6*310**4*square_sum)
                minimum_squared_gain = min(minimum_squared_gain,lower)
expected_base = {0:20,12:2,13:12,14:12,15:2,16:6,17:6,19:4}
assert histograms["base"]==expected_base and histograms["volume"]==expected_base
assert histograms["gram"]==histograms["oriented"]=={0:36,1:24,2:4}
assert basis_count==32 and witness is not None
assert minimum_squared_gain > Fraction(49,2500)
print({name:dict(sorted(h.items())) for name,h in histograms.items()})
print("Full orbit residual basis: 32 six-edge signed cycles of zero oriented volume; no smaller nonzero support.")
print("Example terminal 0 (word, clock and two cross inner products, volume, coefficient):", sorted(witness))
print("Any two distinct cross components on any fixed registered Hopf axis resolve every full-orbit residual kernel.")

print("The fixed i-axis pair (x,z),(z,x) has certified squared gain",minimum_squared_gain," > (7/50)^2.")
