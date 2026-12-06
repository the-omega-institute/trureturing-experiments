"""Fixed Hopf contact geometry and minimal spectral recovery of the acute path law."""

from collections import Counter, defaultdict
from itertools import product

from flint import arb, ctx, fmpq, fmpz_mat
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


axes = ((0,1,0,0),(0,0,1,0),(0,0,0,1))
modulus = 621
frequency_indices = (19,26,27,124,138,171,197,221,259,277)
S, Q = 2**22, 2**40
ctx.prec = 100
cosines, sines = [], []
for k in range(modulus):
    angle = 2*arb.pi()*k/modulus
    si, co = angle.sin_cos()
    co, si = co*S, si*S
    c, s = round(float(co)), round(float(si))
    assert abs(co-c)<1 and abs(si-s)<1
    cosines.append(c)
    sines.append(s)
cosines, sines = np.array(cosines,dtype=np.int64), np.array(sines,dtype=np.int64)
frequencies = np.array(frequency_indices,dtype=np.int64)


def positive_definite(matrix):
    n = matrix.nrows()
    a = [[fmpq(matrix[i,j]) for j in range(n)] for i in range(n)]
    for k in range(n):
        pivot = a[k][k]
        if pivot<=0:
            return False
        for i in range(k+1,n):
            for j in range(k+1,n):
                a[i][j] -= a[i][k]*a[k][j]/pivot
    return True


def category_rows(keys):
    groups = defaultdict(set)
    for i,key in enumerate(keys):
        groups[key].add(i)
    return list(groups.values())


def right_inverse_bound(rows,n):
    # Singleton elimination propagates each forced column as an integer
    # linear combination of the supplied categorical row values.
    rows = [set(r) for r in rows]
    columns = defaultdict(list)
    for j,row in enumerate(rows):
        for i in row:
            columns[i].append(j)
    rhs = [{i:1} for i in range(len(rows))]
    result = [None]*n
    remaining = set(range(n))
    while remaining:
        forced = {}
        for j,row in enumerate(rows):
            if len(row)==1:
                i = next(iter(row))
                if i not in forced or sum(v*v for v in rhs[j].values()) < sum(v*v for v in rhs[forced[i]].values()):
                    forced[i] = j
        assert forced
        for i,j in sorted(forced.items()):
            expr = rhs[j].copy()
            result[i] = expr
            remaining.remove(i)
            for k in columns[i]:
                rows[k].remove(i)
                for r,v in expr.items():
                    new = rhs[k].get(r,0)-v
                    if new:
                        rhs[k][r] = new
                    else:
                        rhs[k].pop(r,None)
    col_sum = [0]*len(rows)
    row_max = 0
    frobenius = 0
    for row in result:
        row_max = max(row_max,sum(abs(v) for v in row.values()))
        frobenius += sum(v*v for v in row.values())
        for j,v in row.items():
            col_sum[j] += abs(v)
    return min(frobenius,row_max*max(col_sum))

minimum_endpoint_determinant = [310**2]*3
minimum_endpoint_imaginary = [310]*3
maximum_augmented_norm_squared = [0]*3
unsigned_histograms = [Counter() for _ in axes]
for target, gate in enumerate(gates):
    edges = acute_edges(gate)
    n = len(edges)
    end = apply(gate,probe)
    incidence = defaultdict(set)
    U = [apply(u,probe) for u,v,c in edges]
    V = [apply(v,probe) for u,v,c in edges]
    assert len(set(zip(U,V))) == n
    for j,(u,v,clock) in enumerate(edges):
        for label in ((0,u),(1,v),(2,clock)):
            incidence[label].add(j)
    base_rows = list(incidence.values())
    D = np.zeros((len(base_rows),n),dtype=np.int64)
    for i,row in enumerate(base_rows):
        D[i,list(row)] = 1
    base_gram = D.T@D
    assert np.max(base_gram)<=3
    active = set(range(n))
    while True:
        forced = set().union(*(row&active for row in base_rows if len(row&active)==1))
        if not forced:
            break
        active -= forced
    ids = sorted(active)
    if ids:
        reduced = [[int(j in row) for j in ids] for row in base_rows if row&active]
        basis, d = fmpz_mat(reduced).nullspace()
        B = fmpz_mat([[basis[i,j] for j in range(d)] for i in range(len(ids))])
        assert d>0 and d<=19
    else:
        d=0
    for a,axis in enumerate(axes):
        imaginary = dot(mul(probe,axis),end)
        determinant = 310**2-dot(probe,end)**2-imaginary**2
        assert imaginary!=0 and determinant>0
        minimum_endpoint_determinant[a] = min(minimum_endpoint_determinant[a],determinant)
        minimum_endpoint_imaginary[a] = min(minimum_endpoint_imaginary[a],abs(imaginary))
        labels = [dot(mul(u,axis),v) for u,v in zip(U,V)]
        assert all(-310<=label<=310 for label in labels)
        middle_class = [(clock[1],abs(label)) for (_,_,clock),label in zip(edges,labels)]
        norm_squared = right_inverse_bound(base_rows+category_rows(middle_class),n)
        maximum_augmented_norm_squared[a] = max(maximum_augmented_norm_squared[a],norm_squared)
        exponents = (np.outer(frequencies,np.array(labels,dtype=np.int64)))%modulus
        phase = np.concatenate((cosines[exponents],sines[exponents]))
        if d:
            unsigned = category_rows([abs(labels[j]) for j in ids])
            unsigned_rows = [[int(j in row) for j in range(len(ids))] for row in unsigned]
            unsigned_histograms[a][len(ids)-fmpz_mat(reduced+unsigned_rows).rank()] += 1
            C = fmpz_mat(phase[:,ids].tolist())*B
            assert positive_definite(380*(C.transpose()*C)-10*S**2*(B.transpose()*B))
        else:
            unsigned_histograms[a][0] += 1
        # Uniform gain greater than .15 for the full weighted map [32D;P].
        assert 3*32**2*S**2+20*(S+1)**2<2**63
        gram = 32**2*S**2*base_gram+phase.T@phase
        factor = np.linalg.cholesky(gram.astype(float)/S**2-np.eye(n)*371/16384)
        C = fmpz_mat(np.rint(factor*Q).astype(np.int64).tolist())
        residual = (Q**2//S**2)*fmpz_mat(gram.tolist())-C*C.transpose()
        for i in range(n):
            residual[i,i] -= Q**2*371//16384
        assert max(sum(abs(residual[i,j]) for j in range(n)) for i in range(n))*2**20 < Q**2
    print(f"target {target}: all three contact-axis exact certificates passed",flush=True)

assert minimum_endpoint_determinant == [1690,2610,1690]
assert minimum_endpoint_imaginary == [3,3,3]
assert maximum_augmented_norm_squared == [504,1500,1500]
G = arb(1)/1000
assert arb(3)/20-arb(5400).sqrt()*G > arb(1)/14
assert arb(22).sqrt()/(arb(3)/50-arb(968).sqrt()*G) < 164
assert 1/(arb(1)/5-3*(arb(310)/27).log()*arb(479).sqrt()*G) < 26
assert 1/arb(380).sqrt()-arb(228).sqrt()/S>arb(1)/20
assert (arb(371)/16384-arb(1)/2**20).sqrt()-arb(10800).sqrt()/S>arb(3)/20
print("Minimum endpoint Hermitian Gram numerators",minimum_endpoint_determinant)
print("Minimum nonzero endpoint imaginary numerators",minimum_endpoint_imaginary)
print("Augmented categorical right-inverse squared norm upper bounds",maximum_augmented_norm_squared)
print("Unsigned scalar-law residual histograms",[dict(sorted(h.items())) for h in unsigned_histograms])
print("All three axes and all64 terminals: 10 common contact frequencies have normalized kernel gain >.05 and full weighted gain >.15.")
