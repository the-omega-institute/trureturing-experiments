"""An exact lower bound and a nearby counterexample for probe orientation."""

from fractions import Fraction
from functools import lru_cache
from pathlib import Path
from runpy import run_path

import numpy as np
from flint import arb, ctx, fmpq, fmpq_mpoly_ctx

model = run_path(str(Path(__file__).with_name("acute-heap-orbit-recovery.py")))
apply, bar, compose, det, dot, inverse, mul = (
    model[name] for name in ("apply", "bar", "compose", "det", "dot", "inverse", "mul")
)
p = model["probe"]
N = dot(p, p)
identity = ((2,0,0,0), (2,0,0,0))
generators = set(model["gates"])
basis = np.eye(4, dtype=np.int64)*4
rho = Fraction(1049, 200000)
M = 2**24
encoded = (4, 4*M, 4*M**5, 4*M**25)
assert 48*16**4 < M


@lru_cache(None)
def scaled_matrix(gate):
    return np.array([apply(gate, axis.tolist()) for axis in basis], dtype=np.int64).T


@lru_cache(None)
def overlap_gradient_numerator(first, second):
    product = scaled_matrix(first).T @ scaled_matrix(second)
    return (product+product.T) @ p


def separates(delta, vector):
    d = Fraction(abs(int(delta)), N)
    margin = d-(2+d)*rho**2
    if margin <= 0:
        return False
    tangent = N*vector-32*int(delta)*np.array(p)
    squared_gradient = Fraction(4*sum(int(x)**2 for x in tangent), 32**2*N**3)
    return squared_gradient*rho**2 < margin**2


candidates = 0
lower_margin = N
upper_margin = N
for terminal in model["gates"]:
    r = apply(terminal,p)
    ee = apply(terminal,encoded)
    data, volume, gradient = [], [], []
    for v in sorted({compose(inverse(gate),terminal) for gate in generators}):
        y = apply(v,p)
        yy = apply(v,encoded)
        for u in model["gates"]:
            if compose(v,inverse(u)) not in generators:
                continue
            x = apply(u,p)
            xx = apply(u,encoded)
            coords = (dot(p,x), dot(x,y), dot(y,r), dot(p,y), dot(x,r))
            lower_margin = min(lower_margin, *(abs(c) for c in coords[:3]))
            upper_margin = min(upper_margin, *(N-c for c in coords[:3]))
            data.append(coords)
            volume.append(det((encoded,xx,yy,ee)))
            gradient.append([overlap_gradient_numerator(a,b) for a,b in
                             ((identity,u),(u,v),(v,terminal),(identity,v),(u,terminal))])

    data = np.array(data, dtype=np.int64)
    gradient = np.array(gradient, dtype=np.int64)
    ids = {value:i for i,value in enumerate(set(volume))}
    volume_ids = np.array([ids[value] for value in volume])
    diameter = np.maximum.reduce([np.abs(col[:,None]-col[None,:]) for col in data.T])
    # Differences larger than 4*rho are already separated by the
    # global Lipschitz bound. Identical volume polynomials need no test.
    row_ids, col_ids = np.where(np.triu(
        (diameter <= int(4*N*rho)) & (volume_ids[:,None]!=volume_ids[None,:]), 1))
    candidates += len(row_ids)
    for i,j in zip(row_ids,col_ids):
        assert any(separates(d,g) for d,g in zip(data[i]-data[j],gradient[i]-gradient[j]))

assert lower_margin == 3 and upper_margin == 7
assert Fraction(min(lower_margin, upper_margin), N) > Fraction(3,2)*rho

# Restricted to a rational line through the registered ray, the two
# selected paths acquire identical Gram data at t=2/29.
q = tuple(4*x for x in (31,56,116,493))
qnorm = dot(q,q)

def traverse(word):
    points = [q]
    for index in word:
        a,b = model["gates"][index]
        raw = mul(mul(a,points[-1]),bar(b))
        assert all(x % 4 == 0 for x in raw)
        points.append(tuple(x//4 for x in raw))
    return points

first, second = (traverse(word) for word in ((4,11,51),(4,19,43)))
assert first[-1] == second[-1] == apply(model["gates"][3], q)
pairs = ((0,1),(1,2),(2,3),(0,2),(1,3))
sample = [dot(first[i],first[j]) for i,j in pairs]
assert sample == [dot(second[i],second[j]) for i,j in pairs]
assert all(0 < x < qnorm for x in sample[:3])
assert det(first) == -det(second) != 0
ctx.prec = 100
cosine = arb(dot(p,q))/arb(N*qnorm).sqrt()
distance = (2-2*cosine).sqrt()
assert arb(rho.numerator)/rho.denominator < distance < arb(1)/180

# Follow the gradient of the differing overlap quadratic for a nearer
# counterexample. This line meets its zero set at an algebraic probe.
direction = (21,-37,7,1)
polynomials = fmpq_mpoly_ctx.get(("t",), "lex")
(t,) = polynomials.gens()
line = tuple(a+b*t for a,b in zip(p,direction))


def paths_on_line(point, quarter):
    paths = []
    for word in ((4,11,51),(4,19,43)):
        ring = [point]
        for index in word:
            left,right = model["gates"][index]
            ring.append(tuple(quarter*x for x in mul(mul(left,ring[-1]),bar(right))))
        paths.append(ring)
    return paths


first,second = paths_on_line(line,fmpq(1,4))
polynomial_gap = -4+1860*t-24*t*t
overlap_gap = [dot(a,b)-dot(c,d) for (a,b),(c,d) in
               zip(((first[i],first[j]) for i,j in pairs),((second[i],second[j]) for i,j in pairs))]
assert overlap_gap == [0,-polynomial_gap,polynomial_gap,0,0]
assert first[-1] == second[-1]
assert det(first)+det(second) == -dot(line,line)*polynomial_gap*fmpq(1,2)

t = arb(8)/(1860+arb(1860**2-384).sqrt())
nearby = tuple(a+b*t for a,b in zip(p,direction))
first,second = paths_on_line(nearby,arb(1)/4)
new_norm = dot(nearby,nearby)
assert all(0 < dot(first[i],first[j]) < new_norm for i,j in pairs[:3])
assert det(first)<0 and det(second)>0
distance = (2-2*dot(p,nearby)/arb(N*new_norm).sqrt()).sqrt()
assert arb("0.0052678") < distance < arb("0.005268")
print("Exact spherical-gradient comparisons:", candidates)
print("Orientation rigidity and unchanged acute catalogue hold within chordal radius 0.005245.")
print("Strictly acute opposite-orientation counterexample at", distance)
