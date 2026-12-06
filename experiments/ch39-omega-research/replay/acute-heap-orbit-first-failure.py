"""The exact first orientation failure from the registered native probe."""

from collections import Counter
from fractions import Fraction
from pathlib import Path
from runpy import run_path

import numpy as np
from flint import arb, ctx

rigidity = run_path(str(Path(__file__).with_name("acute-heap-orbit-probe-radius.py")))
model = rigidity["model"]
p, N = rigidity["p"], rigidity["N"]
encoded = rigidity["encoded"]
apply, bar, compose, det, dot, inverse, mul = (
    model[name] for name in ("apply", "bar", "compose", "det", "dot", "inverse", "mul")
)
scaled_matrix = rigidity["scaled_matrix"]
overlap_gradient = rigidity["overlap_gradient_numerator"]
identity = rigidity["identity"]
gates = model["gates"]
native = set(gates)
rational_cutoff = Fraction(1317, 250000)
B = np.array([[2,1,0,1],[1,0,-1,-2],[0,-1,-2,1],[1,-2,1,0]], dtype=np.int64)
assert (B @ B == 6*np.eye(4, dtype=np.int64)).all()
direction = B @ p
assert tuple(direction) == (21,-37,7,1)
assert dot(p, direction) == -8
assert dot(direction, direction) == 1860
assert dot(direction, B @ direction) == -48

ctx.prec = 110
step = arb(8)/(1860+arb(1860**2-384).sqrt())
closest = tuple(a+int(b)*step for a,b in zip(p,direction))
chord = (2-2*dot(p,closest)/(N*dot(closest,closest)).sqrt()).sqrt()
spectral_chord = (2-2*((1+(1-arb(8)/72075).sqrt())/2).sqrt()).sqrt()
assert chord.overlaps(spectral_chord)
assert 0 < step*arb(6).sqrt() < 1
assert arb("0.00526781123979002793") < chord < arb("0.00526781123979002795")
assert chord < arb(rational_cutoff.numerator)/rational_cutoff.denominator
assert Fraction(3,N) > Fraction(3,2)*rational_cutoff


def separates(delta, projected_numerator):
    value = Fraction(abs(int(delta)),N)
    margin = value-(2+value)*rational_cutoff**2
    if margin <= 0:
        return False
    tangent = N*projected_numerator-32*int(delta)*np.array(p)
    squared_gradient = Fraction(4*sum(int(x)**2 for x in tangent),32**2*N**3)
    return squared_gradient*rational_cutoff**2 < margin**2


def overlap_forms(first,second,terminal):
    forms = []
    for a,b in ((identity,first),(first,second),(second,terminal),(identity,second),(first,terminal)):
        product = scaled_matrix(a).T @ scaled_matrix(b)
        forms.append(product+product.T)
    return np.array(forms)


def volume_at_closest(first, second, terminal):
    points = [closest]
    for a,b in (first, second, terminal):
        points.append(tuple(x/4 for x in mul(mul(a,closest),bar(b))))
    return det(points)


remaining = Counter()
acute_remaining = Counter()
for terminal_no,terminal in enumerate(gates):
    r = apply(terminal,p)
    rr = apply(terminal,encoded)
    data, volumes, derivatives, routes = [], [], [], []
    for v in sorted({compose(inverse(gate),terminal) for gate in gates}):
        y = apply(v,p)
        yy = apply(v,encoded)
        for u in gates:
            if compose(v,inverse(u)) not in native:
                continue
            x = apply(u,p)
            xx = apply(u,encoded)
            data.append((dot(p,x),dot(x,y),dot(y,r),dot(p,y),dot(x,r)))
            volumes.append(det((encoded,xx,yy,rr)))
            derivatives.append([overlap_gradient(a,b) for a,b in
                                ((identity,u),(u,v),(v,terminal),(identity,v),(u,terminal))])
            routes.append((u,v))

    data = np.array(data,dtype=np.int64)
    derivatives = np.array(derivatives,dtype=np.int64)
    ids = {value:i for i,value in enumerate(set(volumes))}
    signed = np.array([ids[value] for value in volumes])
    diameter = np.maximum.reduce([np.abs(col[:,None]-col[None,:]) for col in data.T])
    nearby = np.triu((diameter <= int(4*N*rational_cutoff)) &
                    (signed[:,None] != signed[None,:]),1)
    for i,j in zip(*np.where(nearby)):
        assert i<j
        if any(separates(d,g) for d,g in zip(data[i]-data[j],derivatives[i]-derivatives[j])):
            continue
        differences = overlap_forms(*routes[i],terminal)-overlap_forms(*routes[j],terminal)
        assert any(x.any() for x in differences)
        assert all(not x.any() or (x==16*B).all() or (x==-16*B).all()
                   for x in differences)
        remaining[terminal_no] += 1
        if np.all((data[i,:3]>0) & (data[i,:3]<N) & (data[j,:3]>0) & (data[j,:3]<N)):
            opposite = volume_at_closest(*routes[i],terminal)*volume_at_closest(*routes[j],terminal)
            assert opposite < 0
            acute_remaining[terminal_no] += 1

assert remaining == dict.fromkeys((3,4,19,20,43,44,59,60),4)
assert acute_remaining == dict.fromkeys((3,19,44,60),4)
print("All 32 unresolved pairs lie on the same quadric; 16 pairs are strictly acute.")
print("Its unique closest unit probe is (p+t Bp)/||p+t Bp||, t=", step)
print("Exact first orientation failure, chordal distance", chord)
