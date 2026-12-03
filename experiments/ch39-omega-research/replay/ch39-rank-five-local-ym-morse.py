#!/usr/bin/env python3
"""Integer/rational geometry and Arb census for ordinary local Yang–Mills."""
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations, product
import json
from pathlib import Path

from flint import arb, ctx

HERE = Path(__file__).resolve().parent
PIN = "23f8b99d0056b3db23062ddc73b1b7119879749e"
SOURCES = {
    "ch39-rank-five-dynamical-wilson-boson.md": "e5ba9a11ae20d82ea2179fc6005ebe4b8ca47d98dba0123e49bfd53c1c063bc0",
    "ch39-rank-five-radion-scale-anomaly.md": "09c9978925d9f9baf136a77b949d124968e98536a5cc1f933cc768a63e9ba49d",
    "ch39-real-zero-clock-flat-twists-three-chiral-modes.md": "499b80d3b275da55e1aaf3f72841c330f3a749621ace9034221feef36b76ea3c",
    "ch39-three-chiral-vectorlike-resonance-extension.md": "bba3e362f5f45a8d83ab198795a224f6fadb0bd898b4f45d4b4ad252609b2016",
}
PAIRS = tuple(combinations(range(4), 2))
U = (1, 0, 0, 0, 0, 0)
V = (0, 1, -1, 1, -1, 3)
FLUX = ((1, 0), (0, 1), (-1, -1), (1, 0), (-1, 0))
G = tuple(tuple(F(i == j) - F(1, 5) for j in range(4)) for i in range(4))
GI = tuple(tuple(1 + (i == j) for j in range(4)) for i in range(4))
NULL_U = ((0, 0, 1, 0), (0, 0, 0, 1))
NULL_V = ((1, -1, 0, 0), (3, 0, 1, 1))


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def pairing(form, n, m):
    return sum(c*(n[i]*m[j] - n[j]*m[i]) for (i, j), c in zip(PAIRS, form))


def form_inner(a, b):
    return sum(x*y*(GI[i][k]*GI[j][l] - GI[i][l]*GI[j][k])
               for (i, j), x in zip(PAIRS, a) for (k, l), y in zip(PAIRS, b))


def gram(basis):
    return tuple(tuple(sum(n[i]*G[i][j]*m[j] for i in range(4) for j in range(4))
                       for m in basis) for n in basis)


def inverse2(h):
    (a, b), (c, d) = h
    det = a*d-b*c
    return ((d/det, -b/det), (-c/det, a/det))


def q(g, v):
    return sum(v[i]*g[i][j]*v[j] for i in range(2) for j in range(2))


def residue(a):
    n = a.floor().unique_fmpz()
    assert n is not None
    value = a-int(n)
    assert 0 < value < 1
    return value


def intervals(a):
    # Stable outward decimal grid, sufficient to read the signs.
    scale = 10**6
    return [int((a.lower()*scale).floor().unique_fmpz()),
            int((a.upper()*scale).ceil().unique_fmpz())]


def norm(value):
    return arb(value.numerator)/value.denominator if isinstance(value, F) else arb(value)


def root_geometry():
    for i, j in product(range(4), repeat=2):
        assert dot(G[i], tuple(row[j] for row in GI)) == (i == j)
    assert (form_inner(U, U), form_inner(U,V), form_inner(V,V)) == (3, 0, 15)
    for form, basis in ((U, NULL_U), (V, NULL_V)):
        for n in basis:
            for j in range(4):
                m = tuple(int(k == j) for k in range(4))
                assert pairing(form,n,m) == 0
    hu, hv = gram(NULL_U), gram(NULL_V)
    assert hu == ((F(4,5), F(-1,5)), (F(-1,5), F(4,5)))
    assert hv == ((2,3),(3,6))
    gu, gv = inverse2(hu), inverse2(hv)
    assert gu == ((F(4,3), F(1,3)), (F(1,3), F(4,3)))
    assert gv == ((2,-1),(-1,F(2,3)))
    # Covering estimates via triangles with vertices 0,p,q in the momentum lattice.
    for metric, p, r, center, bound in (
        (gu,(1,0),(0,1),(F(2,5),F(2,5)),F(8,15)),
        (gv,(0,1),(1,2),(F(1,3),F(1)),F(2,9)),
    ):
        assert abs(p[0]*r[1]-p[1]*r[0]) == 1
        assert all(q(metric,tuple(a-b for a,b in zip(center,vertex))) == bound
                   for vertex in ((0,0),p,r))
    assert norm(F(8,15)) < arb(3).sqrt()/arb.pi()
    assert norm(F(2,9)) < arb(15).sqrt()/(2*arb.pi())
    roots = {}
    for i, j in combinations(range(5), 2):
        a, b = (FLUX[i][k]-FLUX[j][k] for k in range(2))
        root = f"{i+1}{j+1}"
        form = tuple(a*u+b*v for u,v in zip(U,V))
        pf = form[0]*form[5]-form[1]*form[4]+form[2]*form[3]
        assert pf == 3*a*b
        squares = [3*a*a,15*b*b]
        strong, weak = max(squares), min(squares)
        if weak:
            level = 0
            while (2*level+1)**2*weak < strong:
                level += 1
            assert (2*level+1)**2*weak > strong
            roots[root] = dict(flux=[a,b], rank=4, pfaffian=pf,
                               squared_frequencies=squares, negative_weak_levels=list(range(level)),
                               complex_negative=abs(pf)*level)
        else:
            rank = 2 if strong else 0
            roots[root] = dict(flux=[a,b],rank=rank,pfaffian=pf,
                               squared_frequencies=squares, degree=abs(a or b) if rank else 1,
                               complex_negative=0)
    assert len(roots) == 10
    assert sum(r["complex_negative"] for r in roots.values()) == 33
    return roots, gu, gv


def zero_census(roots, gu, gv):
    # Exact interval previously certified by zero counts and Hardy Z signs in pinned source.
    left = arb(1252427438599)/2**24
    right = arb(1252427438600)/2**24
    height = left.union(right)
    theta = [(arb(a)/867).acos() for a in (745,505,465)]
    x,y = (residue(height*(angle-theta[0])/(2*arb.pi())) for angle in theta[1:])
    k1,k2 = arb(1)/6, arb(1)/3
    eta_u = (0,0,x,y)
    eta_v = (x,0,y-3*x,0)
    eta_w = tuple(-a-b for a,b in zip(eta_u,eta_v))
    eta_m = (0,0,x+k1,y+k2)
    etas = (eta_u,eta_v,eta_w,eta_m,tuple(-a for a in eta_m))
    phases = {}
    for name,basis,metric in (("15",NULL_U,gu),("35",NULL_V,gv),("45",NULL_U,gu)):
        i,j = (int(v)-1 for v in name)
        a,b = roots[name]["flux"]
        form = tuple(a*u+b*v for u,v in zip(U,V))
        eta = tuple(s-t for s,t in zip(etas[i],etas[j]))
        phases[name] = tuple(residue(dot(eta,n)+sum(
            c*n[k]*n[l] for c,(k,l) in zip(form,PAIRS))/2) for n in basis)
        expected = {
            "15": (2*x+k1,2*y+k2),
            "35": (-x,-y),
            "45": (2*x+2*k1,2*y+2*k2),
        }[name]
        assert all(abs(p-residue(e)) < arb("1e-6") for p,e in zip(phases[name],expected))
        threshold = arb(max(roots[name]["squared_frequencies"])).sqrt()/(2*arb.pi())
        selected = []
        # trace(H)<=8 gives Q >= ||n+alpha||^2/8. Outside this box
        # a coordinate has magnitude >=4, hence Q>=2 > threshold.
        assert threshold < 2
        for n in product(range(-4,5), repeat=2):
            v = tuple(k+p for k,p in zip(n,phases[name]))
            mass = q(tuple(tuple(norm(c) for c in row) for row in metric),v)-threshold
            assert mass < 0 or mass > 0
            if mass < 0:
                selected.append({"n":list(n),"mass_squared_times_1e6":intervals(mass)})
        roots[name]["complex_negative"] = roots[name]["degree"]*len(selected)
        roots[name]["negative_momenta"] = selected
        roots[name]["phase_times_1e6"] = [intervals(p) for p in phases[name]]
    assert [roots[r]["complex_negative"] for r in ("15","35","45")] == [2,3,2]
    return dict(ordinal=99596,height_numerators=[1252427438599,1252427438600],
                height_denominator=2**24,clock_times_1e6=[intervals(x),intervals(y)])


def main():
    ctx.prec = 192
    ctx.threads = 1
    for file,digest in SOURCES.items():
        assert sha256((HERE/file).read_bytes()).hexdigest() == digest
    roots,gu,gv = root_geometry()
    clock = zero_census(roots,gu,gv)
    real_count = 2*sum(r["complex_negative"] for r in roots.values())
    assert real_count == 80
    print(json.dumps(dict(pin=PIN, zero=clock, roots=roots, full_rank_real=66,
                          universal_real_lower_bound=76, actual_real=real_count,
                          flat_root_14_twist=["0","0","-1/6","-1/3"],
                          scope="ordinary local unweighted YM; source certified height interval"),
                     ensure_ascii=False,sort_keys=True,indent=2))


if __name__ == "__main__":
    main()
