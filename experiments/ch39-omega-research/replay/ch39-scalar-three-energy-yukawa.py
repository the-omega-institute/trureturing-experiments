"""三个无站点标签的有限能量标量行列式，在两个给定目标附近认证全格汤川投影。"""
from fractions import Fraction
from itertools import product
from pathlib import Path
from runpy import run_path
from unittest.mock import patch

from flint import acb, acb_mat, arb, ctx

ROOT = Path(__file__).resolve().parent
probes = run_path(str(ROOT/"ch39-quaternion-three-probes.py"))
positive = run_path(str(ROOT/"ch39-global-12177-three-readout-positive.py"))
poly = probes["m"]
shell = poly["src"]
fiber = positive["fiber"]
SHIFTS = (-1000,-204000,-215000)


def reflection():
    sites = shell["sites"]
    perm = [sites.index((y,x,z)) for x,y,z in sites]
    pole = (17,17,17)
    edges = {(i,j):d for i,j,d,_ in shell["edges"]}
    for i,j,d,_ in shell["edges"]:
        u,v = perm[i],perm[j]
        assert edges[tuple(sorted((u,v)))] == d
        assert shell["det"](pole,sites[u],sites[v]) == -shell["det"](pole,sites[i],sites[j])
        assert sum(sites[u]) == sum(sites[i]) and sum(sites[v]) == sum(sites[j])
        if d in (724,804):
            assert u < v
    return perm


def scalar_reading(base, clocks, perm):
    mats = []
    for sign in (1,-1):
        mat = acb_mat(base)
        for i,j,d,_ in shell["edges"]:
            if d in clocks:
                mat[i,j] = base[i,j]*(clocks[d] if sign == 1 else clocks[d].conjugate())
                mat[j,i] = mat[i,j].conjugate()
        mats.append(mat)
    for i,j in product(range(19),repeat=2):
        assert (mats[1][perm[i],perm[j]]-mats[0][i,j].conjugate()).contains(0)
    ratio = mats[0].det()/base.det()
    assert ratio.imag.contains(0)
    return ratio.real*ratio.real-1


def phase_radius(values, delta):
    x,y,z = values
    band = [t+arb(0,delta.upper()) for t in values]
    product_band = band[2]-band[0]*band[1]
    assert not product_band.contains(0) and (z-x*y)*product_band > 0
    # cos determines the two principal angles; sign(sin a sin b) selects their relative signs.
    radii = [abs(t.acos()-b.acos()).upper() for t,b in zip(values[:2],band[:2])]
    axis = (arb(8741547)/12563572).sqrt()
    mixed = x*y+axis*(z-x*y)
    assert abs(mixed) < 1
    return max(radii), mixed


def simultaneous_sign():
    # The weak axes lie in the xy-plane. i sigma_z sends both of them to their negatives.
    g = acb_mat([[1j,0],[0,-1j]])
    sx = acb_mat([[0,1],[1,0]])
    sy = acb_mat([[0,-1j],[1j,0]])
    adj = g.conjugate().transpose()
    for direction in (sx,sy):
        assert g*direction*adj == -direction


def matter(n, angles, radius, modes, trig):
    center = [a.mid() for a in angles]
    r = (radius+max(abs(a-c).upper() for a,c in zip(angles,center))).upper()
    box = [c+arb(0,r) for c in center]
    one = Fraction(1)
    label,h,hgap,margin,_ = fiber["grid"]["certify"](one,one,*box,trig,modes)
    assert label != "zero" and hgap > 0 and margin > 0
    src = fiber["geom"]["scan"]["source"]
    with patch.dict(src["ground"]["regge"]["native"],dict(zip(("a","b"),center))):
        f,fgap,g = fiber["wilson"](arb(1),r,modes,fiber["geom"]["approximate_lowest"],src,arb(16))
        assert fgap > 0
        if n == 12182:
            assert h == (6,8,7,5) and f == (6,7,7,6)
            print(n,"H/F, gaps and J",h,f,hgap.str(10),fgap.str(10),0)
            return
        assert n == 12177 and f == h == (4,2,8,11)
        terms = src["noncommuting_terms"](arb(1))
        results = [positive["projection_error"](k,center,r,src,terms,trig)
                   for k in (h,tuple(-v%13 for v in h))]
        j = sum(v[0] for v in results)/2
        err = sum(v[1] for v in results)/2
        total = j+arb(0,err.upper())
        assert arb(".58278423") < total < arb(".58294079") and err < arb(".000078278")
        print(n,"H/F, gaps, J bounds and error",h,f,hgap.str(10),fgap.str(10),
              total.lower().str(13),total.upper().str(13),err.upper().str(13))


def verify():
    ctx.prec = 288
    perm = reflection()
    simultaneous_sign()
    contraction, amp = probes["certify"](SHIFTS)
    assert contraction < arb(".331") and amp < arb("5.196e10")
    eps = arb(2)**-58
    delta = 2*amp*eps
    modes = [(k,(*k,-sum(k)%13)) for k in product(range(13),repeat=4)
             if k <= tuple(-v%13 for v in k)]
    assert len(modes) == 14281
    trig = [(2*arb.pi()*j/13).sin_cos() for j in range(13)]
    bases = [poly["m"]["real_energy_matrix"](arb(-u)) for u in SHIFTS]
    polys = [poly["polynomial"](u) for u in SHIFTS]
    print("inverse amplitude, two-sided invariant radius",amp.str(14),delta.str(14))
    for n in (12177,12182):
        h = acb.zeta_zero(n).imag
        clocks = shell["phases"](h)
        angles = [clocks[d].arg() for d in (724,804)]
        a,b = angles
        values = (a.cos(),b.cos(),(a-b).cos())
        readings = [scalar_reading(base,clocks,perm) for base in bases]
        for f,t in zip(polys,readings):
            assert abs(poly["evaluate"](f,values)-t) < arb("1e-35")
            assert (t-poly["evaluate"](f,values)).contains(0)
        r, mixed = phase_radius(values,delta)
        assert r < arb("4.535e-7" if n == 12177 else "7.992e-7")
        print(n,"three scalar-only observables, phase radius, weak mixed half-trace",
              [v.str(16) for v in readings],r.str(13),mixed.str(13),flush=True)
        matter(n,angles,r,modes,trig)


if __name__ == "__main__":
    verify()
