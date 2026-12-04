"""Certify the common-unitary minimax for an interval containing zero 8359.

Requires python-flint==0.9.0. Run beside ch39-arc-relative-determinant.py:
    python3 three-charge-minimax-interval.py

The point verifier was published by ElonSG at
https://github.com/the-omega-institute/trureturing-books/issues/4069#issuecomment-7294892896
(last edited 2026-11-30T23:17:17Z). The SHA-256 of its Python code block
with LF line endings is 4772cc664c634343f6a1b22d480f86d8d1ac96da9de73b09f404bcea04dfd86e.
The interval inputs, rank readouts and probability tolerance come from
https://github.com/the-omega-institute/trureturing-books/blob/45e9e2993b34989a8dfdf839dee97e134c2f6726/books/omega-unification/en/appendix-a-shell-projection.md#L861-L897
"""
import hashlib
from itertools import combinations
from math import gcd
from pathlib import Path
import runpy

from flint import acb, acb_mat, arb, ctx

geometry = Path(__file__).with_name("ch39-arc-relative-determinant.py")
assert hashlib.sha256(geometry.read_bytes()).hexdigest() == (
    "cc2bf7bac23a83d664c5e67c74ccc696ee489912a90ba901c946e4cf1e08059b")
geo = runpy.run_path(str(geometry))

def adj(matrix):
    return matrix.conjugate().transpose()

def frame(eigenvectors, indices):
    norms = [sum(abs(eigenvectors[row, j])**2 for row in range(19)).sqrt()
             for j in indices]
    return acb_mat([[eigenvectors[row, j] / norm for j,norm in zip(indices,norms)]
                    for row in range(19)])

def soft_spoke(i, j):
    pole = (17,17,17)
    orbit = {(1,5,29), (5,29,1), (29,1,5)}
    a, b = geo["sites"][i], geo["sites"][j]
    return (a == pole and b in orbit) or (b == pole and a in orbit)

def lap(q, phase, delta):
    matrix = acb_mat(19, 19)
    assert sum(soft_spoke(i,j) for i,j,_,_ in geo["edges"]) == 3
    for i,j,d,z in geo["edges"]:
        weight = 1-delta if soft_spoke(i,j) else arb(1)
        value = (z*phase.get(d,1))**q
        matrix[i,i] += weight
        matrix[j,j] += weight
        matrix[i,j] = -weight*value
        matrix[j,i] = matrix[i,j].conjugate()
    return matrix

def check_geometry():
    sites=geo['sites'];pole=(17,17,17); rot=[sites.index((b,c,a)) for a,b,c in sites]
    E={}
    for i,j in combinations(range(len(sites)),2):
        x,y=sites[i],sites[j];d=2*(867-geo['dot'](x,y))
        if d>804:continue
        re=867*(867+geo['dot'](pole,x)+geo['dot'](x,y)+geo['dot'](y,pole))
        im=-geo['det'](pole,x,y)
        t=gcd(re,im);re,im=re//t,im//t
        for a,b,s in ((i,j,1),(j,i,-1)):
            E[a,b]=(d,re,s*im,s if d in (724,804) else 0,soft_spoke(i,j))
    assert len(E)==270 and all(E[rot[a],rot[b]]==v for (a,b),v in E.items())
    return acb_mat([[int(rot[i]==j) for j in range(19)] for i in range(19)])
def col(f,i):
    return acb_mat([[f[j,i]] for j in range(f.nrows())])
def dot(a,b):
    return (adj(a)*b)[0,0]
def columns(cols):
    return acb_mat([[u[j,0] for u in cols] for j in range(cols[0].nrows())])
def labelled(F,rot):
    roots=[acb(0,2*arb.pi()*k/3).exp() for k in range(3)]
    labelled={}
    for i in range(3):
        v=col(F,i);expect=dot(v,rot*v)
        ix=[k for k,r in enumerate(roots) if expect.overlaps(r)]
        assert len(ix)==1
        labelled[ix[0]]=v
    assert len(labelled)==3
    return labelled
def canonical(v,w):
    inner=dot(v,w)
    w=w*(inner.conjugate()/abs(inner))
    return columns([(v+w)/(2+2*abs(inner)).sqrt(),(v-w)/(2-2*abs(inner)).sqrt()])
def run(prec):
    ctx.prec = prec
    lo = arb("8462.06988642754236983937499373538")
    hi = arb("8462.06988642754236983937499373540")
    counts = (lo.zeta_nzeros(), hi.zeta_nzeros())
    assert counts == (8358, 8359)
    h = lo.union(hi)
    print("precision, endpoint zero counts", prec, *counts)
    phase = geo['phases'](h)
    delta = arb(23)/25*arb(2)**-20/(h*h + 30 + arb(1)/4 + arb(2)/15)
    c = 15 - delta/3
    rot=check_geometry()
    P=[];Q=[]
    for q in (1, 2, -4):
        values,V=lap(q, phase, delta).eig(right=True,algorithm='rump')
        assert len(values)==19 and all(z.imag.contains(0) for z in values)
        vals=[z.real for z in values]
        masses=[x*abs(x-c) for x in vals]
        for x,dst in ((vals,P),(masses,Q)):
            perm=sorted(range(19),key=lambda i:float(x[i]))
            assert all(x[i]<x[j] for i,j in zip(perm,perm[1:]))
            if dst is P:
                laplacian_ranks = {i: rank for rank, i in enumerate(perm, start=1)}
            else:
                ranks = tuple(laplacian_ranks[i] for i in perm[:3])
                assert ranks == {1: (9, 10, 8), 2: (1, 8, 9), -4: (8, 1, 9)}[q]
                print("charge, two-step ranks", q, ranks)
            dst.append(labelled(frame(V,perm[:3]),rot))
    theta=[abs(dot(P[0][k],P[1][k])).acos() for k in range(3)]
    phi=[abs(dot(Q[0][k],Q[1][k])).acos() for k in range(3)]
    assert max(theta[1:])<theta[0] and max(phi[1:])<phi[0]
    print("theta, psi (radians)", theta[0].str(20), phi[0].str(20))
    e=((phi[0]-theta[0])/2).sin()
    assert e > arb("0.671680")
    for k in range(3):
        F=canonical(P[0][k],P[1][k]); B=canonical(Q[0][k],Q[1][k])
        u=P[2][k];v=Q[2][k]
        a=adj(F)*u; b=adj(B)*v
        pu=u-F*a; qv=v-B*b
        nr=dot(pu,pu).real.sqrt(); ns=dot(qv,qv).real.sqrt()
        assert min(nr,ns)>0
        m=abs(dot(b,a))+nr*ns
        assert 0<m<1
        third=(1-m*m).sqrt()
        first=(abs(theta[k]-phi[k])/2).sin()
        print('character, pair, third',k,first.str(15),third.str(15))
        # The coordinate action used here is inverse to the forward book convention.
        forward_character = (-k) % 3
        third_bound = ("0.671680", "0.246989", "0.420772")[forward_character]
        assert third < arb(third_bound)
        if k:
            pair_bound = {1: "0.218384", 2: "0.260207"}[forward_character]
            assert first < arb(pair_bound)
            assert first < e
        assert third<e
    assert abs(e**2 - arb("0.4589387041351790002957666")) < arb("4e-26")
    print('exact triple minimax norm and probability', e.str(42), (e*e).str(42))
if __name__=='__main__':
    run(256);run(320)
