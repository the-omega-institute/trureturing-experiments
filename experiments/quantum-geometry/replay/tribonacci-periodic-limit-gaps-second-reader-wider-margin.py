#!/usr/bin/env python3
"""Second reader (note tribonacci-periodic-limit-gaps.md, Section 7.5): Lemma 6 with the two-term weight P = 1 - (17/100) e(w_C) - (1/10) e(w_A+w_C).
Purpose: a wider margin below (1/4) log beta than with the one-term weight.  Uses the independent machinery of tribonacci_periodic_limit_gaps_second_reader_growth.py
(pair matrix, Parseval check, matrix powers in ball arithmetic).  No arguments; reads and writes no file; needs numpy, scipy and python-flint."""
import sys, math, time
sys.dont_write_bytecode = True
from fractions import Fraction as Q
import numpy as np, scipy.sparse as sp
from flint import arb, arb_mat, ctx, fmpq
import tribonacci_periodic_limit_gaps_second_reader_growth as g
O=(0,0,0); t0=time.time()
P={O:Q(1),(0,0,1):-Q(17,100),(1,0,1):-Q(1,10)}
p0=Q(1,64); rho=Q(1343,1000)
st,T,s0=g.pair_matrix(P); N=len(st)
vals=g.sparse_power_values(T,s0,N,5); assert vals[:4]==[g.exact_integral(P,n) for n in range(1,5)]
# symmetry (D,k,l) <-> (-D,l,k): on symmetric vectors the matrix acts on orbits; the start vector is symmetric
J=lambda s:(tuple(-x for x in s[0]),s[2],s[1]); ix={s:i for i,s in enumerate(st)}
rep=sorted({min(s,J(s)) for s in st}); rx={r:i for i,r in enumerate(rep)}; n=len(rep)
# row-vector action: weight of an orbit = value at a representative (values at s and J(s) agree); incoming contributions to a representative
R={}
for (i,j),c in T.items():
    t=st[j]
    if t==min(t,J(t)): k=(rx[min(st[i],J(st[i]))],rx[t]); R[k]=R.get(k,0)+c
def run(m):
    v=[Q(0)]*n
    for i in s0: v[rx[min(st[i],J(st[i]))]]=Q(1)
    for _ in range(m):
        w=[Q(0)]*n
        for (i,j),c in R.items(): w[j]+=v[i]*c
        v=w
    return sum(v[rx[min(st[i],J(st[i]))]] for i in s0)
assert [run(m) for m in range(1,5)]==vals[:4]
F=np.zeros((n,n))
for (i,j),c in R.items(): F[i,j]=float(c)
print(f"two-term weight: {N} states, {n} after the symmetry; agrees with the definition for n <= 4; float radius {max(abs(np.linalg.eigvals(F))):.7f}  ({time.time()-t0:.0f} s)",flush=True)
ctx.prec=128
ok=g.prove_radius(R,n,rho,"(2')",kmax=14)
print(f"   ({time.time()-t0:.0f} s)",flush=True)
ctx.prec=128
V,c0,tail=g.scalar_matrix(P,p0,5); seen,suc=g.scalar_growth(V)
idx={q:i for i,q in enumerate(sorted(seen))}; I=[];Jc=[];X=[]
for q,L in suc.items():
    for E,x in L: I.append(idx[q]);Jc.append(idx[E]);X.append(float(x))
M=sp.csr_matrix((X,(I,Jc)),shape=(len(idx),len(idx))); x=np.ones(len(idx))
for _ in range(120): x=M@x+1e-4; x/=x.max()
k=None
for q in seen:
    r=(sum((c*arb(float(x[idx[E]])) for E,c in suc[q]),arb(0))/arb(float(x[idx[q]]))).upper()
    if k is None or r>k: k=r
s33=arb(33).sqrt(); BETA=(1+(19+3*s33).root(3)+(19-3*s33).root(3))/3; thr=BETA.log()/4; pa=arb(fmpq(p0.numerator,p0.denominator))
lhs=arb(fmpq(rho.numerator,rho.denominator)).log()/2+(2-pa)/(2*pa)*arb(k).log()
print(f"scalar weight: {len(seen)} frequencies, tail {float(tail.mid()):.2e}, growth <= {arb(k).str(12,radius=False)}")
print(f"p0 = {p0}: (1/p0) log theta_0 <= {lhs.str(10,radius=False)} < (1/4) log beta = {thr.str(10,radius=False)}; margin {(thr-lhs).str(5,radius=False)}; {time.time()-t0:.0f} s")
ok=ok and bool(lhs<thr)
print("RESULT:","as stated" if ok else "FAILED"); raise SystemExit(0 if ok else 1)
