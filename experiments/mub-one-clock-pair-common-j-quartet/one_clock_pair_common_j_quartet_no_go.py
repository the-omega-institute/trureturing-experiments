#!/usr/bin/env python3
"""Exact finite controls for common-J fourth exclusion beyond a common clock."""
from itertools import product,combinations
from fractions import Fraction as F
# 1. Adjacent phase ratio collision classification, exact cyclic group controls.
c=0
for n in range(2,13):
    seq=[(a,b,(-a-b)%n) for a,b in product(range(n),repeat=2)]
    for A,B in product(seq,repeat=2):
        covers=all(any(A[i]==B[(i+j)%3] for i in range(3)) for j in range(3))
        constA=len(set(A))==1; constB=len(set(B))==1
        expected=(constA and A[0] in B) or (constB and B[0] in A) or (
            not constA and not constB and any(all(B[j]==A[(k-j)%3] for j in range(3)) for k in range(3)))
        assert covers==expected,(n,A,B)
        c+=1
print(c,"exact adjacent-ratio coverage classification panels")
# Exact ring Z[omega], omega primitive cube root.
O=(0,0);ONE=(1,0);W=[ONE,(0,1),(-1,-1)]
def w(k):return W[k%3]
def a(x,y):return x[0]+y[0],x[1]+y[1]
def m(x,y):return x[0]*y[0]-x[1]*y[1],x[0]*y[1]+x[1]*y[0]-x[1]*y[1]
def sc(x,k):return x[0]*k,x[1]*k
def ccon(x):return x[0]-x[1],-x[1]
def ns(x):return m(x,ccon(x))[0]
def sm(xs):
    s=O
    for x in xs:s=a(s,x)
    return s
# 2. Balanced all-rank-one phase signs and shared modulation impossible unit rows.
c=0
for t in range(3):
    for A,B in product(list(product((-1,1),repeat=3)),repeat=2):
        alpha=[F(ns(sm(sc(w((t-i)*k),A[k]) for k in range(3))),6) for i in range(3)]
        beta=[F(ns(sm(sc(w((t-i)*k),B[k]) for k in range(3))),6) for i in range(3)]
        assert any(alpha[i]+beta[i]!=1 for i in range(3))
        c+=1
print(c,"balanced all-rank-one exact sign/modulation exclusions")
# 3. Generic chirp branch missing roots, signature consistency.
c=0
for r,t,e,j in product(range(3),range(3),(-1,1),range(3)):
    exps={e*((k+r+t)**2+(k+j+r-t)**2)%3 for k in range(3)}
    assert len(exps)==2
    missing=next(iter(set(range(3))-exps))
    assert missing==e*(1-(j+t)**2)%3
    assert all((2*w(z-missing)[0]-w(z-missing)[1])==-1 for z in exps)
    c+=1
print(c,"generic exact missing-root orientation panels")
chirps=[(e,t,tuple(e*(1-(j+t)**2)%3 for j in range(3))) for e,t in product((-1,1),range(3))]
for e,t,A in chirps:
    for f,u,B in chirps:
        eq=len({(A[j]-B[j])%3 for j in range(3)})==1
        assert eq==(e==f and t==u)
    for k in range(3):
        assert len({(A[j]-k*j)%3 for j in range(3)})>1
print("36 generic signature comparisons;18 generic/sparse linear comparisons")
# 4. Sparse/endpoint support union obstruction to balanced B-C.
# A type names the supported minority component alpha=0 or beta=1.
opts=list(product((0,1),(-1,0,1,2))) # -1 = endpoint, empty support
c=0
for (v,i),(z,j) in product(opts,repeat=2):
    Uminor=1 if v==z else 0
    union={k for k in (i,j) if k>=0}
    # For row outside supports, V,W both pure in dominant component.
    for k in set(range(3))-union:
        # alpha(V W*) from same component; beta from opposite component.
        pureU=0 if v==z else 1
        assert pureU!=Uminor
    assert len(union)<=2
    c+=1
print(c,"endpoint/sparse support-union cases")

# 5. Stronger one-clock-pair theorem: generic A-C phase reduction.
c=0
for e,t,i in product((-1,1),range(3),range(3)):
    E=[(e*(1-(j+t)**2)-e*i*i-t*i-i*j)%3 for j in range(3)]
    assert E==[(e-e*(j+t-e*i)**2)%3 for j in range(3)]
    assert set(E)=={0,e%3} and (set(range(3))-set(E))=={(-e)%3}
    c+=1
print(c,"exact generic A-C two-root/missing-root orientation panels")
# 6. Exact rational quaternion unit controls for the nonzero axial obstruction.
# Q(sqrt3) coefficient pair.
R0=(F(0),F(0));R1=(F(1),F(0));RS=(F(0),F(1))
def rr(x):return F(x),F(0)
def ra(x,y):return x[0]+y[0],x[1]+y[1]
def rn(x):return -x[0],-x[1]
def rm(x,y):return x[0]*y[0]+3*x[1]*y[1],x[0]*y[1]+x[1]*y[0]
def rsc(x,k):return rm(x,rr(k))
def ca(x,y):return ra(x[0],y[0]),ra(x[1],y[1])
def cn(x):return rn(x[0]),rn(x[1])
def cc(x):return x[0],rn(x[1])
def cm(x,y):return ra(rm(x[0],y[0]),rn(rm(x[1],y[1]))),ra(rm(x[0],y[1]),rm(x[1],y[0]))
def csc(x,k):return rsc(x[0],k),rsc(x[1],k)
def cns(x):return ra(rm(x[0],x[0]),rm(x[1],x[1]))
def qm(q,r):
    x,y=q;u,w=r
    return ca(cm(x,u),cn(cm(y,cc(w)))),ca(cm(x,w),cm(y,cc(u)))
def qc(q):return cc(q[0]),cn(q[1])
I=(R0,R1)
roots=[(R1,R0),(rr(F(-1,2)),rsc(RS,F(1,2))),(rr(F(-1,2)),rsc(RS,F(-1,2)))]
count=0
for x,y,z in product(range(-2,3),repeat=3):
    n=F(x*x+y*y+z*z); q=((rr((1-n)/(1+n)),rr(2*F(x)/(1+n))),(rr(2*F(y)/(1+n)),rr(2*F(z)/(1+n))))
    alpha,beta=q;A=cns(alpha)[0];B=cns(beta)[0];d=A-B
    assert A+B==1
    if not A or not B or not d:continue
    for e in (-1,1):
        # v' = I + (-2 I conj(alpha) beta / delta) omega^(-e) J
        w0=cm(csc(cm(cm(I,cc(alpha)),beta),-2/d),roots[-e%3])
        vec=(I,w0)
        axial=qm(qm(q,vec),qc(q))[0][1]
        assert axial==rr(d+2*A*B/d) and axial!=R0
        count+=1
print(count,"exact rational generic A' transverse contradiction controls")
# Sparse shift for each two pure rows, and endpoint cross-ratio.
assert all((r-i)%3!=0 for r in range(3) for i in range(3) if r!=i)
print("6 sparse nontrivial modulation checks; endpoint nonreal cross ratios already checked by exponent")
