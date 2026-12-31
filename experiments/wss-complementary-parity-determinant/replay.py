from fractions import Fraction as Q
# piecewise linear functions as list [x0,x1,m,b]
def PL(lines, op,lo,hi):
    pts={lo,hi}
    for a,b in lines:
        for c,d in lines:
            if a!=c:
                x=(d-b)/(a-c)
                if lo<x<hi:pts.add(x)
    pts=sorted(pts)
    return [(l,r,*op(lines,key=lambda t:t[0]*(l+r)/2+t[1])) for l,r in zip(pts,pts[1:])]
def combine(fs,op):
    pts=sorted({x for f in fs for l,r,a,b in f for x in [l,r]})
    out=[]
    for l,r in zip(pts,pts[1:]):
        m=(l+r)/2
        lines=[next((a,b) for L,R,a,b in f if L<=m<=R) for f in fs]
        if op=='sum':out.append((l,r,sum(a for a,b in lines),sum(b for a,b in lines)))
        else:out.extend(PL(lines,op,l,r))
    return out
def scale(f,s):return [(l,r,a*s,b*s) for l,r,a,b in f]
def fun(a,b,L,R):return [(L,R,Q(a),Q(b))]
def const(c,L,R):return fun(0,c,L,R)
def integral(f):return sum(a*(r*r-l*l)/2+b*(r-l) for l,r,a,b in f)
def envelope(f,c):
    out=[];mx=Q(0)
    for l,r,a,b in f:
        if a<=0:out.append((l,r,Q(0),mx))
        else:
            if a*r+b<=mx:out.append((l,r,Q(0),mx))
            else:
                start=max(l,(mx-b)/a)
                if l<start:out.append((l,start,Q(0),mx))
                out.append((start,r,a,b))
                mx=a*r+b
    return combine([out,const(c,out[0][0],out[-1][1])],min)
th=Q(17,25);R=Q(141,10);c=Q(63,100);M=max(5*th,10*(1-th));z=Q(0)
terms=[]
for t,other,coef in [(th,1-th,Q(2,3)),(1-th,th,Q(1,5)),(th,1-th,Q(2,5)),(1-th,th,Q(1,3))]:
    mins=PL([(Q(0),2*t),(coef,0),(Q(1),-2*other),(Q(2),-2*t)],min,z,M)
    terms.append(combine([mins,const(0,z,M)],max))
g=combine([const(2,z,M)]+[scale(t,Q(-1,2)) for t in terms],'sum')
def h(a,b,coef):
    l1=PL([(a,Q(0)),(Q(0),th)],min,z,R)
    l2=PL([(b,Q(0)),(Q(0),1-th)],min,z,R)
    x=combine([scale(l1,Q(2)),scale(l2,Q(2)),fun(-coef,-1,z,R)],'sum')
    return combine([x,const(0,z,R)],max)
h1=h(Q(1,3),Q(1,10),Q(1,15));h2=h(Q(1,5),Q(1,6),Q(2,15))
hbar=scale(combine([h1,h2],'sum'),Q(1,2))
f=envelope(hbar,c)
G=integral(g);F=integral(f);H=integral(combine([f,hbar],min));res=(H-G)/F
print('M,G,F,H,res',M,G,F,H,res,float(res))
def merge(f):
    out=[]
    for l,r,a,b in f:
        if out and out[-1][1]==l and out[-1][2:]==(a,b):out[-1]=(out[-1][0],r,a,b)
        else:out.append((l,r,a,b))
    return out
for name,v in [('h1',h1),('h2',h2),('hbar',hbar),('f',f),('g',g),('min',combine([f,hbar],min))]:
    print(name,merge(v))
assert res>Q(49,1000)

# Independent modular defect identity and denominator controls.
from math import gcd,lcm,isqrt
from functools import lru_cache
def primes(n):
    return [p for p in range(7,n+1) if all(p%d for d in range(2,int(p**.5)+1))]
def inv(x,p):
    assert x%p
    return pow(x,-1,p)
@lru_cache(None)
def S(u,l,eta,opp):
    return sum((1/abs(Q(j)-eta)**l for j in range(-u+1,u+1)
                if (j-u)%2==opp),Q(0))
@lru_cache(None)
def diffS(u,l):
    return S(u,l,Q(1,3),0)-S(u,l,Q(2,5),1)
def reduce(x,p):
    return x.numerator*inv(x.denominator,p)%p
@lru_cache(None)
def K(a,b):
    if a==b:return diffS(a,2)
    return Q(2*a,b*b-a*a)*(diffS(a,1)-diffS(b,1))
mod_checks=0;boundary_checks=0;pole_checks=0
for p in primes(151):
    split=p%5 in (1,4)
    lo,hi=(Q(1,3),Q(3,5)) if split else (Q(1,5),Q(1,3))
    odd,even=(Q(2,5),Q(1,3)) if split else (Q(2,3),Q(1,5))
    assert p%2
    I=[u for u in range(1,p) if u < p*(odd if u%2 else even)]
    T=[m for m in range(2,p,2) if lo*p < m < hi*p]
    D={u:sum((inv(j,p) for j in range(1,p) if lo*p<j<hi*p and j%2==u%2))%p for u in I}
    # All primes are tested with their actual (possibly nonzero) parity defect.
    sign=-1 if split else 1
    for u in I:
        for eta,opp in [(Q(2,5),1),(Q(1,3),0)]:
            for j in range(-u+1,u+1):
                if (j-u)%2==opp:
                    assert (Q(j)-eta).numerator%p;pole_checks+=1
        for ell in (1,2):
            B=sum((pow(inv(m+u,p),ell,p)-(-1)**ell*pow(inv(m-u,p),ell,p) for m in T))%p
            assert B==(sign*reduce(diffS(u,ell),p)+(1-(-1)**ell)*D[u])%p
            boundary_checks+=1
        for v in I:
            L=sum(((inv(m+u,p)-inv(m-u,p))*(inv(m+v,p)+inv(m-v,p)) for m in T))%p
            if u==v: assert L==sign*reduce(K(u,v),p)%p
            else:
                pref=2*u*inv(v*v-u*u,p)%p
                assert L==(sign*reduce(K(u,v),p)+2*pref*(D[u]-D[v]))%p
            mod_checks+=1
print('PASS mixed kernel actual congruence checks',mod_checks,'boundary sums',boundary_checks,'pole controls',pole_checks)

# Exact sign/row diagonal dominance on actual mixed matrices and
# denominator-clearing inequalities (not a finite substitute for proof).
def valuation(n,p):
    if n==0:return 1000
    n=abs(n);e=0
    while n%p==0:n//=p;e+=1
    return e
def vp_rat(q,p):return valuation(q.numerator,p)-valuation(q.denominator,p)
dom=0;den=0;det_checks=0
for L in [25,50,75]:
    I=list(range(1,2*17*L//25+1,2))+list(range(2,2*8*L//25+1,2))
    assert len(I)==L
    M=int(Q(17,5)*L)
    for a in I:
        d0=K(a,a)/a
        assert d0<0 if a%2 else d0>0
        assert abs(d0)>sum(abs(K(a,b)/a) for b in I if a!=b and a%2==b%2)
        dom+=1
    prs=[2,3,5]+primes(M)
    Lsmall=lcm(*range(1,M+1))*2
    for p in prs:
        weights={}
        for u in I:
            if p*p<=M:
                w=valuation(Lsmall,p)
            else:
                wp=any(((Q(j)-eta).numerator%p==0) for eta,opp in [(Q(2,5),1),(Q(1,3),0)]
                       for j in range(-u+1,u+1) if (j-u)%2==opp)
                if u%2:w=int(p<=max(u+Q(16,25)*L,Q(u,2)+Q(17,25)*L) or wp)
                else:w=int(p<=u+Q(34,25)*L or wp)
            weights[u]=w
        for a in I:
            for b in I:
                assert vp_rat(K(a,b),p)+weights[a]+weights[b]>=0
                den+=1
    for a in I:
        for b in I:
            # Direct check that no denominator has a prime beyond ML.
            d=K(a,b).denominator
            for p in prs:
                while d%p==0:d//=p
            assert d==1
    if L==25:
        A=[[K(a,b) for b in I] for a in I]
        for i in range(L):
            pivot=next((j for j in range(i,L) if A[j][i]),None)
            assert pivot is not None
            A[i],A[pivot]=A[pivot],A[i]
            for j in range(i+1,L):
                q=A[j][i]/A[i][i]
                if q:
                    for k in range(i,L):A[j][k]-=q*A[i][k]
        det_checks+=1
print('PASS exact diagonal dominance rows',dom,'denominator valuation panels',den,'nonsingular elimination',det_checks)
