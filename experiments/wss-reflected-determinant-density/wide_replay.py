from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import isqrt
def prime(p):return p>=2 and all(p%d for d in range(2,isqrt(p)+1))
def red(x,p):
    x=F(x);assert x.denominator%p
    return x.numerator*pow(x.denominator,-1,p)%p
@lru_cache(None)
def D(u,j,comp):
    def S(d,c,opp):
        return sum((F(d,abs(d*k-c))**j for k in range(-u+1,u+1) if k%2==(u+opp)%2),F(0))
    return S(3,1,0)-S(5,2 if comp else 1,int(comp))
def literal_poles(u,j,p,comp):
    def P(d,c,opp):
        return sum((F(d,abs(d*k-c)//p)**j for k in range(-u+1,u+1)
                    if k%2==(u+opp)%2 and (d*k-c)%p==0),F(0))
    return P(3,1,0)-P(5,2 if comp else 1,int(comp))
def rho(u,j,p,comp):
    def R(d,c,opp):
        return sum((F(d,t)**j for t in range(1,(d*u-1)//p+1)
                    if (t*p-(d*(u+opp)-c))%(2*d)==0 or (t*p+(d*(u+opp)-c))%(2*d)==0),F(0))
    return R(3,1,0)-R(5,2 if comp else 1,int(comp))
odd=[(F(6,5),F(19,10)),(F(21,10),F(14,5))]
even=[(F(1),F(7,5)),(F(8,5),F(9,5)),(F(11,5),F(12,5)),(F(13,5),F(3))]
odd=[(a+2*k,b+2*k) for k in range(2) for a,b in odd]
even=[(a+2*k,b+2*k) for k in range(2) for a,b in even]
def safe(r,parity):
    return any(a<r<b for a,b in (odd if parity else even))
def intervaldist(r,par):
    k0=int(r)
    return min(abs(r-k) for k in range(k0-3,k0+4) if k%2==par)
for a,b in odd:
    for r in (a,b,(a+b)/2):
        assert intervaldist(r,1)>=F(1,5) and intervaldist(2*r,0)>=F(1,5)
for a,b in even:
    for r in (a,b,(a+b)/2):
        assert intervaldist(r,0)>=F(1,5) and intervaldist(2*r,1)>=F(1,5)
# Distance to a fixed parity lattice is piecewise linear, minima on intervals
# occur at an endpoint or at an interior lattice point. Verify none interior.
for windows,pa,pb in [(odd,1,0),(even,0,1)]:
    for a,b in windows:
        assert all(not a<k<b for k in range(1,7) if k%2==pa)
        assert all(not 2*a<k<2*b for k in range(1,14) if k%2==pb)
def rank(A,p):
    A=[[red(x,p) for x in row] for row in A];r=0
    for j in range(len(A)):
        k=next((k for k in range(r,len(A)) if A[k][j]),None)
        if k is None:continue
        A[k],A[r]=A[r],A[k]
        z=pow(A[r][j],-1,p);A[r]=[x*z%p for x in A[r]]
        for k in range(r+1,len(A)):
            z=A[k][j];A[k]=[(x-z*y)%p for x,y in zip(A[k],A[r])]
        r+=1
    return r
# Extra parity and residue-threshold classes beyond the narrow a<p/5 baseline.
wideodd=[(F(7,5)+2*k,F(9,5)+2*k) for k in range(2)]+[(F(11,5)+2*k,F(13,5)+2*k) for k in range(2)]
wideeven=[(F(1)+2*k,F(4,3)+2*k) for k in range(2)]+[(F(8,3)+2*k,F(3)+2*k) for k in range(2)]
for windows,pa,pb,tau in [(wideodd,1,0,F(2,5)),(wideeven,0,1,F(1,3))]:
    for a,b in windows:
        assert intervaldist(a,pa)>=tau and intervaldist(b,pa)>=tau
        assert intervaldist(2*a,pb)>=tau and intervaldist(2*b,pb)>=tau
        assert all(not a<k<b for k in range(1,7) if k%2==pa)
        assert all(not 2*a<k<2*b for k in range(1,14) if k%2==pb)
blocks=entries=poles=literal=0;covered=set();cntodd=cnteven=0
for L in [60,90,150,300,600,900]:
    I=list(range(1,4*L//3,2))+list(range(2,2*L//3+1,2));assert len(I)==L
    for p in range(isqrt(10*L)+1,2*L//3+1):
        if not prime(p):continue
        r=F(2*L,3*p);split=p%5 in (1,4)
        for par in (0,1):
            win=wideodd if par else wideeven
            if not any(a<r<b for a,b in win):continue
            for j,(a,b) in enumerate(win):
                if a<r<b:covered.add((par,j))
            assert safe(r,par)
            tau=F(2,5) if par else F(1,3)
            centers=[a for a in range(1,(p-1)//2+1) if a%2==par and F(p,5)<=a<tau*p]
            for a in centers:
                xs={0:a}
                for u in I:
                    if u==a:continue
                    if u%p==a:xs[(u-a)//p]=u
                    elif u%p==p-a:xs[-(u+a)//p]=u
                assert set(xs)=={-i for i in xs}
                keys=sorted(xs)
                for comp in (False,True):
                    if not par and comp!=split:continue
                    h={}
                    for i in keys:
                        u=xs[i]
                        for j in (1,2):
                            h[i,j]=rho(u,j,p,comp)
                            assert h[i,j]==literal_poles(u,j,p,comp)
                            poles+=1
                        if L<=90:
                            for j in (1,2):assert red(F(p**j)*D(u,j,comp)-h[i,j],p)==0
                    assert h[0,1]==h[0,2]==0
                    assert all(h[i,j]==h[-i,j] for i in keys for j in (1,2))
                    def sig(i):return 1 if i>=0 else -1
                    def M(i,j):return F(h[i,1]-h[j,1],j-i) if i!=j else sig(i)*h[i,2]
                    A=[[M(i,j) for j in keys] for i in keys]
                    for i,j in product(keys,repeat=2):
                        assert M(-i,-j)==-M(i,j);entries+=1
                        if L<=90:
                            x,y=xs[i],xs[j]
                            K=D(x,2,comp) if x==y else F(2*x,y*y-x*x)*(D(x,1,comp)-D(y,1,comp))
                            assert red(p*p*K,p)==red(sig(i)*M(i,j),p);literal+=1
                    assert rank(A,p)<len(keys)
                    blocks+=1;cntodd+=par;cnteven+=(1-par)
assert len(covered)==8
def winint(wins,weight):
    return sum(((F(2,3)/a)**2-(F(2,3)/b)**2)*weight/2 for a,b in wins)
narrow=winint(odd+even,F(1,10))
extraodd=winint(wideodd,F(1,10));extraeven=winint(wideeven,F(1,30))
C=narrow+extraodd+extraeven
assert C==F(21468147814180157,567388551123313920)
H=F(9349587257449726788845537,2708100635659264327680000)
F0=F(51485538080269332999073,8850002077317857280000)
lam=(H+F(1,6)-F(89,27)+F(77,250)+C)/F0
assert lam==F(2702611894966966719073756556902660249,23513692355012299956872755618329015906)
assert lam>F(1149,10000)
print('PASS wide blocks',blocks,'odd',cntodd,'even',cnteven,'entries',entries,'literal full rational entries',literal,'pole rows',poles,'safe ranges',len(covered),'C_ref',C,'lambda',lam)
