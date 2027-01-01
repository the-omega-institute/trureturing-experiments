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
from sympy import Matrix
from math import gcd,lcm
from functools import reduce
def redm(x,m):
    x=F(x);assert gcd(x.denominator,m)==1
    return x.numerator*pow(x.denominator,-1,m)%m
def dist(x,par):
    k=int(x);return min(abs(x-j) for j in range(k-3,k+4) if j%2==par)
def common_z(H,keys):
    pos=[i for i in keys if i>=0]
    P=Matrix([[int(abs(i)==j) for j in pos] for i in keys])
    HH=Matrix(H)
    Z=(HH*P).nullspace()
    assert Z
    z=P*Z[0];dd=lcm(*(int(x.q) for x in z))
    zz=[int(x*dd) for x in z]
    gg=reduce(gcd,map(abs,zz));assert gg
    zz=[x//gg for x in zz]
    assert HH*Matrix(zz)==Matrix([0]*len(keys)) and zz==zz[::-1]
    return zz
panels=blocks=rows=entries=pairs=zeros=0
for L in [60,90,120,180]:
    I=list(range(1,4*L//3,2))+list(range(2,2*L//3+1,2))
    assert len(I)==L
    ps=[p for p in range(isqrt(10*L)+1,2*L//3+1) if prime(p)]
    # deterministic spread of primes, covering multiple residue classes and widths
    ps=ps[::max(1,len(ps)//4)]
    for p in ps:
        mod=p*p;r=F(2*L,3*p)
        for comp in (False,True):
            # Literal global p-local normalized integral matrix U.
            D1=[D(x,1,comp) for x in I];D2=[D(x,2,comp) for x in I]
            U=[]
            for i,x in enumerate(I):
                row=[]
                for j,y in enumerate(I):
                    K=D2[i] if i==j else F(2*x,y*y-x*x)*(D1[i]-D1[j])
                    Z=F(mod)*K/(2*x if x%p else 1)
                    u=redm(Z,mod)
                    if (x*x-y*y)%p:assert u%p==0;zeros+=1
                    row.append(u)
                U.append(row)
            for parity in (0,1):
                wide=(comp==(p%5 in (1,4)))
                tau=F(2,5) if parity else F(1,3) if wide else F(1,5)
                w=min(tau,dist(r,parity),dist(2*r,1-parity))
                centers=[a for a in range(1,(p-1)//2+1) if a%2==parity and a<w*p]
                if not centers:continue
                # build actual square classes and common pole arrays
                CL=[];base=None
                for a in centers:
                    xi={0:a}
                    for x in I:
                        if x==a:continue
                        if x%p==a:xi[(x-a)//p]=x
                        elif x%p==p-a:xi[-(x+a)//p]=x
                    keys=sorted(xi);assert keys==sorted(-i for i in keys)
                    uu=[literal_poles(xi[i],1,p,comp) for i in keys]
                    ww=[literal_poles(xi[i],2,p,comp) for i in keys]
                    assert uu==uu[::-1] and ww==ww[::-1] and uu[keys.index(0)]==ww[keys.index(0)]==0
                    assert all(uu[j]==rho(xi[i],1,p,comp) and ww[j]==rho(xi[i],2,p,comp) for j,i in enumerate(keys))
                    if base is None:base=(keys,uu,ww)
                    else:assert (keys,uu,ww)==base
                    hh=[D(xi[i],1,comp)-uu[j]/p for j,i in enumerate(keys)]
                    assert all(redm(hh[j]-hh[-j-1],p)==0 for j in range(len(keys)))
                    H=[[F(uu[i]-uu[j],keys[j]-keys[i]) if i!=j else (1 if keys[i]>=0 else -1)*ww[i] for j in range(len(keys))] for i in range(len(keys))]
                    if not CL:z=common_z(H,keys)
                    assert any(v%p for v in z)
                    loc=[I.index(xi[i]) for i in keys]
                    lam=[F(1)+F(i*p,2*a) for i in keys];assert all(redm(l,p)==1 for l in lam)
                    for k,l in product(range(len(keys)),repeat=2):
                        G=F(hh[k]-hh[l],keys[l]-keys[k]) if k!=l else F(0)
                        lhs=2*a*redm(lam[k],mod)*redm(lam[l],mod)*U[loc[k]][loc[l]]%mod
                        rhs=redm(H[k][l]+p*G,mod)
                        assert lhs==rhs
                        entries+=1
                    CL.append((a,loc,lam));blocks+=1
                # Global row/column scaling by λ for selected classes, 1 elsewhere.
                scal=[1]*L
                for a,loc,ls in CL:
                    for x,t in zip(loc,ls):scal[x]=redm(t,mod)
                U1=[[scal[i]*U[i][j]*scal[j]%mod for j in range(L)] for i in range(L)]
                for a,loc,ls in CL:
                    for j in range(L):
                        assert sum(z[k]*U1[x][j] for k,x in enumerate(loc))%p==0
                        assert sum(U1[j][x]*z[k] for k,x in enumerate(loc))%p==0
                        rows+=2
                for a,loc,ls in CL:
                    for b,loc2,ls2 in CL:
                        assert sum(z[k]*U1[x][y]*z[l] for k,x in enumerate(loc) for l,y in enumerate(loc2))%mod==0
                        pairs+=1
                # Disjoint supports and unit coordinate => extend to basis over Z_(p).
                assert len({x for a,loc,ls in CL for x in loc})==sum(len(loc) for a,loc,ls in CL)
                panels+=1
print('PASS p² common primitive reflection panels',panels,'blocks',blocks,'block expansion entries',entries,'all global null pairings',rows,'p² mutual pairings',pairs,'offsquare zero checks',zeros)
