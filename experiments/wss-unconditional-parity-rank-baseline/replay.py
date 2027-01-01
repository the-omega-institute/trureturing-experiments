from fractions import Fraction as Q
from itertools import chain
# piecewise linear as sorted endpoint pairs (x,value), all exact.
def val(f,x):
    for (a,y),(b,z) in zip(f,f[1:]):
        if a<=x<=b:return y+(z-y)*(x-a)/(b-a)
    raise ValueError(x)
def affine(k,c,R): return [(Q(0),Q(c)),(Q(R),Q(k)*R+Q(c))]
def unary(f,g,op):
    xs=sorted(set(x for x,y in f+g)); out=[]
    for a,b in zip(xs,xs[1:]):
        fa,fb,ga,gb=val(f,a),val(f,b),val(g,a),val(g,b)
        out.append((a,op(fa,ga)))
        da,db=fa-ga,fb-gb
        if da*db<0:
            x=(a*db-b*da)/(db-da)
            out.append((x,op(val(f,x),val(g,x))))
    out.append((xs[-1],op(val(f,xs[-1]),val(g,xs[-1]))))
    return simplify(out)
def simplify(out):
    s=[]
    for (x,y) in out:
        while len(s)>=2 and (y-s[-1][1])*(s[-1][0]-s[-2][0])==(s[-1][1]-s[-2][1])*(x-s[-1][0]):s.pop()
        s.append((x,y))
    return s
def add(f,g):return unary(f,g,lambda a,b:a+b)
def sub(f,g):return unary(f,g,lambda a,b:a-b)
def scale(c,f):return [(x,c*y) for x,y in f]
def vmax(*fs):
    out=fs[0]
    for f in fs[1:]:out=unary(out,f,max)
    return out
def vmin(*fs):
    out=fs[0]
    for f in fs[1:]:out=unary(out,f,min)
    return out
def integ(f):return sum((b-a)*(y+z)/2 for (a,y),(b,z) in zip(f,f[1:]))
def running_max(f):
    old=f[0][1]; out=[f[0]]
    for (a,y),(b,z) in zip(f,f[1:]):
        if z>old>y:
            x=a+(b-a)*(old-y)/(z-y);out.append((x,old))
        old=max(old,z)
        out.append((b,old))
    return simplify(out)
def objects(theta,R):
    A=lambda k,c=0:affine(k,c,R)
    o1=vmin(A(Q(1,3)),A(0,theta));e1=vmin(A(Q(1,10)),A(0,1-theta))
    o2=vmin(A(Q(1,5)),A(0,theta));e2=vmin(A(Q(1,6)),A(0,1-theta))
    h1=vmax(A(0),sub(scale(2,add(o1,e1)),A(Q(1,15),1)))
    h2=vmax(A(0),sub(scale(2,add(o2,e2)),A(Q(2,15),1)))
    b1=vmax(A(0),sub(scale(2,vmax(o1,e1)),A(Q(1,15),1)))
    b2=vmax(A(0),sub(scale(2,vmax(o2,e2)),A(Q(2,15),1)))
    hbar=scale(Q(1,2),add(h1,h2));bbar=scale(Q(1,2),add(b1,b2))
    return hbar,bbar
def G(theta):
    M=max(5*theta,10*(1-theta));A=lambda k,c=0:affine(k,c,M)
    term1=vmax(A(0),vmin(A(0,2*theta),A(Q(2,3)),A(1,-2*(1-theta)),A(2,-2*theta)))
    term2=vmax(A(0),vmin(A(0,2*(1-theta)),A(Q(1,5)),A(1,-2*theta)))
    term3=vmax(A(0),vmin(A(0,2*theta),A(Q(2,5)),A(1,-2*(1-theta)),A(2,-2*theta)))
    term4=vmax(A(0),vmin(A(0,2*(1-theta)),A(Q(1,3)),A(1,-2*theta)))
    return integ(sub(A(0,2),scale(Q(1,2),add(add(term1,term2),add(term3,term4)))))
def solve(theta,R,c,verbose=False):
    hh,bb=objects(theta,R);zz=sub(hh,bb)
    f=vmin(affine(0,c,R),running_max(zz))
    F=integ(f); H=integ(vmin(f,zz)); B=integ(bb); gg=G(theta);bound=(H+B-gg)/F
    if verbose:
        for name,v in [('theta',theta),('R',R),('c',c),('G',gg),('B',B),('H',H),('F',F),('bound',bound),('f',f),('hbar',hh),('bbar',bb),('effective',zz)]:
            print(name,'=',v)
    return bound
if __name__=='__main__':
    for t in [Q(69,100),Q(7,10),Q(9,13),Q(18,26),Q(2,3)]:
        print(t,float(solve(t,Q(14),Q(11,20))))
    q=solve(Q(9,13),Q(14),Q(11,20),True)
    assert q==Q(59273,1062147) and q>Q(279,5000)

# Independent exact arithmetic checks of the actual two rational kernels.
from functools import lru_cache
from math import gcd,isqrt
def prime(p):return p>=2 and all(p%d for d in range(2,isqrt(p)+1))
def red(x,p):
    x=Q(x); assert x.denominator%p
    return x.numerator*pow(x.denominator,-1,p)%p
@lru_cache(None)
def S(u,l,eta,opp):
    return sum((abs(Q(j)-eta)**(-l) for j in range(-u+1,u+1) if j%2==(u+opp)%2),Q(0))
@lru_cache(None)
def D(u,l,comp):
    eta,opp=(Q(2,5),1) if comp else (Q(1,5),0)
    return S(u,l,Q(1,3),0)-S(u,l,eta,opp)
@lru_cache(None)
def K(a,b,comp):
    return D(a,2,comp) if a==b else Q(2*a,b*b-a*a)*(D(a,1,comp)-D(b,1,comp))
def rank(A,p):
    A=[row[:] for row in A];r=0
    if not A:return 0
    for j in range(len(A[0])):
        pivot=next((i for i in range(r,len(A)) if A[i][j]),None)
        if pivot is None:continue
        A[r],A[pivot]=A[pivot],A[r]
        inv=pow(A[r][j],-1,p);A[r]=[x*inv%p for x in A[r]]
        for i in range(r+1,len(A)):
            a=A[i][j]
            if a:A[i]=[(x-a*y)%p for x,y in zip(A[i],A[r])]
        r+=1
        if r==len(A):break
    return r
def claims(p,comp):
    typ=(p%5 in (1,4))
    small=(typ!=comp)
    # sign + for original split or companion inert.
    sign=1 if small else -1
    if small:l,r,odd,even=Q(1,5),Q(1,3),Q(2,3),Q(1,5)
    else:l,r,odd,even=Q(1,3),Q(3,5),Q(2,5),Q(1,3)
    return l*p,r*p,odd*p,even*p,sign
def v_p(x,p):
    x=abs(x);k=0
    while x and x%p==0:
        x//=p;k+=1
    return k
def test():
    kernel_rows=matrices=positive=nonzero_harmonic=valuation_rows=0
    for p in range(7,120):
        if not prime(p):continue
        for comp in (False,True):
            l,r,odd,even,sign=claims(p,comp)
            T=[m for m in range(2,p,2) if l<m<r]
            H=[sum(pow(m,-1,p) for m in range(1,p) if l<m<r and m%2==k)%p for k in (0,1)]
            nonzero_harmonic+=H[0]!=H[1]
            E=lambda a,m:(pow(m+a,-1,p)-pow(m-a,-1,p))%p
            O=lambda b,m:(pow(m+b,-1,p)+pow(m-b,-1,p))%p
            admissible=[u for u in range(1,min(72,p)) if u<(odd if u%2 else even)]
            for parity in (0,1):
                J=[u for u in admissible if u%2==parity]
                for a in J:
                    for b in J:
                        assert red(K(a,b,comp),p)==sign*sum(E(a,m)*O(b,m) for m in T)%p
                        kernel_rows+=1
                assert rank([[red(K(a,b,comp),p) for b in J] for a in J],p)<=len(T)
            for k in range(1,5):
                L=13*k;I=list(range(1,18*k,2))+list(range(2,8*k+1,2))
                J=[u for u in I if u<(odd if u%2 else even)]
                Jo=[u for u in J if u%2];Je=[u for u in J if not u%2]
                M=max(45*k,40*k)
                if p*p<=M:
                    # v_p(2*lcm(1,...,M)), exact without forming lcm.
                    w=0;t=p
                    while t<=M:w+=1;t*=p
                    weights={u:w for u in I}
                else:
                    weights={}
                    eta,opp=(Q(2,5),1) if comp else (Q(1,5),0)
                    for u in I:
                        outer=(p<=max(u+8*k,Q(u,2)+9*k) if u%2 else p<=u+18*k)
                        any_pole=any(((d*j-c)%p==0) for d,c,shift in [(3,1,0),(5,eta.numerator,opp)] for j in range(-u+1,u+1) if j%2==(u+shift)%2)
                        weights[u]=int(outer or any_pole)
                # p-local diagonal clearing equals the integer matrix up to invertible row/column factors.
                A=[]
                for a in I:
                    row=[]
                    for b in I:
                        row.append(red(K(a,b,comp)*p**(weights[a]+weights[b]),p))
                        valuation_rows+=1
                    A.append(row)
                ra=rank(A,p)
                baseline=max(0,2*max(len(Jo),len(Je))-len(T)-L)
                assert L-ra>=baseline
                positive+=baseline>0
                matrices+=1
    print("same-parity literal rank factor entries",kernel_rows)
    print("nonzero harmonic intervals",nonzero_harmonic,"ambient matrices",matrices,"positive unconditional baselines",positive)
    print("exact local denominator and matrix entries",valuation_rows)
    print("PASS")
if __name__=='__main__':
    test()
