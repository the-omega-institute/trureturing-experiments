from fractions import Fraction as Q
from math import gcd, lcm
from itertools import product
import sympy as S

def mod(x,p,k):
    x=Q(x); M=p**k
    assert x.denominator%p
    return x.numerator*pow(x.denominator,-1,M)%M

def val(x,p):
    x=Q(x)
    if not x:return 10**9
    a,b=abs(x.numerator),x.denominator;v=0
    while a%p==0:a//=p;v+=1
    while b%p==0:b//=p;v-=1
    return v

def sums(x,j,d,c,par):
    if not x:return Q(0)
    return sum((Q(d,abs(d*k-c))**j for k in range(-x-2,x+3) if abs(d*k-c)<d*x and k%2==par%2),Q(0))
def D(x,j,c,opp):
    return sums(x,j,3,1,x)-sums(x,j,5,c,x+opp)
def B(i,p,j,c,opp):
    x=abs(i)*p
    return sums(x,j,3,1,i+1)-sums(x,j,5,c,i+1+opp)
def g(a,j,p):
    k=j-1
    cs=[c for c in range(2,p,2) if Q(p,5)<c<Q(p,3)]
    small=[c for c in range(-p,p+1) if c%2==0 and abs(c)<Q(p,5)]
    t=sum((1/(Q(c)-Q(p,3)-a)**j+(-1)**k/(Q(c)-Q(p,3)+a)**j for c in cs),Q(0))
    t+=Q(2*p,15)*j*sum((1/Q(c-a)**(j+1) for c in small),Q(0))
    return (-1)**k*t
panels=0;trans=0
for p in list(S.primerange(31,101)):
    c,opp=(1,0) if p%5 in (1,4) else (2,1)
    ds=[D(1,j,c,opp)-g(1,j,p) for j in [1,2,3]]
    assert val(ds[1],p)>=2
    for a in range(1,2*p//3+1,2):
        if 3*a>=2*p:continue
        for j in [1,2,3]:assert val(D(a,j,c,opp)-g(a,j,p)-ds[j-1],p)>=2
        for i in [-3,-2,-1,0,1,2,3]:
            x=a+i*p
            u=p*(B(i,p,1,c,opp)+i*i*p*p*ds[2])
            w=p*p*((1 if i>0 else -1 if i<0 else 0)*B(i,p,2,c,opp)-2*i*p*ds[2])
            assert val(u,p)>=0 and val(w,p)>=0
            assert val(D(abs(x),1,c,opp)-g(x,1,p)-(D(a,1,c,opp)-g(a,1,p))-u/p,p)>=3
            assert val((1 if x>0 else -1)*D(abs(x),2,c,opp)-g(x,2,p)-w/(p*p),p)>=2
            trans+=1
        panels+=1
print('literal interpolation',panels,'shifted translations',trans)

def nullmod(mat,p,n):
    a=[list(row) for row in mat];r=0;piv=[]
    for j in range(n):
        k=next((k for k in range(r,len(a)) if a[k][j]%p),None)
        if k is None:continue
        a[r],a[k]=a[k],a[r]
        v=pow(a[r][j]%p,-1,p);a[r]=[x*v%p for x in a[r]]
        for k in range(len(a)):
            if k==r:continue
            v=a[k][j]%p
            if v:a[k]=[(x-v*y)%p for x,y in zip(a[k],a[r])]
        piv.append(j);r+=1
        if r==len(a):break
    out=[]
    for free in range(n):
        if free in piv:continue
        v=[0]*n;v[free]=1
        for i,j in enumerate(piv):v[j]=(-a[i][free])%p
        out.append(v)
    return out
def sqkernel(T,p):
    sq={a*a%p for a in T};C=[c for c in range((p+1)//2) if c*c%p not in sq]
    M=[[pow((c*c-a*a)%p,-1,p) for a in T] for c in C]
    return C,nullmod(M,p,len(T))
def nearest(x,par):
    return min(abs(x-i) for i in range(-2,int(x)+4) if i%2==par)
full=0;pair1=0;pair2=0;decomp=0;ndim=0;added=0
for p in [41,43,61,67,71,73,79,83]:
    c,opp=(1,0) if p%5 in (1,4) else (2,1)
    L=3*round(Q((5 if p<79 else 7)*p,6))
    assert p*p>10*L
    r=Q(2*L,3*p)
    wo=min(Q(2,3),nearest(r,1),nearest(2*r,0))
    assert wo>Q(1,2)
    I=[a for a in range(1,4*L//3+1,2)]+[a for a in range(2,2*L//3+1,2)]
    assert len(I)==L
    T=[a for a in range(1,p,2) if a<p*wo]
    assert len(set(a*a%p for a in T))==len(T)
    shifts=[i for i in range(-10,11) if abs(T[0]+i*p) in I]
    assert shifts==[-i for i in reversed(shifts)] and 0 in shifts
    for a in T:
        assert shifts==[i for i in range(-10,11) if abs(a+i*p) in I]
        assert {abs(a+i*p) for i in shifts}=={x for x in I if (x*x-a*a)%p==0}
    added+=sum(a>p/2 for a in T)
    ds=D(1,3,c,opp)-g(1,3,p)
    u={i:p*(B(i,p,1,c,opp)+i*i*p*p*ds) for i in shifts}
    w={i:p*p*((1 if i>0 else -1 if i<0 else 0)*B(i,p,2,c,opp)-2*i*p*ds) for i in shifts}
    H=S.Matrix([[Q(u[i]-u[j],j-i) if i!=j else w[i] for j in shifts] for i in shifts])
    E=S.Matrix([[int(abs(i)==j) for j in sorted(set(map(abs,shifts)))] for i in shifts])
    assert (H*E).nullspace()
    raw=E*(H*E).nullspace()[0]; den=lcm(*(int(x.q) for x in raw));z0=[int(x*den) for x in raw]
    gg=gcd(*z0);z=[x//gg for x in z0];assert any(v%p for v in z)
    assert H*S.Matrix(z)==S.zeros(len(shifts),1)
    C,rs=sqkernel(T,p);assert len(rs)>=2*len(T)-(p+1)//2 and rs
    ndim+=len(rs)
    sel=[abs(a+i*p) for a in T for i in shifts];assert len(set(sel))==len(sel)
    # Matrix p^2 S on all rows and selected columns, symmetric contacts.
    vals={x:D(x,1,c,opp) for x in I};ds2={x:D(x,2,c,opp) for x in sel}
    M=p**4
    Sscaled=lambda x,y: Q(p*p)*((vals[x]-vals[y])/Q(y*y-x*x) if x!=y else ds2[x]/Q(2*x))
    MM=[[mod(Sscaled(x,y),p,4) for y in sel] for x in I]
    idx={a:j for j,a in enumerate(I)}
    # exact S decomposition at every selected entry, using signed nodes
    gv={(a+i*p,j):g(a+i*p,j,p) for a in T for i in shifts for j in [1,2]}
    for a in T:
     for b in T:
      for i in shifts:
       for j in shifts:
        x,y=a+i*p,b+j*p
        aa,bb=abs(x),abs(y)
        SG=(gv[x,1]-gv[y,1])/Q(y*y-x*x) if x!=y else gv[x,2]/Q(2*x)
        if x==y: SU=w[i]/Q(2*x*p*p)
        elif a==b: SU=Q(u[i]-u[j],j-i)/Q(p*p*(2*a+(i+j)*p))
        else: SU=(u[i]-u[j])/Q(p*(y*y-x*x))
        assert val(Sscaled(aa,bb)-p*p*(SG+SU),p)>=4
        decomp+=1
    Z=[]
    for ai,a in enumerate(T):
        Z.append([z[j] if bi==ai else 0 for bi in range(len(T)) for j in range(len(shifts))])
    Y=[]
    for rv in rs:
        hs=[Q(rv[ai],2*a)+sum((Q(2*a*rv[bi],a*a-b*b) for bi,b in enumerate(T) if bi!=ai),Q(0)) for ai,a in enumerate(T)]
        Y.append([mod(z[j]*(rv[ai]+i*p*hs[ai]),p,4) for ai,a in enumerate(T) for j,i in enumerate(shifts)])
    def mv(v):return [sum(x*y for x,y in zip(row,v))%M for row in MM]
    def dot(v,w):return sum(x*w[idx[a]] for x,a in zip(v,sel))%M
    mz=[mv(v) for v in Z];my=[mv(v) for v in Y]
    assert all(x%p==0 for w0 in mz for x in w0)
    assert all(x%(p*p)==0 for w0 in my for x in w0)
    for v in Z:
        for ww in mz:assert dot(v,ww)%p**2==0;pair1+=1
        for ww in my:assert dot(v,ww)%p**3==0;pair2+=1
    for v in Y:
        for ww in my:assert dot(v,ww)%p**4==0;pair2+=1
    full+=(len(Z)+len(Y))*len(I)
    print('p,L,T,d,shifts',p,L,len(T),len(Y),shifts,flush=True)
print('PASS full contacts',full,'first mutual',pair1,'second mutual',pair2,'decomp',decomp,'second dimension',ndim,'added centers',added)

def integ(a,b,s,t):
    return s*(1/a-1/b)+t*(1/a**2-1/b**2)/2
I=Q(0);cells=[]
for k in range(21):
    K=Q(2*k)
    seg=[(K+Q(1,4),K+Q(1,3),Q(4),-1-4*K),
         (K+Q(1,3),K+Q(1,2),Q(-2),1+2*K),
         (K+Q(3,2),K+Q(5,3),Q(2),-3-2*K),
         (K+Q(5,3),K+Q(7,4),Q(-4),7+4*K)]
    for a,b,s,t in seg:
        a=max(a,Q(1));b=min(b,Q(41))
        if a<b:I+=integ(a,b,s,t);cells.append((a,b,s,t))
new=Q(2,9)*I
print('cells',len(cells),'new exact',new,float(new))
assert new>Q(413,125000)
assert len(cells)==80
G=Q(89,27);B=Q(661,1638)
H=Q(4861979401447321565026384690618811,1353474472921637572665409536000000)
F=Q(597288701044557578327985152181,105165071711082950479052800000)
base=H+B-G+Q(77,250)+Q(73371,10**6)+Q(13,540)
safe=Q(413,125000)
C=G-B-Q(77,250)-Q(73371,10**6)-Q(13,540)-safe
assert C==Q(9041783,3640000)
res=(H-C)/F
assert res==Q(10499581809752745307708991621557277,53809739077104192231568182359986290)>Q(1951,10000)
assert (Q(8,3)-C)/5==Q(1994651,54600000)>Q(365,10000)
print('PASS 80 exact affine segments and global/classwise density fractions',res)
