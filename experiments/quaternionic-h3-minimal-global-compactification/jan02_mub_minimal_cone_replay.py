NORMALIZED=False
from math import isqrt
from fractions import Fraction
from itertools import product
from collections import Counter
S=10**40
def ceil(a,b): return -((-a)//b)
class I:
    __slots__=('l','h')
    def __init__(self,v=0,h=None):
        if h is not None:self.l,self.h=v,h
        elif isinstance(v,I): self.l,self.h=v.l,v.h
        else:
            q=Fraction(v);self.l=q.numerator*S//q.denominator;self.h=ceil(q.numerator*S,q.denominator)
    def __add__(a,b):
        b=I(b);return I(a.l+b.l,a.h+b.h)
    __radd__=__add__
    def __neg__(a):return I(-a.h,-a.l)
    def __sub__(a,b):return a+-I(b)
    def __rsub__(a,b):return I(b)+-a
    def __mul__(a,b):
        b=I(b);xs=[a.l*b.l,a.l*b.h,a.h*b.l,a.h*b.h];return I(min(xs)//S,ceil(max(xs),S))
    __rmul__=__mul__
    def __truediv__(a,b):
        b=I(b)
        if b.l<=0<=b.h:raise ValueError("zero denom")
        rec=I(S*S//b.h,ceil(S*S,b.l))
        return a*rec
    def __pow__(a,n):
        if n==0:return I(1)
        if n==2:
            return I(0 if a.l<=0<=a.h else min(a.l*a.l,a.h*a.h)//S,ceil(max(a.l*a.l,a.h*a.h),S))
        return a**2 * a**(n-2) if n>=2 else a
    def sqrt(a):
        if a.h<0:raise ValueError("negative")
        lo=isqrt(max(a.l,0)*S);hi=isqrt(a.h*S)
        if hi*hi!=a.h*S:hi+=1
        return I(lo,hi)
    def nz(a):return a.l>0 or a.h<0
    def negative(a):return a.h<0
    def mid(a):return (a.l+a.h)/2/S
    def __repr__(a):return f"[{a.l/S:.4g},{a.h/S:.4g}]"
class C:
    __slots__=('r','i')
    def __init__(self,r=0,i=0):
        self.r,self.i=I(r),I(i)
    def __add__(a,b):return C(a.r+b.r,a.i+b.i)
    def __mul__(a,b):
        if not isinstance(b,C):return C(a.r*b,a.i*b)
        return C(a.r*b.r-a.i*b.i,a.r*b.i+a.i*b.r)
    def conj(a):return C(a.r,-a.i)
    def __pow__(a,n):
        if n==0:return C(1)
        if n==1:return a
        return a*a**(n-1)
    def norm(a):return a.r**2+a.i**2
def prod(a):return a[0]*a[1]*a[2]
def csum(a):return a[0]+a[1]+a[2]
SQ3=I(3).sqrt()
def face(r,t,e,f):
    p=r*t
    A=3+2*SQ3*(r+t)+3*p
    v=3*(1-p)**2 / (2*(A+(A**2+3*(1-p)**2).sqrt()))
    k=-e*f*p.sqrt()
    d=(2*v).sqrt()
    m=[k-d,k,k+d]
    x=[(1+q)/2 for q in m]
    kr=-e*(p+I(Fraction(2,3))*v*SQ3*r).sqrt()
    kt=-f*(p+I(Fraction(2,3))*v*SQ3*t).sqrt()
    da=(kt-kr)/2;db=(kt+kr)/2
    def triangle(x,delta):
        y=[x[(i+1)%3]*x[(i+2)%3] for i in range(3)]
        re=y[2]-y[0]-y[1];im=SQ3*delta
        return [C(2*y[0]),C(re,im),C(-2*y[0]-re,-im)]
    L=triangle(x,da);N=triangle([1-q for q in x],db)
    return m,x,L,[a*b for a,b in zip(L,N)]
def gates(t,sgn,ratios):
    r=[t*a for a in ratios]
    e,f,h=sgn
    m,x,L,T=face(r[0],r[1],e,f)
    n,y,M,U=face(r[0],r[2],e,h)
    o,z,N,V=face(r[1],r[2],f,h)
    for a,b,c in zip(m,n,o):
        if (1-a**2-b**2-c**2+2*a*b*c).negative():return 'Gram'
    # Cross mass and BARG using exact scaled triangles.
    w=[c-a*b for a,b,c in zip(m,n,o)]
    R=[a.conj()*b for a,b in zip(T,U)]
    P=prod(R);Q=csum([a*b for a,b in zip(R,w)])
    if (P.conj()*Q**3).i.nz():return 'I'
    B=[a*c*b.conj() for a,b,c in zip(L,M,N)]
    BP=prod(B);BQ=csum([a*(1+b+c+d) for a,b,c,d in zip(B,m,n,o)])
    if (BP.conj()*BQ**3).i.nz():return 'BARG'
    ell=[a*(1-a)*b*(1-b) for a,b in zip(x,y)]
    lam2=256*ell[1]*ell[2];D=prod(ell)
    if NORMALIZED and Q.norm().l>0:
        den=lam2.sqrt()*P.norm().sqrt()*Q.norm()
        Z0=[P.conj()*a*Q**2 for a in R]
        Z1=[C(a.r/den,a.i/den) for a in Z0]
        for i,j,k in [(0,1,2),(0,2,1),(1,2,0)]:
            J0=w[i]**2*ell[j]+w[j]**2*ell[i]-2*w[i]*w[j]*Z1[k].r-16*Z1[k].i**2
            if J0.nz():return 'Jnormalized'
    T0=lam2**2*D*Q.norm()
    Z=[P.conj()*a*Q**2 for a in R]
    for i,j,k in [(0,1,2),(0,2,1),(1,2,0)]:
        J=T0**2*(w[i]**2*ell[j]+w[j]**2*ell[i])-2*T0*w[i]*w[j]*Z[k].r-16*Z[k].i**2
        if J.nz():return 'J'
    return None

def run(ratios=(1,4,10000),limit=500000):
    # exclusion low t by max r <=5/28, high by Gram r1r2+r1r3+r2r3+2r1r2r3>=1.
    lo=Fraction(5,28*max(ratios));hi=Fraction(9,2000)
    assert sum(hi*hi*ratios[i]*ratios[j] for i,j in [(0,1),(0,2),(1,2)])>1
    todo=[(lo,hi,[(1,a,b) for a,b in product((-1,1),repeat=2)],0)]
    count=Counter();bad=[];n=0;maxdepth=0
    while todo:
        a,b,signs,depth=todo.pop();n+=1;maxdepth=max(maxdepth,depth)
        t=I(I(a).l,I(b).h)
        rem=[]
        for s in signs:
            try:g=gates(t,s,ratios)
            except ValueError:g=None
            if g:count[g]+=1
            else:rem.append(s)
        if rem:
            if depth>=40 or n>=limit:
                bad.append((a,b,rem,depth))
                if n>=limit:break
            else:
                m=(a+b)/2
                todo.append((m,b,rem,depth+1));todo.append((a,m,rem,depth+1))
        if n%10000==0:print(n,'remaining',len(todo),count,'depth',maxdepth,flush=True)
    print('FINAL',ratios,'nodes',n,'maxdepth',maxdepth,'gate counts',count,'unresolved',len(bad),'todo',len(todo),flush=True)
    if bad:print(bad[:5])
    assert not bad and not todo


import sys,time

def run_cone(b2=(Fraction(39,10),Fraction(41,10)),b3=(Fraction(9500),Fraction(10500)),limit=200000,hi=None):
    lo=Fraction(5,28)/b3[1]
    sig=b2[0]+b3[0]+b2[0]*b3[0]
    if hi is None:hi=Fraction(S,I(sig).sqrt().l)+Fraction(1,10**10)
    assert hi*hi*(b2[0]+b3[0]+b2[0]*b3[0])>1
    initial=[(lo,hi),b2,b3]
    todo=[(initial,[(1,a,b) for a,b in product((-1,1),repeat=2)],0)]
    count=Counter();bad=[];n=0;maxdepth=0
    ts=time.monotonic()
    while todo:
        box,signs,depth=todo.pop();n+=1;maxdepth=max(maxdepth,depth)
        v=[I(I(a).l,I(b).h) for a,b in box];t=v[0];ratios=(1,v[1],v[2])
        rem=[]
        # Middle Gram necessary at all t, including any high product. More robust interval test.
        r=[t*a for a in ratios]
        g=1-r[0]*r[1]-r[0]*r[2]-r[1]*r[2]-2*r[0]*r[1]*r[2]
        if g.h<=0:count['Middle']+=len(signs)
        elif (t*ratios[2]).h<=I(Fraction(5,28)).l:count['Low']+=len(signs)
        else:
            for s in signs:
                try:g=gates(t,s,ratios)
                except ValueError:g=None
                if g:count[g]+=1
                else:rem.append(s)
        if rem:
            if depth>=50 or n>=limit:
                bad.append((box,rem,depth))
                if n>=limit:break
            else:
                # split largest relative uncertainty
                idx=max(range(3),key=lambda j:(box[j][1]-box[j][0])/(box[j][1]+box[j][0]))
                a,b=box[idx]
                m=(a+b)/2
                left=box.copy();right=box.copy();left[idx]=(a,m);right[idx]=(m,b)
                todo.append((right,rem,depth+1));todo.append((left,rem,depth+1))
        if n%10000==0:print(n,'remaining',len(todo),count,'depth',maxdepth,'s',time.monotonic()-ts,flush=True)
    print('FINAL',b2,b3,'nodes',n,'maxdepth',maxdepth,'gate counts',count,'unresolved',len(bad),'todo',len(todo),'s',time.monotonic()-ts,flush=True)
    if bad:print(bad[:5])
    assert not bad and not todo


if __name__=='__main__':
    args=sys.argv[1:]
    if not args or 'wide' in args:
        run_cone(hi=Fraction(47,10000))
    if 'narrow' in args:
        run_cone((Fraction(399,100),Fraction(401,100)),(Fraction(9990),Fraction(10010)),hi=Fraction(47,10000))
    if 'rays' in args:
        NORMALIZED=True
        for a,b in [(2,3),(2,20),(4,100),(4,1000),(3,10),(10,100),(Fraction(3,2),10)]:
            run_cone((Fraction(a),Fraction(a)),(Fraction(b),Fraction(b)),limit=10000)
