#!/usr/bin/env python3
"""Numerical test of the key step of Theorem 6 (note tribonacci-periodic-limit-gaps.md, Section 7.3): families of labels that pass near the orbit of p=(3/8)1
for k periods (16 levels each) and then near the orbit of p'=(1/2)1 for K-k periods, everything before and after being the same.
Prediction: the normalised real value x(k) = beta^(J+T) R.w is, up to signs and exponentially small errors, l M^k X (1+(K-k)P) v with M elliptic
(|trace| = 8 sqrt2 - 10) and P nilpotent, so it satisfies the linear recurrence with characteristic polynomial (t^2 -/+ 1.3137.. t + 1)^2;
it is not constantly small, and zeros are rare.  The labels are exact elements of Z[beta] in (0,1); the values are 1600-bit balls.
usage: tribonacci-periodic-limit-gaps-density-family.py [K0]     (default 3); reads and writes no file; needs python-flint."""
import random, itertools, math, sys
from flint import arb, ctx, fmpz
ctx.prec=1600
def root():
    x=arb("1.8392867552141611325518525646532866004241787460975922467787586394")
    for _ in range(8): x=arb((x-(x**3-x**2-x-1)/(3*x*x-2*x-1)).mid())
    return x+arb(0,arb(2)**(-ctx.prec+20))
b=root(); f=[1/b,1/b**2,1/b**3]; g=[arb(1),b-1,1/b]; fg=sum(x*y for x,y in zip(f,g)); G=[x/fg for x in g]     # f.G = 1, S G = beta G
S=lambda v:[v[0]+v[1],v[0]+v[2],v[0]]
Si=lambda v:[v[2],v[0]-v[2],v[1]-v[2]]
dot=lambda u,v:sum((x*y for x,y in zip(u,v)),arb(0))
def it(F,v,n):
    for _ in range(n): v=F(v)
    return v
def realR(m,nu):
    """R_a = (-1)^{m_a} r_a(y), y = nu 1 - m"""
    y=[nu-t for t in m]; ys=[y]; n=0
    while max(abs(t).mid() for t in ys[-1])>arb(2)**-150: ys.append(S(ys[-1])); n+=1; assert n<4000
    r=f[:]
    for z in reversed(ys[1:]): c=[(t*arb.pi()).cos() for t in z]; r=[dot(c,r)/b,r[0]/b,r[1]/b]
    return [t if int(q)%2==0 else -t for t,q in zip(r,m)]
rnd=random.Random(5); eps=0.05; K0,L=int(sys.argv[1]) if len(sys.argv)>1 else 3,10; K=2*K0+L; T=16*K
p=[arb(3)/8]*3; pp=[arb(1)/2]*3; tau=dot(f,[x-y for x,y in zip(pp,p)])          # h = p + tau G = p' + s_h,  s_h in E^s
two_c=8*arb(2).sqrt()-10
def past(J):
    N=it(S,[1,1,1],J)[0]
    while True:
        t=arb(rnd.randrange(int(0.05*N),int(0.5*N))); v=[t*x-y for x,y in zip(G,p)]; q=[int((x+arb(1)/2).floor().unique_fmpz()) for x in v]
        c=dot(f,[x+y for x,y in zip(p,q)]); s=[x+y-c*z for x,y,z in zip(p,q,G)]
        if all(abs(x)<eps for x in s): return q
def future(size):
    while True:
        a,c=rnd.uniform(-size,size),rnd.uniform(-size,size); v=[arb(a),arb(c),-(f[0]*a+f[1]*c)/f[2]]; q=[int((x-y+arb(1)/2).floor().unique_fmpz()) for x,y in zip(v,pp)]
        if abs(dot(f,[x+y for x,y in zip(pp,q)]))<eps: return q
print(f"K0 = {K0}, K = {K}, k = {K0}..{K0+L-1}, T = {T} levels"); worst=0
for trial in range(4):
    J=60+trial; q=past(J); qq=future(300.0); X=[]; sizes=[]
    for k in range(K0,K0+L):
        u2=-dot(f,[x+y for x,y in zip(pp,qq)]); u=b**(-16*k)*(tau+b**(-16*(K-k))*u2); nu=b**(-J)*(dot(f,[x+y for x,y in zip(p,q)])+u)
        one=it(S,[1,1,1],J+T); Y=[nu*t for t in one]; M=[int((x-y+arb(1)/2).floor().unique_fmpz())-t for x,y,t in zip(Y,pp,qq)]
        m=it(Si,M,J+T); d=dot(f,m)-nu; assert abs(d)<arb(2)**-800 and 0<nu<1            # an exact label
        nue=dot(f,m); R=realR(m,nue); assert (R[0]+R[1]+R[2]).contains(0)
        x=(R[0]-R[2])*b**(J+T); X.append(x); sizes.append(len(str(abs(m[0]))))
    xs=[float(x.mid()) for x in X]; sc=max(abs(t) for t in xs)
    best=(9,None)
    for sg in itertools.product((1,-1),repeat=4):
        for c2 in (float(two_c.mid()),-float(two_c.mid())):
            co=[1,-2*c2,2+c2*c2,-2*c2,1]; res=0
            for i in range(L-4):      # the sign pattern must be a character of k up to a global sign: s_k = s^k
                res=max(res,abs(sum(co[j]*xs[i+j]*(sg[0]**(i+j)) for j in range(5))))
            best=min(best,(res/sc,(sg[0],c2)))
    print(f"  J = {J}, labels with |m| ~ 10^{sizes[0]}..10^{sizes[-1]}: x(k)/max =",["%.4f"%(t/sc) for t in xs], " recurrence residual %.1e"%best[0]); worst=max(worst,best[0])
tol=float(b.mid())**(-4*K0)
print("RESULT:","every recurrence residual below beta^(-4 K0) = %.1e"%tol if worst<tol else "FAILED"); sys.exit(0 if worst<tol else 1)
