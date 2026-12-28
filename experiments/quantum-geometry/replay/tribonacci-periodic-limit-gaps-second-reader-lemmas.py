#!/usr/bin/env python3
"""Second reader: Lemmas 1, 2, 3 of Section 6 of the note tribonacci-periodic-limit-gaps.md, checked independently.
Lemma 1: exact, in the ring of Laurent polynomials in a = e^{i z_A}, b = e^{i z_B}, c = e^{i z_C} (Gaussian rationals): four steps of r(y) = beta^{-1} C(Sy) r(Sy),
the constraint at the upper level eliminates R_A.  Lemma 2: G >= U on a grid and by the two identities used.  Lemma 3: the interval for w_2/w_1 on random data.
No arguments; reads and writes no file; standard library only."""
from fractions import Fraction as Q
import random, math
# Laurent polynomials: dict exponent triple -> (re, im) as Fractions
def add(p,q,s=1):
    r=dict(p)
    for k,(x,y) in q.items():
        u,v=r.get(k,(0,0)); u+=s*x; v+=s*y
        if u or v: r[k]=(u,v)
        else: r.pop(k,None)
    return r
def mul(p,q):
    r={}
    for k,(x,y) in p.items():
        for l,(u,v) in q.items():
            m=(k[0]+l[0],k[1]+l[1],k[2]+l[2]); s,t=r.get(m,(0,0)); r[m]=(s+x*u-y*v,t+x*v+y*u)
    return {k:v for k,v in r.items() if v!=(0,0)}
H=Q(1,2)
def cosq(n,e):
    """cos(pi n/2 + e.z), n integer"""
    c,s=[(1,0),(0,1),(-1,0),(0,-1)][n%4]                  # e^{i pi n/2}
    p={tuple(e):(H*c,H*s)}; return add(p,{tuple(-x for x in e):(H*c,-H*s)})
sinq=lambda n,e: cosq(n-1,e)
S=((1,1,0),(1,0,1),(1,0,0)); one=(1,1,1)
app=lambda v:(v[0]+v[1],v[0]+v[2],v[0])
sm=lambda E,F,s=1:tuple(x+s*y for x,y in zip(E,F))
# z = x_2; components of x_j as linear forms in (z_A,z_B,z_C)
zA,zB,zC=(1,0,0),(0,1,0),(0,0,1)
x={2:(zA,zB,zC)}
x[1]=(zC,sm(zA,zC,-1),sm(zB,zC,-1))                       # S^{-1}
f=lambda v:(sm(v[0],v[1]),sm(v[0],v[2]),v[0])
x[3]=f(x[2]); x[4]=f(x[3]); assert f(x[1])==x[2]
n={0:one}
for j in range(1,5): n[j]=app(n[j-1])
assert n[4]==(13,11,7) and x[4][0]==(2,1,1)
# matrix product C_1 C_2 C_3 C_4 with C_j = C(S^{4i+j}y), pi*(S^{4i+j}y)_a = (pi/2) n_j,a + x_j,a   (m^{(i)} = 0 without loss: signs)
Z={};ONE={(0,0,0):(Q(1),Q(0))}
def C(j): return [[cosq(n[j][a],x[j][a]) for a in range(3)],[ONE,Z,Z],[Z,ONE,Z]]
def mm(A,B): return [[add(add(mul(A[i][0],B[0][j]),mul(A[i][1],B[1][j])),mul(A[i][2],B[2][j])) for j in range(3)] for i in range(3)]
Pm=mm(mm(C(1),C(2)),mm(C(3),C(4)))
# upper level: S^4 y = (1/2) one + delta S^4 one - m', m' = -(6,5,3): signs (+,-,-); R_a = sgn_a r_a; constraint sum_a sin(pi (S^4 y)_a) r_a = 0
sg=(1,-1,-1); con=[sinq(n[4][a],x[4][a]) for a in range(3)]
for a in range(3): assert con[a]==(lambda c:{k:(sg[a]*u,sg[a]*v) for k,(u,v) in c.items()})(cosq(0,x[4][a])), "constraint must be sum cos(x_4a) R_a = 0"
cosx=[cosq(0,x[4][a]) for a in range(3)]
# r_A = R_A = -(cos x_B R_B + cos x_C R_C)/cos X ; lower level R = r (signs of (1/2)one are +)
X=cosx[0]; M=[]
for i in (1,2):
    row=[]
    for j in (1,2): row.append(add({k:(sg[j]*u,sg[j]*v) for k,(u,v) in mul(Pm[i][j],X).items()},mul(Pm[i][0],cosx[j]),-1))
    M.append(row)                                          # cos X * (matrix on (R_B,R_C))
c0=lambda e:cosq(0,e); s0=lambda e:sinq(0,e); sc=lambda t,p:{k:(t*u,t*v) for k,(u,v) in p.items()}
zAB=sm(zA,zB); zBmC=sm(zB,zC,-1)
G=[[add(X,sc(4,mul(mul(c0(zA),s0(zAB)),s0(zC)))),sc(2,mul(c0(zA),c0(zBmC)))],[sc(2,mul(s0(zAB),s0(zC))),c0(zBmC)]]
ok1=any(all(M[i][j]==sc(s,G[i][j]) for i in range(2) for j in range(2)) for s in (1,-1))
sign=[s for s in (1,-1) if all(M[i][j]==sc(s,G[i][j]) for i in range(2) for j in range(2))]
det=add(mul(G[0][0],G[1][1]),mul(G[0][1],G[1][0]),-1); ok1b=det==mul(X,c0(zBmC))
print(f"Lemma 1: four-step matrix equals {sign} beta^-4 G_i exactly: {ok1}; det G_i = cos(z_B-z_C)/cos X exactly: {ok1b}")
# Lemma 2
id1=add(c0(sm(zAB,zC,-1)),c0(add_:=sm(sm(zA,zB,-1),zC)))==sc(2,mul(c0(zA),c0(zBmC)))
print("Lemma 2: 2 cos z_A cos(z_B-z_C) = cos(z_A+z_B-z_C)+cos(z_A-z_B+z_C) exactly:",id1)
rng=random.Random(3); bad=0; low=9
def Gm(z):
    a,b,c=z; X=2*a+b+c; k=math.cos(X); return [[1+4*math.cos(a)*math.sin(a+b)*math.sin(c)/k,2*math.cos(a)*math.cos(b-c)/k],[2*math.sin(a+b)*math.sin(c)/k,math.cos(b-c)/k]],X
for _ in range(200000):
    z=[rng.random() for _ in range(3)]; t=rng.random()*math.pi/2*0.999999/(2*z[0]+z[1]+z[2]); g,X=Gm([t*v for v in z])
    low=min(low,g[0][0]-1,g[0][1]-2,g[1][0],g[1][1]-1)
print(f"   200000 random positive z with X < pi/2: min of the entries of G - U = {low:.2e} (must be >= 0 up to rounding)"); bad+=low<-1e-9
# Lemma 3: n blocks with X_i = X beta^{-4 j}
b=1.8392867552141612; viol=0; tight=[9e9,0]
gv=(1.1374531,0.9546529,0.6184201)
for _ in range(20000):
    n_=rng.randint(1,8); X=rng.random()*1.0; Xi=[X*b**(-4*j) for j in range(n_)][::-1]     # block i=0 (lowest) .. n-1 (highest, X)
    sigma=sum(v*v for v in Xi); w=[1.,2.]
    for v in Xi:
        # z proportional to a positive vector with 2 z_A + z_B + z_C = v (random direction: the lemma does not use the exact ratios)
        d=[rng.random() for _ in range(3)]; t=v/(2*d[0]+d[1]+d[2]); g,_X=Gm([t*u for u in d]); w=[w[0]*g[0][0]+w[1]*g[1][0],w[0]*g[0][1]+w[1]*g[1][1]]
    s=w[1]/w[0]; lo=1/(1/(2*n_+2)+sigma); hi=(2*n_+2)*math.exp(sigma)
    if not (lo*(1-1e-12)<=s<=hi*(1+1e-12)): viol+=1
    tight[0]=min(tight[0],s/lo); tight[1]=max(tight[1],s/hi)
print(f"Lemma 3: 20000 random products, violations {viol}; min s/lower = {tight[0]:.4f}, max s/upper = {tight[1]:.4f}"); bad+=viol
print("RESULT:","as stated" if ok1 and ok1b and id1 and not bad else "FAILED"); raise SystemExit(0 if ok1 and ok1b and id1 and not bad else 1)
