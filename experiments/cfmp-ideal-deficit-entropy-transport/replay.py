#!/usr/bin/env python3
"""Exact algebra/control replay for CFMP vertex-deficit entropy transport.
Does not replace analytic volume continuity, concavity, or global existence proofs.
"""
import itertools as it
import random
from fractions import Fraction as Q
import sympy as S

E=list(it.combinations(range(4),2))
ei={e:k for k,e in enumerate(E)}
I=S.eye(4);J=S.ones(4);rt=S.sqrt(3)
B=S.Matrix([[int(i in e) for e in E] for i in range(4)])
assert B*B.T==2*I+J
inv=I/2-J/12
assert inv*(2*I+J)==I
P=S.eye(6)-B.T*inv*B
assert P==P.T and P*P==P and B*P==S.zeros(4,6) and P.rank()==2
nproj=B.T*inv*B
H=(3*I-J)/2
assert H.det()==-S.Rational(27,16)
assert H.inv()==2*(I-J)/3
C=H.adjugate()
assert all(C[i,i]==0 for i in range(4))
assert all(C[i,j]==S.Rational(9,8) for i,j in E)
F0=4*S.Rational(1,2)*(rt/2)**3
assert S.simplify(F0-3*rt/4)==0
assert S.simplify(2*C[0,1]/F0-rt)==0

a=S.symbols('a0:6')
a0={x:S.pi/3 for x in a}
# Derive all off diagonal cofactor first derivatives independently from angle Gram.
HH=S.eye(4)
for i,j in E:
    k,l=sorted(set(range(4))-{i,j})
    HH[i,j]=HH[j,i]=-S.cos(a[ei[k,l]])
CC=HH.adjugate()
cofchecks=0
for k,(i,j) in enumerate(E):
    for m,x in enumerate(a):
        want=0 if m==k else -3*rt/8
        assert S.simplify(S.diff(CC[i,j],x).subs(a0)-want)==0
        cofchecks+=1
# Derivative of regularized length from cofactor and principal factor.
# sqrt(3)*J_* is rational.
R=S.Matrix(6,6,lambda i,j:S.Rational(1,2) if i==j else (-S.Rational(3,4) if set(E[i])&set(E[j]) else -1))
R2=S.zeros(6)
for k,(i,j) in enumerate(E):
    for m in range(6):
        # sqrt(3)*[d log Cij -(d delta_i+d delta_j)/(4 sqrt3)]
        R2[k,m]=(-int(k!=m)+S.Rational(1,4)*(B[i,m]+B[j,m]))
assert R==R2
q=S.ones(6,1);Qconst=q*q.T/6;Qgauge=nproj-Qconst
assert R*P==P
assert R*Qgauge==3*Qgauge/2
assert R*Qconst==-7*Qconst/2
assert P*Qgauge==S.zeros(6) and Qgauge*Qconst==S.zeros(6)
assert P+Qgauge+Qconst==S.eye(6)
# Exact full volume Taylor quadratic on rational panels (multiply by sqrt3).
random.seed(20270103)
quadchecks=0
for _ in range(500):
    eta=S.Matrix([S.Rational(random.randint(-15,15),random.randint(1,12)) for _ in E])
    d=-B*eta;s=P*eta
    d0=d-S.ones(4,1)*sum(d)/4
    q1=-(eta.T*R*eta)[0]/4
    q2=-(s.dot(s))/4-S.Rational(3,16)*d0.dot(d0)+S.Rational(7,192)*sum(d)**2
    assert q1==q2
    quadchecks+=1
# Derive independent scalar regular length correction.  cos(theta)
# =1/2 +(sqrt3/6)*delta -(1/36)*delta^2 + ...
z=S.symbols('z', positive=True)
c=S.Rational(1,2)+rt*z/6-z**2/36
# log(2*cos(theta)/(2*cos(theta)-1)) + log(delta)
# arcosh minus log(2*cosh) begins in order delta^2.
g=S.cancel(2*c*z/(2*c-1))
assert S.simplify(g.subs(z,0)-rt)==0
assert S.simplify(S.diff(g,z).subs(z,0)/rt-7/(6*rt))==0

# Exact one-face operator projected by edge opposite vertex.
T=(S.ones(3)-2*S.eye(3))/2
assert S.eye(3)-T.T*T==S.ones(3)/4
assert T.eigenvals()=={S.Rational(1,2):1,-1:2}
# Face pairing controls: labeled oriented tetrahedron faces, including self and repeated owner.
perms={ (i,j):[p for p in it.permutations(range(4)) if p[i]==j and sum(p[k]>p[l] for k,l in E)%2] for i in range(4) for j in range(4)}
class UF:
    def __init__(self,n):self.p=list(range(n))
    def root(self,i):
        while self.p[i]!=i:i=self.p[i]
        return i
    def join(self,i,j):self.p[self.root(i)]=self.root(j)
transferchecks=0;selfpairs=0;aliases=0
def exact_face_panel(N):
    global transferchecks,selfpairs,aliases
    faces=list(range(4*N));random.shuffle(faces)
    owner=UF(6*N);change=[Q(0)]*(6*N);div=[Q(0)]*(4*N)
    sq=Q(0);face_sq=Q(0)
    for u,v in zip(faces[::2],faces[1::2]):
        i,k=divmod(u,4);j,l=divmod(v,4)
        if i==j:selfpairs+=1
        p=random.choice(perms[k,l])
        vert=[a for a in range(4) if a!=k]
        t={a:Q(random.randint(-9,9),random.randint(1,7)) for a in vert}
        sq+=sum(x*x for x in t.values())
        for a in vert:
            div[4*i+a]+=t[a];div[4*j+p[a]]-=t[a]
        for a,b in it.combinations(vert,2):
            c=next(x for x in vert if x not in (a,b))
            da=(t[a]+t[b]-t[c])/2
            ia=6*i+ei[a,b];ja=6*j+ei[tuple(sorted((p[a],p[b])))]
            if ia==ja:aliases+=1
            owner.join(ia,ja);change[ia]+=da;change[ja]-=da
            face_sq+=2*da*da
    owners={}
    for a,c in enumerate(change):owners[owner.root(a)]=owners.get(owner.root(a),Q(0))+c
    assert all(v==0 for v in owners.values())
    for i in range(N):
        for u in range(4):
            assert sum(change[6*i+k] for k,e in enumerate(E) if u in e)==div[4*i+u]
    assert face_sq<=2*sq
    assert sum(x*x for x in change)<=2*face_sq<=4*sq
    transferchecks+=1
for n in range(1,7):
    for k in range(100):exact_face_panel(n)
assert selfpairs>0 and aliases>0

# Actual connected multigraph electrical-flow identity and orthogonality.
# Rational edge orientation and loop-free parallel edges are explicit.
flowchecks=0
for n in range(2,9):
    for _ in range(30):
        arcs=[(i,i+1) for i in range(n-1)]
        for j in range(n):
            i,k=random.sample(range(n),2);arcs.append((i,k))
        A=S.Matrix(n,len(arcs),lambda i,j:int(i==arcs[j][0])-int(i==arcs[j][1]))
        L=A*A.T
        b=S.Matrix([S.Rational(random.randint(-5,5),random.randint(1,5)) for _ in range(n-1)]+[0])
        b[-1]=-sum(b)
        f=L[:-1,:-1].inv()*b[:-1,:]
        f=f.col_join(S.zeros(1,1))
        t=A.T*f
        assert A*t==b and t.dot(t)==b.dot(f)
        for z in A.nullspace():
            assert t.dot(z)==0
            assert (t+z).dot(t+z)==t.dot(t)+z.dot(z)
        flowchecks+=1
print("PASS",cofchecks,"exact cofactor derivatives;",quadchecks,"full quadratic panels;")
print(transferchecks,"literal paired-face transfer panels;",selfpairs,"self-face pairs;",aliases,"same-slot aliases;",flowchecks,"rational electrical flows")
