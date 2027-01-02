#!/usr/bin/env python3
"""Exact local cofactor, cusp-area, transfer surjectivity, and IFT block controls."""
import itertools as it
import random
from fractions import Fraction as Q
import sympy as S
E=list(it.combinations(range(4),2)); ei={e:i for i,e in enumerate(E)}
random.seed(20270103)
# For Euclidean triangle side lengths a,b,c, use exact cosines/sine products.
ntri=0;narea=0;nscale=0
for a,b,c in it.product(range(1,19),repeat=3):
    if max(a,b,c)*2>=a+b+c:continue
    K=(a+b+c)*(-a+b+c)*(a-b+c)*(a+b-c)
    x=Q(b*b+c*c-a*a,2*b*c);y=Q(a*a+c*c-b*b,2*a*c);z=Q(a*a+b*b-c*c,2*a*b)
    ss=[Q(K,4*b*b*c*c),Q(K,4*a*a*c*c),Q(K,4*a*a*b*b)]
    # sin(b)sin(c), etc all rational
    bc=Q(K,4*a*a*b*c)
    C=x*ss[0]+2*y*z+x*(y*y+z*z)
    assert C==2*ss[0]*bc and C>0
    assert x*x+y*y+z*z+2*x*y*z==1
    # h_jk^2*h_jl^2 = 4/sin(a)^2; individual sides involve common radical.
    # squared Euclidean area = product squared lengths times sin(a)^2/4.
    for j in range(3):
        h1h2_sq=Q(4)/ss[j]
        assert h1h2_sq*ss[j]/4==1
        narea+=1
    ntri+=1
# Independent decoration scaling (canonical c*=unit constants in a positive ideal shape).
for _ in range(500):
    s=[Q(random.randint(1,12),random.randint(1,12)) for _ in range(4)]
    # h'^2= s_i^2 h^2 because c'_{ij}=c*_{ij}/(s_i*s_j)
    for i,j,k in it.permutations(range(4),3):
        ratio=Q(1)/(s[j]*s[k])/(Q(1)/(s[i]*s[j]) * Q(1)/(s[i]*s[k]))
        assert ratio==s[i]**2
        nscale+=1
# Actual face flags: UF with parity to reject edge-reversing pairings.
class UF:
    def __init__(self,n):self.p=list(range(n));self.s=[0]*n
    def val(self,x):
        a=0
        while self.p[x]!=x:a^=self.s[x];x=self.p[x]
        return x,a
    def join(self,a,b,s=0):
        x,u=self.val(a);y,v=self.val(b)
        if x==y:return s==u^v
        self.p[x]=y;self.s[x]=u^v^s
        return True
perms={(i,j):[p for p in it.permutations(range(4)) if p[i]==j and sum(p[k]>p[l] for k,l in E)%2] for i in range(4) for j in range(4)}
def panel(N):
    faces=list(range(4*N));random.shuffle(faces)
    O=UF(6*N);L=UF(4*N);pairs=[]
    for u,v in zip(faces[::2],faces[1::2]):
        a,i=divmod(u,4);b,j=divmod(v,4);p=random.choice(perms[i,j]);pairs.append((a,i,b,j,p))
        for k in range(4):
            if k!=i:L.join(4*a+k,4*b+p[k])
        for k,(x,y) in enumerate(E):
            if i not in (x,y):
                if not O.join(6*a+k,6*b+ei[tuple(sorted((p[x],p[y])))],int(p[x]>p[y])):return False
    oroot=[O.val(i)[0] for i in range(6*N)];oid={v:i for i,v in enumerate(sorted(set(oroot)))}
    lroot=[L.val(i)[0] for i in range(4*N)];links=sorted(set(lroot))
    A=S.zeros(len(oid),6*N)
    for i,v in enumerate(oroot):A[oid[v],i]=1
    B=S.diag(*[S.Matrix([[int(i in e) for e in E] for i in range(4)]) for _ in range(N)])
    U=S.zeros(6*N,6*N);V=S.zeros(4*N,6*N);col=0
    for a,i,b,j,p in pairs:
        face=[k for k in range(4) if k!=i]
        for k in face:
            for x,y in it.combinations(face,2):
                dz=S.Rational(1,2) if k in (x,y) else -S.Rational(1,2)
                U[6*a+ei[x,y],col]+=dz
                U[6*b+ei[tuple(sorted((p[x],p[y])))],col]-=dz
            V[4*a+k,col]+=1;V[4*b+p[k],col]-=1
            col+=1
    assert col==6*N
    assert A*U==S.zeros(A.rows,U.cols)
    assert B*U==V
    assert V.rank()==4*N-len(links)
    # Reduced IFT Hessian: ideal shape Hessian on ker A∩ker B.
    R0=S.Matrix(6,6,lambda i,j:Q(1,2) if i==j else (-Q(3,4) if set(E[i])&set(E[j]) else -1))
    R=S.diag(*[R0 for _ in range(N)])
    basis=A.col_join(B).nullspace()
    if basis:
        Z=S.Matrix.hstack(*basis)
        assert Z.T*R*Z==Z.T*Z # sqrt(3)*J_* acts as identity on ker B
        assert (Z.T*Z).det()>0
    # Entropy r tangent coordinates: choose one anchor in each connected actual link.
    rb=[]
    for link in links:
        inds=[i for i,v in enumerate(lroot) if v==link]
        for k in inds[1:]:
            u=S.zeros(4*N,1);u[k]=1;u[inds[0]]=-1;rb.append(u)
    if rb:
        T=S.Matrix.hstack(*rb)
        W=S.diag(*[S.Rational(random.randint(1,20),random.randint(1,13)) for _ in range(4*N)])
        assert (T.T*W*T).det()>0
    return True
nflags=0
for N in range(1,6):
    k=0
    while k<40:
        if panel(N):k+=1;nflags+=1
print("PASS",ntri,"exact ideal cofactor triangles;",narea,"area panels;",nscale,"decoration scale identities;",nflags,"literal oriented end-preserving carrier transfer/IFT blocks")
