import sympy as S
from fractions import Fraction as F
from random import Random
from itertools import product
R=Random(20270102)
def check(K,typ):
 G=S.Matrix(5,5,lambda i,j:1 if i==j else -K[typ[i],typ[j]])
 # Exact zero sum restriction and projected Schur positivity.
 Z=S.Matrix.hstack(*(S.eye(5)[:,i]-S.eye(5)[:,4] for i in range(4)))
 N=Z.T*G*Z
 assert all(N[:j,:j].det()>0 for j in range(1,5))
 H=G[:3,:3]; B=G[:3,3:]
 assert G[0,1]<-1 and H.det()<0 and G.det()<0
 C=G[3:,3:]-B.T*H.inv()*B
 assert C[0,0]>0 and C[1,1]>0 and C.det()>0
 assert C[0,1]**2<C[0,0]*C[1,1]
for trial in range(300):
 t=R.randrange(1,8)
 r=[S.Rational(R.randrange(2,1000),R.randrange(1,2)) for i in range(t)]
 K=S.Matrix(t,t,lambda i,j:max(r[i],r[j]))
 M=S.Matrix(t,t,lambda i,j:min(r[i],r[j]))
 levels=sorted(set([0]+r))
 V=S.Matrix(t,len(levels)-1,lambda i,j:1 if r[i]>=levels[j+1] else 0)
 D=S.diag(*(levels[j+1]-levels[j] for j in range(len(levels)-1)))
 assert M==V*D*V.T
 typ=[R.randrange(t) for i in range(5)]
 check(K,typ)
 # General CND kernel squared distances plus additive type scores, allows min labels repeated.
 coords=[S.Matrix([R.randrange(-9,10) for j in range(3)]) for i in range(t)]
 A=S.Matrix(t,t,lambda i,j:r[i]+r[j]+(coords[i]-coords[j]).dot(coords[i]-coords[j]))
 check(A,typ)
print('PASS 300 repeated-type nearest kernels and 300 general endpoint-plus-square-distance CND kernels; exact five-plane signs/min kernel.')
# Disphenoid opposite matching order c on 03,12; a on the other pairs.
q=S.sqrt(2); a=2+3*q/2;c=2+q
G=S.Matrix([[1,-S.Rational(1,2),-S.Rational(1,2),-q/2],[-S.Rational(1,2),1,-q/2,-S.Rational(1,2)],[-S.Rational(1,2),-q/2,1,-S.Rational(1,2)],[-q/2,-S.Rational(1,2),-S.Rational(1,2),1]])
I=G.inv().applyfunc(S.simplify)
assert all(I[i,i]==I[0,0] for i in range(4))
K=S.Matrix(4,4,lambda i,j:0 if i==j else -S.simplify(I[i,j]/I[0,0]))
K=K.applyfunc(S.simplify)
assert K==S.Matrix([[0,a,a,c],[a,0,c,a],[a,c,0,a],[c,a,a,0]])
Z=[S.Matrix(v) for v in ((1,1,-1,-1),(1,-1,1,-1),(1,-1,-1,1))]
for z,e in zip(Z,(-c,-c,c-2*a)): assert (K*z-e*z).applyfunc(S.simplify)==S.zeros(4,1)
assert S.simplify(8*a-9*c)==3*q-2 and 3*q-2>0
print('PASS actual Coxeter disphenoid angle Gram inverse, CND tangent eigenvalues, and exact 9/8 separation')
