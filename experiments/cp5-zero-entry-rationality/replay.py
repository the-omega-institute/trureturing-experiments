#!/usr/bin/env python3
"""Exact controls for the CP5 zero-entry rationality theorem."""
import sympy as s
# The 2x2 determinant identity underlying the rational Loewner interval lemma.
a,b,c,x,y,z=s.symbols('a b c x y z')
H=s.Matrix([[a,b],[b,c]]); X=s.Matrix([[x,y],[y,z]])
assert s.expand((H-X).det()-X.det()-H.det()+s.trace(H.adjugate()*X))==0
# Real stationarity along a rational affine space preserves a quadratic value.
u=s.Matrix(s.symbols('u0:3')); d=s.Matrix(s.symbols('d0:3'))
Q=s.Matrix(3,3,lambda i,j:s.Symbol('q'+str(min(i,j))+str(max(i,j))))
ell=s.Matrix(s.symbols('l0:3')); e=s.Symbol('e')
f=lambda v:(v.T*Q*v)[0]+(ell.T*v)[0]+e
assert s.expand(f(u+d)-f(u)-(d.T*(2*Q*u+ell))[0]-(d.T*Q*d)[0])==0
# Exact rank-two Schur residual example with actual two order-four CP factors.
B=s.Matrix([[1,2,0,0],[0,0,1,1],[1,0,2,1],[0,1,1,2],[1,1,0,0]])
# Here 0/1 never co-occur (first two rows); rank <=4.
A=B*B.T; assert A[0,1]==0
p=A[2:5,0]; q=A[2:5,1]; C=A[2:5,2:5]
R=C-p*p.T/A[0,0]-q*q.T/A[1,1]
C1=B[2:5,:2]*B[2:5,:2].T
C2=B[2:5,2:4]*B[2:5,2:4].T
X=C1-p*p.T/A[0,0]
assert X+ C2-q*q.T/A[1,1]==R
assert R.rank()==A.rank()-2<=2
L=s.Matrix.hstack(*R.columnspace())
P=(L.T*L).inv()*L.T
Hr=P*R*P.T; Y=P*X*P.T
assert L*Hr*L.T==R and L*Y*L.T==X
assert all(t.is_Rational for t in list(Hr)+list(Y))
assert (Y.det()>=0 and Y[0,0]>=0 and Y[-1,-1]>=0 and
        (Hr-Y).det()>=0 and (Hr-Y)[0,0]>=0 and (Hr-Y)[-1,-1]>=0)
# Actual Horn local sign rule on every allowed interval of length two or three.
n=5; H5=s.Matrix(n,n,lambda i,j:-1 if (i-j)%n in (1,4) else 1)
for k in range(n):
 I=[k,(k+1)%n,(k+2)%n]; sig=s.Matrix([1,-1,1])
 assert H5.extract(I,I)==sig*sig.T
V=s.Matrix(n,n,lambda i,j:int(i==j or i==(j+1)%n))
assert V.det()==2
# Comparison matrix is a sum of signed pair-supported Gram terms on the odd C5;
# no erroneous global bipartite sign change is needed.
T5=s.Matrix(n,n,lambda i,j:3 if i==j else int((i-j)%n in (1,4)))
D5=s.Matrix(n,n,lambda i,j:T5[i,j] if i==j else -T5[i,j])
G=s.Matrix.hstack(*[s.eye(n)[:,j]-s.eye(n)[:,(j+1)%n]for j in range(n)])
assert D5==G*G.T+s.eye(n)
assert D5*s.ones(n,1)==s.ones(n,1)
print("Exact 2x2 determinant/affine quadratic identities, actual rank-two Schur split, five Horn arc signs, invertible odd-cycle center, and pairwise comparison PSD verified.")
