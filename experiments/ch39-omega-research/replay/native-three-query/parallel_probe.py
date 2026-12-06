"""Exact dyadic model of the reduced three-parallel-query native experiment.

Requires NumPy; optional __main__ PGM calculation also uses SciPy. No file writes.
Pauli index is x+2z: 0,I; 1,X; 2,Z; 3,Y. Global Pauli phases cancel.
"""
import numpy as np
from itertools import product
I=np.eye(2,dtype=complex)
X=np.array([[0,1],[1,0]],complex)
Y=np.array([[0,-1j],[1j,0]],complex)
Z=np.diag([1,-1]).astype(complex)
ps=[I,X,Z,Y]

def kron(*xs):
 r=np.ones((1,1),complex)
 for x in xs:r=np.kron(r,x)
 return r

# U maps |g,a,b> to |g+a,g+a+b,g+b>, all bits modulo 2.
U=np.zeros((8,8))
for g,a,b in product(range(2),repeat=3):
 bits=(g^a,g^a^b,g^b)
 U[4*bits[0]+2*bits[1]+bits[2],4*g+2*a+b]=1
C=(I-1j*(X+Y+Z))/2
W=np.array([[1,-1,-1,-1],[1,-1,1,1],[1,1,-1,1],[1,1,1,-1]],dtype=float)/2
T=U.T@kron(C,C,C)@U
Cg=np.array([[np.trace(W.T@T[4*g:4*g+4,4*h:4*h+4])/4 for h in range(2)] for g in range(2)])
assert np.array_equal(T,kron(Cg,W))
assert np.array_equal(W@W.T,np.eye(4))
assert np.array_equal(W@W@W,-np.eye(4))

errs={}
for x,y in product(range(4),repeat=2):
 e8=U.T@kron(ps[y],ps[x^y],ps[x])@U
 e=e8[:4,:4]
 assert np.array_equal(e8,kron(I,e))
 assert np.array_equal(e.conj().T@e,np.eye(4))
 errs[x,y]=e
E=[]
for x,xr,y,yr in product(range(4),repeat=4):
 if bool(x)!=bool(xr) or bool(y)!=bool(yr):continue
 E.append(kron(errs[x,y],errs[xr,yr]))
E=np.array(E)
assert len(E)==100
VV=np.array([e.reshape(-1)/4 for e in E]).T
assert np.array_equal(VV.conj().T@VV,np.eye(100))
rot=[kron(a,b) for a,b in product([W,W.T],repeat=2)]

def support_projectors():
 result=[]
 for w in rot:
  v=kron(w,np.eye(16))@VV
  result.append(v@v.conj().T)
 return np.array(result)

if __name__=='__main__':
 from scipy.linalg import eigh
 P=support_projectors();A=sum(P)
 d,v=eigh(A)
 ai=(v*np.where(d>1e-10,1/np.sqrt(np.maximum(d,1e-10)),0))@v.conj().T
 q=v[:,d<1e-10]@v[:,d<1e-10].conj().T
 m=[ai@pp@ai+q/4 for pp in P]
 print('PGM success:',sum(np.trace(pp@mm).real for pp,mm in zip(P,m))/400)
 print('PGM conditional successes:',[np.trace(pp@mm).real/100 for pp,mm in zip(P,m)])
 print('POVM normalization residual:',np.linalg.norm(sum(m)-np.eye(256)))
 print('sum-support eigenvalues and multiplicities:',np.unique(np.round(d,8),return_counts=True))
