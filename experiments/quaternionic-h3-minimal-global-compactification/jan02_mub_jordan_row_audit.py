from fractions import Fraction as F
from random import Random
from itertools import product
from math import isqrt
R=Random(20270102)
def qm(a,b):
 x,y,z,w=a;X,Y,Z,W=b
 return (x*X-y*Y-z*Z-w*W,x*Y+y*X+z*W-w*Z,x*Z-y*W+z*X+w*Y,x*W+y*Z-z*Y+w*X)
def qc(a):return (a[0],-a[1],-a[2],-a[3])
def uq():
 x,y,z=[F(R.randrange(-30,31),31) for i in range(3)];n=x*x+y*y+z*z
 return ((1-n)/(1+n),2*x/(1+n),2*y/(1+n),2*z/(1+n))
one=(F(1),F(0),F(0),F(0));ii=(F(0),F(1),F(0),F(0))
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def plane(a,b):return (qm(a,qc(b)),tuple(-x for x in qm(qm(a,ii),qc(b))))
def cross(A,B):return [[dot(a,b) for b in B] for a in A]
def mm(A,B):return [[sum(a*b for a,b in zip(r,c)) for c in zip(*B)] for r in A]
def tr(A):return list(map(list,zip(*A)))
def sub(A,B):return [[a-b for a,b in zip(r,s)] for r,s in zip(A,B)]
def det(A):return A[0][0]*A[1][1]-A[1][0]*A[0][1]
def gi(a):return qm(qm(a,ii),qc(a))[1]
cnt=0
for _ in range(1000):
 p,q,r,s=[uq() for i in range(4)]
 B=plane(one,one);C=plane(p,q);D=plane(r,s)
 U,V,W=cross(B,C),cross(B,D),cross(C,D)
 C0=[[C[j][i] for j in range(2)] for i in (2,3)]
 D0=[[D[j][i] for j in range(2)] for i in (2,3)]
 assert det(C0)==-(gi(p)-gi(q))/2 and det(D0)==-(gi(r)-gi(s))/2
 assert det(U)==(gi(p)+gi(q))/2 and det(V)==(gi(r)+gi(s))/2
 assert det(sub(W,mm(tr(U),V)))==(gi(p)-gi(q))*(gi(r)-gi(s))/4
 E=sub([[1,0],[0,1]],mm(tr(U),U))
 assert det(E)==(gi(p)-gi(q))**2/4
 if det(E)==0:continue
 Einv=[[E[1][1]/det(E),-E[0][1]/det(E)],[-E[1][0]/det(E),E[0][0]/det(E)]]
 T=sub(W,mm(tr(U),V))
 assert mm(mm(tr(T),Einv),T)==sub([[1,0],[0,1]],mm(tr(V),V))
 cnt+=1
print('PASS 1000 literal quaternion row orientation/determinant panels;',cnt,'nondegenerate exact 2x2 Schur identities')
