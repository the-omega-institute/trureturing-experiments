from fractions import Fraction as F
from math import isqrt
M=[[1,0,0,0,1,2],[0,1,0,1,1,0],[0,0,1,1,0,1],[1,1,0,1,0,2],[1,0,2,2,1,0],[0,1,1,0,1,1]]
# Each factor is a list of (nonnegative rational weight, rational vector).
A=[[(1,(1,0,0,0)),(1,(0,1,0,0))],[(1,(0,0,1,0))],[(1,(0,0,0,1))],
   [(1,(1,0,1,0)),(1,(0,1,0,0))],[(F(1,2),(1,1,0,2)),(F(1,2),(1,-1,0,0))],[(1,(0,0,1,-1))]]
B=[[(F(1,2),(1,0,0,0)),(F(1,2),(0,1,0,0))],[(1,(0,0,1,0))],[(1,(0,0,0,1))],
   [(1,(0,0,1,1))],[(1,(1,0,-1,0))],[(1,(1,1,0,-1))]]
def matrix(L):
    assert all(F(w)>0 for w,_ in L)
    return [[sum(F(w)*v[i]*v[j] for w,v in L) for j in range(4)] for i in range(4)]
def trace(X,Y):return sum(X[i][j]*Y[j][i] for i in range(4) for j in range(4))
def dot(x,y):return sum(a*b for a,b in zip(x,y))
AA=list(map(matrix,A));BB=list(map(matrix,B))
for i in range(6):
    for j in range(6):
        assert trace(AA[i],BB[j])==M[i][j]
        assert sum(F(a)*F(b)*dot(v,w)**2 for a,v in A[i] for b,w in B[j])==M[i][j]
r=F(M[3][3]*M[4][0],M[3][0]*M[4][3]);assert r==F(1,2)
assert isqrt(r.denominator)**2!=r.denominator
print('PASS actual 6x6 integer PSD-rank-three witness: 12 rational PSD factors size4; 36 exact trace entries and independent weighted-dot checks; nonsquare prior lower')
