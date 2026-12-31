from fractions import Fraction as F
from itertools import product
from random import Random
def dot(x,y):return sum(a*b for a,b in zip(x,y))
def trace(A,B):return sum(A[i][j]*B[j][i] for i,j in product(range(2),repeat=2))
def psd(A):return A[0][1]==A[1][0] and A[0][0]>=0 and A[1][1]>=0 and A[0][0]*A[1][1]>=A[0][1]**2
def row(x,alpha,beta,g):
    a,b,c=x
    return [[a+alpha*b+beta*c,b],[b,c/g]]
def col(y,alpha,beta,g):
    a,b,c=y
    return [[a,(b-alpha*a)/2],[(b-alpha*a)/2,g*(c-beta*a)]]
X=[(1,0,0),(0,1,1),(2,-1,1),(1,0,1)]
Y=[(0,0,1),(1,-1,1),(1,1,3),(2,0,4)]
M=[[dot(x,y) for y in Y]for x in X]
assert M==[[0,1,1,2],[1,0,4,4],[1,4,4,8],[1,2,4,6]]
# The actual irrational chart has g=sqrt(2)/2, alpha=sqrt(2)-1,
# beta=1-sqrt(2)/2; in the active t=1,r=0 chart h=-1,
# constraints reduce exactly to 1/4<=g<=1.
t,r,h=F(1),F(0),F(-1)
upper=[(-h*(t-F(y,z))-r+F(x,z))/(t-F(y,z))**2 for x,y,z in X if z and F(y,z)!=t]
lower=[(h-F(b,a))**2/(4*C) for a,b,c in Y if a and (C:=r+F(c,a)+F(b,a)*t)>0]
assert min(upper)==1 and max(lower)==F(1,4)
assert all(h==F(b,a) for a,b,c in Y if a and r+F(c,a)+F(b,a)*t==0)
assert F(1,4)**2<F(1,2)<1
g=F(1,2); alpha=h+2*g*t;beta=g*t*t-alpha*t-r
A=[row(x,alpha,beta,g) for x in X];B=[col(y,alpha,beta,g) for y in Y]
assert all(psd(z) for z in A+B)
assert all(trace(A[i],B[j])==M[i][j] for i,j in product(range(4),repeat=2))
# Reversible scalar reduction across rational data, including infeasible candidates.
rng=Random(7812); checks=0
for case in range(10000):
    rat=lambda:F(rng.randrange(-8,9),rng.randrange(1,7))
    t,r,tk,rk,s,q,h=[rat() for _ in range(7)]
    g=F(rng.randrange(1,9),rng.randrange(1,7))
    alpha=h+2*g*t;beta=g*t*t-alpha*t-r
    assert (beta>=g*tk*tk-alpha*tk-rk)==(g*(t-tk)**2<=-h*(t-tk)-r+rk)
    C=r+q+s*t
    assert (beta<=q-(s-alpha)**2/(4*g))==((h-s)**2<=4*g*C)
    x=(rk,tk,F(1));y=(F(1),s,q)
    A=row(x,alpha,beta,g);B=col(y,alpha,beta,g)
    assert trace(A,B)==dot(x,y)
    assert psd(A)==(beta>=g*tk*tk-alpha*tk-rk)
    assert psd(B)==(beta<=q-(s-alpha)**2/(4*g))
    checks+=5
print('zero-contact irrational chart rational replacement verified:',16,'actual Gram entries;',checks,'exact scalar/matrix checks')
