from fractions import Fraction as F
from random import Random
from itertools import combinations
class C:
    def __init__(self,r=0,i=0):self.r,self.i=F(r),F(i)
    def __mul__(a,b):
        if not isinstance(b,C):return C(a.r*b,a.i*b)
        return C(a.r*b.r-a.i*b.i,a.r*b.i+a.i*b.r)
    def __pow__(a,n):
        if n==0:return C(1)
        return a*a**(n-1)
    def bar(a):return C(a.r,-a.i)
    def norm(a):return a.r*a.r+a.i*a.i
def prod(x):return x[0]*x[1]*x[2]
def unit(t):return C((1-t*t)/(1+t*t),2*t/(1+t*t))
R=Random(20270102)
for row in range(2000):
    M=[C(F(R.randrange(-20,21),29),F(R.randrange(-20,21),29)) for i in range(3)]
    if any(z.norm()==0 for z in M):continue
    z=unit(F(R.randrange(-20,21),31));eta=unit(F(R.randrange(-20,21),31))
    lam=F(R.randrange(1,20),31)
    ell=[m.norm() for m in M]
    w=[4*(z*m).r for m in M]
    d=[16*ell[i]-w[i]**2 for i in range(3)]
    raw=[M[(i+1)%3].bar()*M[(i+2)%3]*eta.bar()*lam for i in range(3)]
    P=prod(raw);D=prod(ell);B=lam**6*D
    for i,j in combinations(range(3),2):
        e=3-i-j
        B0=(P.bar()*raw[e]**3).r;A=w[i]*w[j];E=d[i]*d[j];L=ell[i]*ell[j]
        X=(M[i].bar()*M[j]).r
        assert B0==B*(4*X**3-3*L*X)
        assert (16*X-A)**2==E
        assert (1024*B0-B*A*(A**2+3*E-192*L))**2-E*(B*(3*A**2+E-192*L))**2==0
print('PASS 2000 rational phase panels; up to 6000 actual pairCube identities')
