from fractions import Fraction as F
from random import Random
from itertools import combinations,product
import sympy as S
rng=Random(20270102)
def qadd(a,b):return tuple(x+y for x,y in zip(a,b))
def qscale(c,a):return tuple(c*x for x in a)
def qm(a,b):
 x,y,z,w=a;X,Y,Z,W=b
 return (x*X-y*Y-z*Z-w*W,x*Y+y*X+z*W-w*Z,x*Z-y*W+z*X+w*Y,x*W+y*Z-z*Y+w*X)
def qc(a):return (a[0],-a[1],-a[2],-a[3])
zero=(F(0),)*4
def addq(xs):
 t=zero
 for x in xs:t=qadd(t,x)
 return t
def mm(a,b):return [[addq(qm(a[i][k],b[k][j]) for k in range(3)) for j in range(3)] for i in range(3)]
def ma(a,b):return [[qadd(a[i][j],b[i][j]) for j in range(3)] for i in range(3)]
def ms(c,a):return [[qscale(c,a[i][j]) for j in range(3)] for i in range(3)]
def jo(a,b):return ms(F(1,2),ma(mm(a,b),mm(b,a)))
def inn(a,b):return sum(mm(a,b)[i][i][0] for i in range(3))
def herm():
 d=[F(rng.randrange(-7,8),5) for _ in range(2)];d.append(-sum(d))
 M=[[zero]*3 for _ in range(3)]
 for i in range(3):M[i][i]=(d[i],F(0),F(0),F(0))
 for i,j in combinations(range(3),2):
  M[i][j]=tuple(F(rng.randrange(-7,8),5) for _ in range(4));M[j][i]=qc(M[i][j])
 return M
for _ in range(100):
 a,b,c,d=[herm() for i in range(4)]
 assert inn(jo(a,b),jo(c,d))+inn(jo(a,c),jo(b,d))+inn(jo(a,d),jo(b,c))==F(1,2)*(inn(a,b)*inn(c,d)+inn(a,c)*inn(b,d)+inn(a,d)*inn(b,c))
 aa=mm(a,a)
 assert inn(aa,aa)==inn(a,a)**2/2
print('PASS 100 literal rational quaternion-Hermitian polarized quartic identities')
