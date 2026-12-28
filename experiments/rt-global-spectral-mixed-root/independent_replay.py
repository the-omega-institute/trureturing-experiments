from fractions import Fraction as F
class I:
 def __init__(self,a,b=None): self.a=F(a);self.b=self.a if b is None else F(b)
 def __add__(x,y):
  y=y if isinstance(y,I) else I(y);return I(x.a+y.a,x.b+y.b)
 __radd__=__add__
 def __neg__(x):return I(-x.b,-x.a)
 def __sub__(x,y):return x+-y if isinstance(y,I) else x+I(-y)
 def __rsub__(x,y):return -x+y
 def __mul__(x,y):
  y=y if isinstance(y,I) else I(y);v=[x.a*y.a,x.a*y.b,x.b*y.a,x.b*y.b];return I(min(v),max(v))
 __rmul__=__mul__
 def __truediv__(x,y):
  y=y if isinstance(y,I) else I(y);assert y.a*y.b>0;return x*I(1/y.b,1/y.a)
 def __rtruediv__(x,y):return I(y)/x
 def lo(x,v):assert x.a>F(v),(x.a,F(v))
 def hi(x,v):assert x.b<F(v),(x.b,F(v))
lo=F(95686593881368,10**14);hi=F(95686593881369,10**14)
f=lambda t: 2/(23*t)+8/(22*t+1)+12/(24*t-1)-1
assert f(lo)>0>f(hi)
t=I(lo,hi);h=[23*t/22,(22*t+1)/22,(24*t-1)/22];r=[2/(23*t),8/(22*t+1),12/(24*t-1)]
(h[1]-h[0]).lo(0);(h[0]-h[2]).lo(0)
ell=[[t*r[i]*r[j]*h[i]/h[j] for j in range(3)] for i in range(3)]
s=F(-3,20000)
A=[[I(0),ell[0][1],ell[0][2]],[ell[0][1]-s,I(0),ell[1][2]],[ell[0][2]+s,ell[1][2]-s,I(0)]]
for i in range(3):A[i][i]=r[i]-sum(A[i][j] for j in range(3) if j!=i)
for (i,j),v in zip([(1,0),(2,0),(2,1)],[26,36,1600]):(A[i][j]-ell[i][j]).lo(F(v,10**6))
D=[A[i][i]-r[i]*r[i] for i in range(3)]
for i,v in enumerate([3500,9100,9800]):D[i].lo(F(v,10**6))
H=[[(A[i][j]+A[j][i])/2-sum(A[k][i]*A[k][j]/r[k] for k in range(3))for j in range(3)]for i in range(3)]
H[0][0].lo(F(3380,10**6));H[1][1].lo(F(8770,10**6));H[0][1].lo(F(-1350,10**6));H[0][1].hi(F(1350,10**6))
for (i,j),a,b,c in zip([(0,1),(1,2),(2,0)],[5600,9400,5800],[31500,190400,47500],[33000,198300,49700]):
 (D[i]*D[j]).lo(F(a,10**6)**2);(A[i][j]*A[j][i]).lo(F(b,10**6)**2);(r[i]*r[j]).hi(F(c,10**6));assert a+b>c
N=[[r[i]*r[j]*h[i]/h[j] for j in range(3)] for i in range(3)]
lam=F(1001,1000);delta=(lam-1)*(N[1][0]/lam-N[0][1]);delta.lo(F(9,10**8))
pi=[r[i]/(11*h[i])for i in range(3)];S=2*sum(r[i]/h[i] for i in range(3))+pi[0]+2*pi[2];S.hi(3)
assert F(2)*F(19,20)*F(9,10**8)/3>F(1,20000000)
print('PASS exact interval signs, all 3 discounted floor excess, all 3 diagonals, Hessian 3, 3 pair radicals, PPT delta and trace, gap.')
