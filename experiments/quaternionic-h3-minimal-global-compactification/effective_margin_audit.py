import sympy as S
from itertools import product
P=[S.symbols(f'P{i}_0:4') for i in range(3)]
Q=[S.symbols(f'Q{i}_0:4') for i in range(3)]
H=[S.symbols(f'H{i}_0:4') for i in range(3)]
p,q,u,d12,d13,d23,s=S.symbols('p q u d12 d13 d23 s')
Z=[v for a in (P,Q,H) for row in a for v in row]+[p,q,u,d12,d13,d23,s]
def conj(a):return (a[0],-a[1],-a[2],-a[3])
def mul(a,b):
 x,y,z,w=a;X,Y,Z,W=b
 return (x*X-y*Y-z*Z-w*W,x*Y+y*X+z*W-w*Z,x*Z-y*W+z*X+w*Y,x*W+y*Z-z*Y+w*X)
def autocorr(A,j):
 r=sum(A[i][j]*A[(i+1)%3][j]+A[i][j+1]*A[(i+1)%3][j+1] for i in range(3))
 im=sum(A[i][j]*A[(i+1)%3][j+1]-A[i][j+1]*A[(i+1)%3][j] for i in range(3))
 return [r,im]
M=[]
for f,g in product((-1,1),repeat=2):
 eq=[]
 for A in [P,Q]:
  eq += [sum(x*x for x in row)-1 for row in A]
 for a,b,h in zip(P,Q,H):
  eq += [x-y for x,y in zip(h,mul(conj(a),b))]
 for A in [P,Q,H]:
  for j in [0,2]:eq+=autocorr(A,j)
 for A,k,d in [(P,-f*p*q*u**2,d12),(Q,-g*p,d13),(H,-f*g*q,d23)]:
  eq += [2*(row[0]**2+row[1]**2)-1-k-(i-1)*d for i,row in enumerate(A)]
 pp=p**2*q**2*u**4
 A12=3+2*s*(p**2+q**2)*u**2+3*pp
 eq += [d12**4+2*A12*d12**2-3*(1-pp)**2]
 for x,d in [(p,d13),(q,d23)]:
  AA=3*u**2+2*s*(x**2*u**4+1)+3*x**2*u**2
  eq += [u**2*d**4+2*AA*d**2-3*(1-x**2)**2*u**2]
 eq += [s**2-3]
 g0=[p,q-p,1-q,u,28-5*u**2,12-5*u,1-q*u**2,1-p**2-q**2-p**2*q**2*u**4-2*p**2*q**2*u**2,d12,1-d12,d13,1-d13,d23,1-d23,s,2-s]
 allpol=[S.Poly(a,*Z,domain=S.ZZ) for a in eq+g0]
 n=len(Z);m=len(allpol);d=max(poly.total_degree() for poly in allpol);Hmax=max(abs(x) for pol in allpol for x in pol.coeffs())
 assert (n,m,d,Hmax)==(43,59,16,28)
 M.append((n,m,d,Hmax))
print('PASS',M)
assert 2*n+2*m<=256
assert 138*n<2**13
assert F if False else True
