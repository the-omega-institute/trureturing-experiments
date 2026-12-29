import sympy as s
from itertools import product
I=s.I; w=(-1+s.sqrt(3)*I)/2
N=lambda x:s.simplify(s.expand_complex(s.expand(x)))
wp=lambda j:[s.Integer(1),w,s.conjugate(w)][j%3]
a,b=s.symbols('a b',real=True)
assert s.expand(4*(a*a+a*b+b*b)**3-27*a*a*b*b*(a+b)**2-(a-b)**2*(2*a+b)**2*(a+2*b)**2)==0
assert s.Rational(15,4)**3<54  # 6/(2^(2/3)) cubed =54
# Exact normalized DFT compression energy and variance using symbolic real components.
u=s.symbols('u0:3',real=True);r=s.symbols('r0:3',real=True);t=s.symbols('t0:3',real=True)
v=[r[i]+I*t[i] for i in range(3)]
bq=[sum(v[i]*wp(-2*i*j) for i in range(3))/3 for j in range(3)]
U=sum(u)/3
qsum=N(sum(U**2+z*s.conjugate(z) for z in bq))
assert N(qsum-(3*U**2+sum(r[i]**2+t[i]**2 for i in range(3))/3))==0
for j in range(3):
    arr=[(I*u[i],v[i]*wp(-2*i*j)) for i in range(3)]
    Q=[sum(c[k] for c in arr)/3 for k in range(2)]
    norm=lambda c:N(sum(z*s.conjugate(z) for z in c))
    diff=lambda c,d:[c[k]-d[k] for k in range(2)]
    assert N(sum(norm(c) for c in arr)/3-norm(Q)-sum(norm(diff(arr[i],arr[k])) for i in range(3) for k in range(i))/9)==0
# Isoclinic cross Frobenius coefficient by exact quaternion multiplication.
def qm(p,q):
    a,b=p;c,d=q
    return N(a*c-b*s.conjugate(d)),N(a*d+b*s.conjugate(c))
c,h,x,y=s.symbols('c h x y',real=True)
rot=(c,I*h)  # quaternion c+k h
out=qm(qm(rot,(x+I*y,0)),(c,-I*h))
assert N(out[0]-((c*c+h*h)*x+I*(c*c-h*h)*y))==0
# Exact coupled graph normal form, all four choices of odd dimensions kx,ky.
panels=0
for kx,ky in product([0,1],repeat=2):
    d=3-kx-ky;lx=1+ky;ly=1+kx
    for lam in [s.Rational(1,10),s.Rational(1,3),s.Rational(-2,3)]:
      aa=[s.Rational(i+2,3) for i in range(d)]
      bb=[-1/(lam*a) for a in aa]
      A=s.diag(*aa); B=s.diag(*bb)
      assert A.T*B==-s.eye(d)/lam
      # W dims lx+ly+d=5, I dims kx+ky+d=3, build actual subspaces.
      unit=lambda n,i:s.eye(n)[:,i]
      X=[unit(8,i) for i in range(lx)] + [unit(8,5+i) for i in range(kx)]
      Y=[unit(8,lx+i) for i in range(ly)] + [unit(8,5+kx+i) for i in range(ky)]
      for j in range(d):
        R=unit(8,lx+ly+j); I0=unit(8,5+kx+ky+j)
        X.append(R+aa[j]*I0);Y.append(R+bb[j]*I0)
      X=s.Matrix.hstack(*X);Y=s.Matrix.hstack(*Y)
      assert X.rank()==Y.rank()==4
      assert X[:5,:].rank()==4-kx and Y[:5,:].rank()==4-ky
      T=s.diag(*([1]*5+[lam]*3))
      assert X.T*T*Y==s.zeros(4)
      for a,b in zip(aa,bb):
        r2=1/(1+a*a);s2=1/(1+b*b)
        assert (1-r2)*(1-s2)/(r2*s2)==1/lam**2
        assert r2+s2<1
      panels+=1
print('PASS exact Vandermonde bound, DFT compression/variance, quaternion cross coefficient,',panels,'isoclinic normal-form panels')
