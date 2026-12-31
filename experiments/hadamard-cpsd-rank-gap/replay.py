"""Exact cyclotomic Fourier/realification and real Hadamard Gram controls."""
from fractions import Fraction as F
from itertools import product
import sympy as S
z=S.symbols('z')
def verify_fourier(k):
    # eta is a primitive 4k-th root; omega=eta^4 and i=eta^k.
    m=4*k;mod=S.Poly(S.cyclotomic_poly(m,z),z,domain=S.QQ)
    def nf(x):return S.Poly(x,z,domain=S.QQ).rem(mod).as_expr()
    powers={j:nf(z**j)for j in range(m)}
    def p(j):return powers[j%m]
    # unscaled realification of a rank-one Fourier projection, in k×k blocks.
    # Re(omega^ell)/k and Im(omega^ell)/k using eta^(-k)=1/i.
    def ent(j,a,b,which):
        l=4*j*(a-b)
        if which==0:return (p(l)+p(-l))/(2*k)
        return (p(l-k)-p(-l-k))/(2*k)
    def Rj(j):
        return [[ent(j,a%k,b%k,0)if (a//k)==(b//k) else
             (ent(j,a%k,b%k,1) if a>=k else -ent(j,a%k,b%k,1))
             for b in range(2*k)] for a in range(2*k)]
    Rs=[Rj(j)for j in range(k)]
    Es=[[[S.Integer(a==b and a%k==i)for b in range(2*k)]for a in range(2*k)]for i in range(k)]
    fs=Es+Rs
    # Scaling both factors by 1/sqrt(2) divides trace products by 2.
    for i,j in product(range(2*k),repeat=2):
        wanted=(S.Integer(i==j)if (i<k)==(j<k)else S.Rational(1,k))
        v=sum(fs[i][a][b]*fs[j][b][a]for a,b in product(range(2*k),repeat=2))/2
        assert nf(v-wanted)==0
    # Independently check complex Fourier projection Gram via exact character sums.
    for i,j in product(range(k),repeat=2):
        assert nf(sum(p(4*(i-j)*a)for a in range(k))-k*int(i==j))==0
    return (2*k)**2
def sylvester(k):
    H=[[1]]
    while len(H)<k:
        H=[row+row for row in H]+[row+[-a for a in row]for row in H]
    return H
def verify_real(k):
    H=sylvester(k)
    assert all(sum(a*b for a,b in zip(H[i],H[j]))==k*int(i==j)for i,j in product(range(k),repeat=2))
    fs=[[[F(a==b==i)for b in range(k)]for a in range(k)]for i in range(k)]
    fs+=[[[F(H[a][i]*H[b][i],k)for b in range(k)]for a in range(k)]for i in range(k)]
    for i,j in product(range(2*k),repeat=2):
        wanted=F(i==j)if (i<k)==(j<k)else F(1,k)
        assert sum(fs[i][a][b]*fs[j][b][a]for a,b in product(range(k),repeat=2))==wanted
    return (2*k)**2
complex_controls=sum(verify_fourier(k)for k in range(1,9))
real_controls=sum(verify_real(k)for k in [1,2,4,8,16])
print('PASS exact cyclotomic realification Gram',complex_controls,'real Hadamard Gram',real_controls)
