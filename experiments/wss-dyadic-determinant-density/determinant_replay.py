from fractions import Fraction as F
from math import comb,factorial
from functools import lru_cache
from itertools import product
from sympy import bernoulli
def v(x):
    x=F(x)
    if not x:return 10**12
    a=abs(x.numerator);b=x.denominator
    return (a&-a).bit_length()-(b&-b).bit_length()
def ceil_log(n):return (n-1).bit_length()
def Hsum(d,c,s,j):
    return sum((F(d,2*d*k-c)**j+F(d,2*d*k-(2*d-c))**j for k in range(1,s+1)),F(0))
def boundary(u,j,eta,opp):
    return sum((abs(F(k)-eta)**(-j) for k in range(-u+1,u+1) if k%2==(u+opp)%2),F(0))
@lru_cache(None)
def D(u,j,comp):
    return boundary(u,j,F(1,3),0)-boundary(u,j,F(2,5) if comp else F(1,5),int(comp))
# Literal even-index boundary transport and truncated convergent 2-adic Taylor coefficients.
rows=coeffrows=0
H=72;prec=56
B=[F(bernoulli(j)) for j in range(H+2)]
assert B[1]==F(1,2) and all(v(b)>=-1 for b in B)
tab={}
for d,c in [(3,1),(5,1),(5,7)]:
    coeff=[F(0)]*(H+2)
    for h in range(H+1):
        Ah=-d*(2*d)**h*(F(1,c**(h+1))+F(1,(2*d-c)**(h+1)))
        assert v(Ah)>=h
        for j in range(1,h+2):
            z=F(comb(h,j-1),j)*B[h+1-j]
            assert v(z)>=-v(j)-1
            coeff[j]+=Ah*z
    tab[d,c]=coeff
    for j in range(1,H+2):
        assert v(coeff[j])>=j-2-v(j)
        if j%2:assert v(coeff[j])>=prec
        coeffrows+=1
    for s in range(1,12):
        f=sum(coeff[j]*s**j for j in range(1,H+2))
        fp=sum(j*coeff[j]*s**(j-1) for j in range(1,H+2))
        assert v(f-Hsum(d,c,s,1))>=prec
        assert v(fp+2*Hsum(d,c,s,2))>=prec
        rows+=2
for s,comp in product(range(1,31),(False,True)):
    for j in (1,2):
        assert D(2*s,j,comp)==Hsum(3,1,s,j)-Hsum(5,7 if comp else 1,s,j)
        rows+=1
# Matrices, literal normalized entries, exact Vandermonde divided differences.
def Smat(L,E,comp):
    inds=list(range(2,2*E+1,2))+list(range(1,2*(L-E),2))
    return [[D(a,2,comp)/F(2*a) if a==b else (D(a,1,comp)-D(b,1,comp))/F(b*b-a*a) for b in inds] for a in inds]
def mm(A,B):
    return [[sum(x*y for x,y in zip(r,c)) for c in zip(*B)] for r in A]
def vpdet(A):
    A=[r[:] for r in A];n=len(A);out=0
    for j in range(n):
        k=next((k for k in range(j,n) if A[k][j]),None)
        assert k is not None
        A[j],A[k]=A[k],A[j]
        z=A[j][j];out+=v(z)
        for k in range(j+1,n):
            u=A[k][j]/z
            for l in range(j+1,n):A[k][l]-=u*A[j][l]
            A[k][j]=F(0)
    return out
matrices=entryrows=0
for L,E in [(3,1),(6,3),(9,3),(12,4),(15,5),(16,7),(18,6),(21,7),(24,8)]:
    T=[[F(i==j) for j in range(L)] for i in range(L)]
    for i in range(E):
        for j in range(L):
            if j>i:T[i][j]=F(0)
            else:
                den=1
                for k in range(i+1):
                    if k!=j:den*=((j+1)**2-(k+1)**2)
                T[i][j]=F(1,den)
    V=sum(v(r*r-s*s) for r in range(1,E+1) for s in range(1,r))
    assert V==sum(v(F(factorial(2*r-1),r)) for r in range(1,E+1))
    ell=ceil_log(10*L)
    C=3*ell+2
    for comp in (False,True):
        A=Smat(L,E,comp)
        B0=mm(mm(T,A),list(map(list,zip(*T))))
        for i,j in product(range(L),repeat=2):
            assert v(B0[i][j])>=2*(i if i<E else 0)+2*(j if j<E else 0)-C
            entryrows+=1
        va,vb=vpdet(A),vpdet(B0)
        assert va==2*V+vb
        assert va>=2*V+2*E*(E-1)-C*L
        matrices+=1
print('PASS exact even boundary/Taylor rows',rows,'coefficient lower bounds',coeffrows,'divided difference entries',entryrows,'exact determinant valuations',matrices)
