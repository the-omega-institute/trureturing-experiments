from decimal import Decimal as D, getcontext
from itertools import permutations
from math import prod
getcontext().prec=85

def atan(x):
    return sum((-1)**k*x**(2*k+1)/D(2*k+1) for k in range(80))
pi=16*atan(D(1)/5)-4*atan(D(1)/239)

def erf(x):
    term=x
    result=term
    for k in range(1,70):
        term *= -x*x/k
        result += term/(2*k+1)
    return 2*result/pi.sqrt()

def integrals(a,rate):
    y=a/(2*rate.sqrt())
    I=[pi.sqrt()/(2*rate.sqrt())*(y*y).exp()*(1+erf(y))]
    I.append((1+a*I[0])/(2*rate))
    for n in range(2,15):
        I.append(((n-1)*I[n-2]+a*I[n-1])/(2*rate))
    return I

def det(M):
    n=len(M)
    return sum((-1)**sum(p[i]>p[j] for i in range(n) for j in range(i+1,n))*
               prod(M[i][p[i]] for i in range(n)) for p in permutations(range(n)))

def amp(beta):
    matrix,c=[],[]
    for j in range(1,7):
        t=(D(j)-D(1)/(2*j))**2+3
        A=integrals(-beta,t+beta**2)
        B=integrals(2*beta,t+beta**2)
        H=[2*(2*A[2*p+1]+B[2*p+1])/3 for p in range(7)]
        G=[2*(2*(-A[2*p+2]-2*beta*A[2*p+3])+
                2*B[2*p+2]-2*beta*B[2*p+3])/(9*beta**2) for p in range(2)] if beta else [
                   2*(2*A[2*p+4]+B[2*p+4])/9 for p in range(2)]
        matrix.append([(H[0]*H[n+1]-H[1]*H[n])/H[0]**2 for n in range(1,6)])
        c.append((H[0]*G[1]-H[1]*G[0])/H[0]**2)
    w=[(-1)**j*det(matrix[:j]+matrix[j+1:]) for j in range(6)]
    return sum(abs(x) for x in w)/abs(sum(x*y for x,y in zip(w,c)))

base=amp(D(0))
for b in map(D, ['0','-0.001','-0.0005','0.0005','0.001']):
    A=amp(b)
    print('beta',b,'amplification',f'{A:.15f}',
          'gap/beta^2',f'{(1-A/base)/b**2:.12f}' if b else 'limit')
    if b:
        assert D('.159') < (1-A/base)/b**2 < D('.160')
