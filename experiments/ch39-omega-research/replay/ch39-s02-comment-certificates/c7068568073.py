from math import comb, factorial, isqrt, prod
from flint import arb, ctx
ctx.prec = 512
N, h, u0, k = 97, 16, 196, 40
primes = [p for p in range(2,N+1) if all(p%d for d in range(2,isqrt(p)+1))]
assert len(primes) == 25
logs = [arb(p).log() for p in primes]
logN = arb(N).log()
def interval_value(u):
    y = arb(u).sqrt()
    s = y + arb(1)/2
    arch = 1/s + 1/(s-1) - arb.pi().log()/2 + (s/2).digamma()/2
    p = sum(lp/((s*lp).exp()-1) for lp in logs)
    tail = ((1-s)*logN).exp()*(logN/(s-1)+1/(s-1)**2)
    mid = (arch-p-tail/2)/(2*y)
    return mid + arb(0,tail/(4*y))
g = [interval_value(u0+j*h) for j in range(k+1)]
def difference(n):
    return sum((-1)**j*comb(n,j)*g[j] for j in range(n+1))/(factorial(n)*h**n)
d, prev = difference(k), difference(k-1)
A = (arb(14134723)/10**6)**2
B = (arb(14134756)/10**6)**2
pA = prod(A+u0+j*h for j in range(k+1))
assert d > 0 and pA*d < 1 and prev < (B+u0+k*h)*d
print('upper bound on lower test:',(pA*d).upper())
print('lower bound on upper margin:',((B+u0+k*h)-prev/d).lower())

