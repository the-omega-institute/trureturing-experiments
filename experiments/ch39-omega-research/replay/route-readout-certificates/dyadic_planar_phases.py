from fractions import Fraction as F
from math import comb, gcd, pi, tan
from flint import fmpq, fmpq_mat

def multiply(z, w):
    x, y = z
    a, b = w
    return x*a-y*b, x*b+y*a

def power(z, n):
    result = (F(1), F(0))
    for _ in range(n):
        result = multiply(result, z)
    return result

def circle(t):
    return ((1-t*t)/(1+t*t), 2*t/(1+t*t))

weights = {(F(1),F(0)): F(39,256), (F(-1),F(0)): F(39,256),
           (F(0),F(1)): F(11,144), (F(0),F(-1)): F(11,144)}
for a in [-3, 3]:
    for b in [-4, 4]:
        weights[F(a,5), F(b,5)] = F(625,4608)
assert sum(weights.values()) == 1
for k in range(1,5):
    assert tuple(sum(w*power(z,k)[i] for z,w in weights.items()) for i in [0,1]) == (0,0)

def as_flint(r):
    return fmpq(r.numerator, r.denominator)

# Floating point only chooses rational candidates. Every certificate check below is exact.
for m in (1,2,4,8,16,32):
    assert all(comb(n,m)%2 for n in range(m,2*m))
    nodes = [(F(1), F(0))]
    for j in range(1,m):
        nodes.append(circle(F(tan(pi*j/(2*m))).limit_denominator(1000)))
    nodes.append((F(-1), F(0)))
    assert len(set(x for x,y in nodes)) == m+1
    assert all(x*x+y*y == 1 for x,y in nodes)
    matrix = fmpq_mat([[as_flint(power(z,k)[0]) for z in nodes] for k in range(m+1)])
    rhs = fmpq_mat([[int(k==0)] for k in range(m+1)])
    folded = matrix.solve(rhs)
    assert min(folded.entries())>0 and matrix*folded==rhs
    assert len(set(nodes) | {(x,-y) for x,y in nodes})==2*m
    for z in nodes:
        real = power(z,4)[0]
        assert gcd(real.denominator,128)==1
        assert real.numerator*pow(real.denominator,-1,128)%128==1
    print(m, 'exact positive nodes', 2*m)
print('eight explicit weights, moments, dyadic parity and fourth harmonic verified')
