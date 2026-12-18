# Exact check: per-cell dephasing strengths of integer three-cell seeds.
from fractions import Fraction as F
from itertools import product
from math import isqrt
import sympy as sp

def minors(psi, cell):
    # split 8 amplitudes by the bit of `cell` (0,1,2 = most..least significant)
    sh = 2 - cell
    e0 = [psi[k] for k in range(8) if not (k >> sh) & 1]
    e1 = [psi[k] for k in range(8) if (k >> sh) & 1]
    G = sum((e0[i]*e1[j]-e0[j]*e1[i])**2 for i in range(4) for j in range(i+1,4))
    n0 = sum(x*x for x in e0); n1 = sum(x*x for x in e1); ip = sum(a*b for a,b in zip(e0,e1))
    assert G == n0*n1 - ip*ip          # Lagrange identity
    return G

def r2(psi, cell):                    # squared Bloch radius, rational
    N = sum(x*x for x in psi); return 1 - F(4*minors(psi, cell), N*N)

vals = {}; tri_fail = 0; count = 0; triples = set()
for psi in product((-1,0,1), repeat=8):
    if not any(psi): continue
    count += 1
    rs = [r2(psi,c) for c in range(3)]
    assert all(0 <= x <= 1 for x in rs)
    # eta_i = 1 - sqrt(r2_i); triangle law eta_A <= eta_B + eta_C  <=>  1 + rA >= rB + rC
    r = [sp.sqrt(sp.Rational(x.numerator, x.denominator)) for x in rs]
    for a,b,c in ((0,1,2),(1,2,0),(2,0,1)):
        if sp.simplify(1 + r[a] - r[b] - r[c]) < 0: tri_fail += 1
    triples.add(tuple(sorted(rs)))
    for x in rs: vals[x] = vals.get(x,0)+1
print('seeds', count, 'triangle violations', tri_fail)
print('distinct r^2 values', len(vals)); print(sorted(vals))
print('distinct unordered triples', len(triples))
sat = [t for t in triples if sp.simplify(1+sp.sqrt(sp.Rational(t[0].numerator,t[0].denominator))-sp.sqrt(sp.Rational(t[1].numerator,t[1].denominator))-sp.sqrt(sp.Rational(t[2].numerator,t[2].denominator)))==0]
print('triples saturating the law', len(sat), sat[:6])
# named seeds
for name,psi in (('product',(1,1,0,0,0,0,0,0)),('GHZ',(1,0,0,0,0,0,0,1)),('W',(0,1,1,0,1,0,0,0)),('(2,1,0..)',(2,1,0,0,0,0,0,0)),('Bell x 0',(1,0,0,0,0,0,1,0))):
    print(name, [str(r2(psi,c)) for c in range(3)])

# invariance under the Hurwitz gates acting factor-wise: g = a + b i + c j + d k  ->  [[a+bi, c+di],[-c+di, a-bi]]
I = sp.I; h = sp.Rational(1,2)
def su2(a,b,c,d): return sp.Matrix([[a+b*I, c+d*I],[-c+d*I, a-b*I]])
S = [su2(h,s1*h,s2*h,s3*h) for s1 in (1,-1) for s2 in (1,-1) for s3 in (1,-1)]
def red_r2(v, cell):
    v = sp.Matrix(v); rho = sp.zeros(2,2); sh = 2-cell
    for k in range(8):
        for l in range(8):
            if (k & ~(1<<sh)) == (l & ~(1<<sh)):
                rho[(k>>sh)&1,(l>>sh)&1] += v[k]*sp.conjugate(v[l])
    n = (v.H*v)[0]; rho = rho/n
    return sp.simplify(1 - 4*rho.det())
from sympy.physics.quantum import TensorProduct as TP
chk = 0
for psi in ((0,1,1,0,1,0,0,0),(1,0,0,0,0,0,0,1),(1,1,0,-1,0,1,1,0),(1,-1,0,1,1,0,0,1)):
    base = [r2(psi,c) for c in range(3)]
    for g in S:
        for U in (TP(g,g,g), TP(g,S[0],S[5])):
            v = U*sp.Matrix(psi)
            assert [red_r2(v,c) for c in range(3)] == [sp.Rational(x.numerator,x.denominator) for x in base]; chk += 1
print('gate invariance checks passed', chk)
