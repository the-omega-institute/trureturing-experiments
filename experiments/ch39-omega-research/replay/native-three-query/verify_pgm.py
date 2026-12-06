#!/usr/bin/env python3
"""Exact small-matrix certificate for a three-call native-parity protocol.
No model calls, optimization, repository writes, or generated files.
Requires Python 3 and NumPy. All substantive checks use integers/Fractions.
"""
from fractions import Fraction as F
from math import gcd, isqrt, prod
import numpy as np

KS = [2, 3, 4, 5, 6, 7, 8, 9, 10, 12, 13, 16]
MULT = [10, 26, 33, 25, 34, 8, 1, 8, 24, 33, 1, 16]
# C[k,l] = tr(P E_k P E_l), with E_k the k/4 spectral projector of T.
ROWS = {
2: {2:'3/16',3:'3/20',5:'1/5',6:'3/40',9:'9/20',12:'3/16'},
3: {3:'99/64',5:'507/640',7:'21/160',8:'3/20',9:'27/32',10:'6/5',13:'39/640'},
4: {4:'33/16',6:'3/16',12:'6'},
5: {5:'16409/6400',6:'39/20',7:'63/160',8:'1/10',9:'9/32',10:'36/25',13:'117/1280'},
6: {6:'117/16',7:'21/20',10:'87/40'},
7: {7:'49/32',9:'63/160'},
8: {8:'1/4'},9: {9:'81/32'},10: {10:'2037/200'},
12: {12:'297/16'},13: {13:'169/256'},16: {16:'16'},
}
D = 6400
Cnum = np.zeros((12,12), dtype=np.int64)
for k, row in ROWS.items():
    for l, value in row.items():
        value = F(value) * D
        assert value.denominator == 1
        i,j = KS.index(k), KS.index(l)
        Cnum[i,j] = Cnum[j,i] = int(value)
assert Cnum.sum() == 100*D
assert all(int(Cnum[i].sum())*16 == D*k*m for i,(k,m) in enumerate(zip(KS,MULT)))

# Basis order: (left edge 1, left edge 2, right edge 1, right edge 2).
H0 = np.array([[1,1,1,1],[1,-1,1,-1],[1,1,-1,-1],[1,-1,-1,1]], dtype=np.int64)
SW = np.zeros((16,16),dtype=np.int64)
for a in range(4):
    for b in range(4):
        SW[4*b+a,4*a+b] = 1
U0 = SW @ np.kron(H0,H0)  # U = U0/4 is an orthogonal involution.
assert np.array_equal(U0 @ U0,16*np.eye(16,dtype=np.int64))
idx = np.array([16*(4*a+b)+(4*c+d)
                for a in range(4) for b in range(4)
                for c in range(4) for d in range(4)
                if ((a==0)==(c==0)) and ((b==0)==(d==0))])
assert len(idx) == 100
P = np.zeros((256,256), dtype=np.int64)
P[idx,idx] = 1
I16 = np.eye(16,dtype=np.int64)
V1, V2, V3 = np.kron(I16,U0), np.kron(U0,I16), np.kron(U0,U0)
def image_numerator(V):
    A = V[:,idx]
    return A @ A.T
# T = P + (I x U)P(I x U) + (U x I)P(U x I) + (U x U)P(U x U).
N = 256*P + 16*(image_numerator(V1)+image_numerator(V2)) + image_numerator(V3)
assert np.all(N % 4 == 0)
B = N // 4  # B = 64*T, exact integer symmetric matrix.
assert np.array_equal(B,B.T)
assert np.trace(B) == 64*400

PRIMES = [1000003,1000033,1000037,1000039,1000081,
          1000099,1000117,1000121,1000133,1000151]
def is_prime(n):
    return n >= 2 and all(n % d for d in range(2,isqrt(n)+1))
assert all(is_prime(p) for p in PRIMES)
assert all(gcd(p,q)==1 for i,p in enumerate(PRIMES) for q in PRIMES[i+1:])
assert prod(PRIMES) > 2**199
# Analytic bounds: 0 <= T <= 4I, so ||B|| <= 256.
# Polynomial entries <=256**13; trace-power discrepancies <2**105.
# For a,b<=11, D times the bivariate moment discrepancy is bounded by
# 2*D*100*256**22 < 2**197, since sum(C[k,l])=100 and C[k,l]>=0.
assert 2*D*100*256**22 < 2**197
roots = [0] + [16*k for k in KS]
mults = [37] + MULT
I256 = np.eye(256,dtype=np.int64)
for p in PRIMES:
    W = I256.copy()
    restricted = []
    for a in range(13):
        expected = sum(m*pow(r,a,p) for r,m in zip(roots,mults)) % p
        assert int(np.trace(W)) % p == expected
        if a < 12:
            restricted.append(W[np.ix_(idx,idx)].copy())
        W = (W @ B) % p
    polynomial = I256.copy()
    for root in roots:
        polynomial = (polynomial @ (B-root*I256)) % p
    assert np.all(polynomial == 0)
    R = np.array([[pow(16*k,a,p) for k in KS] for a in range(12)],dtype=np.int64)
    expected_moments = (((R @ Cnum) % p) @ R.T) % p
    for a in range(12):
        for b in range(12):
            # Each summand <=(p-1)**2, with 10000 entries: fits int64.
            moment = int(np.sum(restricted[a]*restricted[b])) % p
            assert (D*moment) % p == int(expected_moments[a,b])
# Chinese remaindering plus the stated bounds proves exact integer identities.
# The minimal polynomial and 13 trace moments certify the spectrum/multiplicity.
# A 12x12 Vandermonde inversion certifies the complete rational C matrix.

scale = 10**32
lower, upper = F(0), F(0)
for k,row in ROWS.items():
    for l,value in row.items():
        weight = F(value) * (1 if k==l else 2) / 25
        rad = k*l
        r = isqrt(rad*scale*scale)
        if r*r == rad*scale*scale:
            lower += weight*scale/r
            upper += weight*scale/r
        else:
            lower += weight*scale/(r+1)
            upper += weight*scale/r
assert lower > F(52315868629008,10**14)
assert upper < F(52315868629010,10**14)
assert lower > F(1,2)
print('Certified exact square-root-measurement success:')
print('  (1/25) sum_{k,l} C[k,l]/sqrt(k*l), with the C table in this file.')
print('  0.52315868629008 < success < 0.52315868629010')
print('  Same conditional success in every hidden parity block by covariance.')

# Independent, entirely classical measurement fallback and its adaptive optimum
# within fresh-Choi/native-block-projective measurement policies.
sides = [(0,0),(0,1),(1,0),(1,1)]
M = np.zeros((4,16,4,4,4),dtype=np.int64)
for basis,(t,u) in enumerate(sides):
    for obs in range(16):
        x,y = divmod(obs,4)
        for s,(a,b) in enumerate(sides):
            for i in range(4):
                for j in range(4):
                    M[basis,obs,s,i,j] = ((4*int(x==i)) if a==t else 1)*((4*int(y==j)) if b==u else 1)
def reset_numerator(W):
    return 2*W+W.sum((1,2))[:,None,None]-W.sum(1)[:,None,:]-W.sum(2)[:,:,None]
def terminal_score(W,basis):
    return int((M[basis]*W[None]).sum((2,3)).max(1).sum())
V = reset_numerator(M[0,0])
values = []
for second_basis in range(4):
    total = 0
    for obs in range(16):
        W = reset_numerator(V*M[second_basis,obs])
        scores = [terminal_score(W,b) for b in range(4)]
        assert scores[second_basis] == max(scores)
        total += max(scores)
    values.append(F(total,64*10*16*10*16))
assert values == [F(5843,12800),F(1247,3200),F(1247,3200),F(29,80)]
print('Classical adaptive-native-basis restricted optima:', ', '.join(map(str,values)))
print('Full arbitrary-strategy optimum remains bounded above by 16/25; not certified here.')
