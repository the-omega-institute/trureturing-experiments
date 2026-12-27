#!/usr/bin/env python3
"""Own program: the table for independent bitwise decoherence (note, end of section 7).
Row 1: largest k with ((1+g)/2)^k + (1-g)^k/2 >= 1/2          (theorem 3, translation invariant)
Row 2: smallest m with multiplier g (1 + shat_m(g^2)) > 2     (string 0 against m single-1 strings)
shat from the coherent closed frame of m slots with retention c=g^2.  mpmath interval arithmetic."""
from mpmath import iv, mpf, mp
iv.dps = 40; mp.dps = 40

def row1(g):
    k = 0
    last = 0
    for k in range(1, 5000):
        v = ((1+g)/2)**k + (1-g)**k/2
        if v.a >= mpf('0.5'): last = k
        elif v.b < mpf('0.5'):
            # left side decreasing in k: check it stays below
            break
        else: raise SystemExit("undecided")
    return last

def shat(c, m):
    disc = (m-2)**2*c*c-4*(m-1)*(1-2*c)
    if disc.b < 0: return None
    if disc.a <= 0: return 'edge'
    x = ((m-2)*c+iv.sqrt(disc))/(2*(m-1)*c)
    d = 1/(1+(m-1)*c*c*x*x)
    return d*(1+(m-1)*c*x)

def row2(g, limit=100000):
    prev = None
    for m in range(2, limit):
        s = shat(g*g, m)
        if s is None or isinstance(s, str): continue
        mu = g*(1+s)
        if mu.a > 2: return m, mu
        if not mu.b < 2: raise SystemExit(f"undecided m={m}")
    return None

cols = {'0.5': iv.mpf(1)/2, '1/sqrt2': 1/iv.sqrt(iv.mpf(2)), '0.8': iv.mpf(4)/5, '0.9': iv.mpf(9)/10,
        '0.95': iv.mpf(19)/20, '0.99': iv.mpf(99)/100, '0.999': iv.mpf(999)/1000}
for name, g in cols.items():
    r1 = row1(g)
    m, mu = row2(g)
    a = ((1+g)/2)**r1+(1-g)**r1/2
    b = ((1+g)/2)**(r1+1)+(1-g)**(r1+1)/2
    print(f"gamma={name:8s} holds up to {r1} bits (value {mp.nstr(a.a,8)}; next {mp.nstr(b.b,8)});  first step fails from {m} bits (mu={mp.nstr(mu.a,9)})")

# monotonicity of mu in m beyond the threshold is not needed: fewer bits embed as a principal block
# minimum over gamma of the threshold m (floating point)
import numpy as np
best = (10**9,)
def shatf(c, m):
    disc = (m-2)**2*c*c-4*(m-1)*(1-2*c)
    if disc < 0: return -1
    x = ((m-2)*c+np.sqrt(disc))/(2*(m-1)*c)
    d = 1/(1+(m-1)*c*c*x*x)
    return d*(1+(m-1)*c*x)
for m in range(2, 16):
    v = max((g*(1+shatf(g*g, m)), g) for g in np.linspace(0.02, 0.9999, 20000))
    print(f"   m={m}: sup over gamma of gamma(1+shat_m(gamma^2)) = {v[0]:.6f} at gamma={v[1]:.4f}")
# asymptotics: gamma = 1-delta, m = kappa/delta: multiplier = 2 + (1-2/kappa) delta^2 + O(delta^3) ?
mp.dps = 60
def shm(c, m):
    disc = (m-2)**2*c*c-4*(m-1)*(1-2*c)
    x = ((m-2)*c+mp.sqrt(disc))/(2*(m-1)*c)
    d = 1/(1+(m-1)*c*c*x*x)
    return d*(1+(m-1)*c*x)
for kap in (1, 2, 3, 10):
    row = []
    for de in ('1e-3', '1e-4', '1e-5'):
        de = mpf(de)
        g = 1-de
        mu = g*(1+shm(g*g, mpf(kap)/de))
        row.append(mp.nstr((mu-2)/de**2, 8))
    print(f"   kappa={kap}: (mu-2)/delta^2 = {row}  expected 1-2/kappa = {1-2/kap:.6f}")
