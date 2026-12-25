#!/usr/bin/env python3
"""Second, independent floating-point check of the four-switch graphs (note.md).
Only numpy.  Shares no code with radial-cone-four-switch-certificate.py and uses other routes:
  - clique sums: logarithms and direct O(n^2) convolutions instead of polynomial balls;
  - the graph law: the full array over the 12^6 states of (h_A,h_B,h_C,A',B',C');
  - leaves: contraction with the 12 x 12 arm matrix; pair tables and q read off from the definition.
It reads the member list from the certificate file as text.  Agreement is asked to 1e-10.
usage: python3 radial-cone-four-switch-second-check.py [largest n_S to include, default 2000]"""
import sys, re, ast, math
import numpy as np
LIMIT = int(sys.argv[1]) if len(sys.argv) > 1 else 2000
bad = 0
def check(name, cond):
    global bad
    print('[ok]  ' if cond else '[FAIL]', name, flush=True)
    bad += (not cond)
coset = np.arange(12) // 4
SAME = np.eye(12, dtype=bool); COS = coset[:, None] == coset[None, :]
def arm(x, y, z): return np.where(SAME, x, np.where(COS, z, y)).astype(float)

def lconv(a, b):
    """log of the convolution of exp(a) and exp(b), truncated to the same length"""
    n = len(a) - 1; out = np.empty(n + 1)
    for N in range(n + 1):
        t = a[:N + 1] + b[N::-1]; m = t.max(); out[N] = m + math.log(np.exp(t - m).sum())
    return out
def ltop(a, b):
    t = a + b[::-1]; m = t.max(); return m + math.log(np.exp(t - m).sum())
def ratios(n, b, g):
    N = np.arange(n + 1, dtype=float)
    lf = np.concatenate([[0.0], np.cumsum(np.log(np.arange(1, n + 1)) - math.log(n / 12))])
    A = [N * (N - 1) / 2 * math.log1p(b) + m * N * math.log1p(g) - lf for m in range(4)]
    P2 = lconv(A[0], A[0]); P3 = lconv(P2, A[0]); P6 = lconv(P3, P3); P9 = lconv(P6, P3)
    P10 = lconv(P9, A[0]); P11 = lconv(P10, A[0])
    f3 = ltop(A[3], P11); f2 = ltop(lconv(A[2], A[1]), P10); f1 = ltop(lconv(lconv(A[1], A[1]), A[1]), P9)
    return math.exp(f3 - f1), math.exp(f2 - f1)

I = np.arange(12)
def factor(f):
    a, b, c = np.meshgrid(I, I, I, indexing='ij'); eq = (a == b).astype(int) + (a == c) + (b == c)
    return np.where(eq == 3, f[0], np.where(eq == 1, f[1], 1.0))
def law(fS, fP):
    E = arm(2, 1, 0); FS, FP = factor(fS), factor(fP)
    # indices h_A h_B h_C (a b c) and A' B' C' (x y z)
    W = np.einsum('abc,ax,by,cz,xbc,yac,zab->xyz', FS, E, E, E, FP, FP, FP, optimize=True)
    return W / W.sum()
def pair(W):
    out = []
    for ax in (2, 1, 0):
        T = W.sum(axis=ax); s0 = T[SAME].sum(); s2 = T[COS & ~SAME].sum(); out.append((s0, s2))
    return out
def reading(W):
    c = coset; ok = np.zeros((12, 12, 12), bool)
    for a in I:
        for b in I:
            for d in I: ok[a, b, d] = c[a] == c[b] == c[d] and len({a, b, d}) == 3
    return W[ok].sum()
def finish(W):
    s0 = np.mean([p[0] for p in pair(W)]); s2 = np.mean([p[1] for p in pair(W)])
    L = s0 - s2 / 3; M = (4 * s2 - 1 + 3 * L) / 2; u, v = 0.2 / math.sqrt(L), 0.1 / math.sqrt(M)
    K = arm((1 + 9 * u + 2 * v) / 12, (1 - v) / 12, (1 - 3 * u + 2 * v) / 12)
    cone = K.min() >= -1e-15 and K[0, 0] >= K[0, 4] >= K[0, 1] and K[0, 0] + K[0, 1] >= 2 * K[0, 4]
    T = np.einsum('abc,ax,by,cz->xyz', W, K, K, K, optimize=True)
    return L, M, cone, pair(T), reading(T)

s, p = 213.4257609277874, 0.3250276579847382
W = law((1 + s, 1), (1 + p, 1)); prs = pair(W)
check('limit law at (s*, p*): tables 0.115, 0.225 and q* = %.12f' % reading(W),
      all(abs(a - 0.115) < 1e-12 and abs(b - 0.225) < 1e-12 for a, b in prs) and abs(reading(W) - 0.0403288278415881) < 1e-12)
src = open(__file__.replace('second-check', 'certificate')).read()
members = ast.literal_eval(re.search(r'MEMBERS = (\[.*?\n\])', src, re.S).group(1))
expect = ast.literal_eval(re.search(r'EXPECTED = (\{.*?\n\})', src, re.S).group(1))
for m in members:
    if m['nS'] > LIMIT: continue
    fS = ratios(m['nS'], float(m['bS']), float(m['gS'])); fP = ratios(m['nP'], float(m['bP']), float(m['gP']))
    L, M, cone, prs, q = finish(law(fS, fP))
    check('n_S = %d, n_P = %d: 25L-1 = %.4e, 100M-1 = %.4e, q = %.13f, q - 129/3200 = %+.4e' % (m['nS'], m['nP'], 25 * L - 1, 100 * M - 1, q, q - 129 / 3200),
          cone and all(abs(a - 0.115) < 1e-12 and abs(b - 0.225) < 1e-12 for a, b in prs) and abs(q - expect[m['nS']]) < 1e-10)
print('RESULT: FAILED' if bad else 'RESULT: as stated'); sys.exit(1 if bad else 0)
