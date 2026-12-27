"""Second reading: end-to-end check of the chain "certificate of the representative + transport" for all 96 maps at random integer points g
(sample points only; the identities themselves are proved in p4/p5, the transport identity in p1).
For gamma = M gamma0 M^-1 put g0 = M^-1 g.  The form q -> F_{g0}(conj(o) q o) must vanish on the 100 addresses of U + {g, gamma g} computed
from the definition, and its Haar mean must be C/192 N^k (S1 + 3 S2)(g), which is positive unless g is one of the 24 rays.
S1 + 3 S2 is also checked to be invariant under all 96 maps.   usage: python3 p13_all96.py .."""
import random, sys, time
from q195 import *

folder = sys.argv[1]
MAPS = {'id': (ONE, ONE), 'C3': ((1, 1, 1, 1), ONE), 'A1': ((1, 1, 0, 0), ONE), 'A2': ((1, 1, 0, 0), J), 'B': ((0, 1, 1, 0), I),
        'I1': (K, ONE), 'I2': (I, K), 'I3': (K, K), 'I4': ((0, 1, 1, 0), ONE), 'I5': (ONE, K)}
t0 = time.time()
rnd = random.Random(96)
cert = {}
for n, x in MAPS.items():
    C, k, rows = read_cert(f'{folder}/cert_{n}.txt')
    cert[n] = (C, k, expand(rows, gamma_group(map_lin(*x))))
G = {map_lin(o, v): (o, v) for o, v in ALLMAPS}
inv = {A: next(B for B in G if lin_ray(lin_mul(A, B)) == ID) for A in G}


def tgt(g):
    s = 0
    for a in range(4):
        for b in range(a + 1, 4):
            c, d = [x for x in range(4) if x not in (a, b)]
            s += (g[a]*g[b]*(g[a]**2 - g[b]**2))**2 + 3*(g[a]*g[b]*(g[c]**2 - g[d]**2))**2
    return s


ok, used, npos = True, {}, 0
for A, (o, v) in sorted(G.items()):
    n, M = next((n, M) for n, x in MAPS.items() for M in sorted(G) if lin_ray(lin_mul(lin_mul(M, map_lin(*x)), inv[M])) == A)
    used[n] = used.get(n, 0) + 1
    oM = G[M][0]
    C, k, F = cert[n]
    for _ in range(3):
        g = tuple(rnd.randint(-12, 12) for _ in range(4))
        if not any(g):
            continue
        g0 = lin_apply(inv[M], g)
        Phi = {b: sum(c*g0[0]**a[0]*g0[1]**a[1]*g0[2]**a[2]*g0[3]**a[3] for a, c in d.items()) for b, d in F.items()}
        val = lambda q: sum(c*q[0]**b[0]*q[1]**b[1]*q[2]**b[2]*q[3]**b[3] for b, c in Phi.items())
        L = U + [g, mul(mul(mul(o, g), conj(o)), v)]
        for x in L:
            for y in L:
                ok &= val(mul(mul(conj(oM), mul(x, conj(y))), oM)) == 0
        m = sum(c*haar192(b) for b, c in Phi.items())
        want = C*norm(g)**k*(tgt(g) if n != 'id' else 1)
        ok &= m == want and (m > 0) == (n == 'id' or ray(g) not in Oset)
        ok &= tgt(lin_apply(A, g)) == tgt(g)
        npos += m > 0
        ok &= val(mul(mul(conj(oM), (1, 2, 3, 5)), oM)) != 0                      # control: not an address
print('maps by certificate:', used, '| total', sum(used.values()), '| points with positive mean', npos, '| secs', int(time.time() - t0))
print('RESULT:', 'as stated' if ok and sum(used.values()) == 96 else 'FAILED')
sys.exit(0 if ok else 1)
