"""Lemma 3 of the archived note, all rays of P^3(F_p) with N != 0, the 35 quartic equations (10.1) on the 41 points of A_g, solvable or not.
usage: python3 l3_fp.py p1 p2 ..."""
import sys, time, math
import numpy as np
from fractions import Fraction
from q190 import U, MONO4, haar_mono
from r2_fp_census import rays
from a5_fp_rank import qm
def rhs(p):
    out = []
    for m in MONO4:
        f = haar_mono((m[0] + 2, m[1], m[2], m[3])); out.append(f.numerator*pow(f.denominator, -1, p) % p)
    return np.array(out, dtype=np.int64)
def monos(q, p):
    pw = [np.stack([np.ones_like(q[0])]*5) for _ in range(4)]
    for t in range(4):
        for k in range(1, 5): pw[t][k] = pw[t][k - 1]*q[t] % p
    return np.stack([pw[0][m[0]]*pw[1][m[1]] % p*(pw[2][m[2]]*pw[3][m[3]] % p) % p for m in MONO4], 1)           # batch x 35
def run(p):
    t0 = time.time(); sol = []; tot = 0; b = rhs(p); inv = np.array([pow(int(x), -1, p) if x else 0 for x in range(p)], dtype=np.int64)
    for g in rays(p):
        g = g % p; n = (g*g).sum(1) % p; g = g[n != 0]; m = len(g); one = np.ones(m, dtype=np.int64); a, b0, c, d = g.T; cols = [monos((one, 0*one, 0*one, 0*one), p)]
        for u in U: cols.append(monos(tuple(one*(x % p) for x in u), p))
        for lead in ((a, b0, c, d), (-b0 % p, a, -d % p, c)):                                       # g and i g
            for u in U:
                q = qm(lead, tuple(one*(x % p) for x in u), p); cols.append(monos(q, p)); cols.append(monos((q[0], -q[1] % p, -q[2] % p, -q[3] % p), p))
        # every column may be scaled freely (rays): quartic forms take values proportional to |q|^4
        A = np.stack(cols + [np.repeat(b[None, :], m, 0)], 2); nc = A.shape[2]; rk = np.zeros(m, dtype=np.int64); idx = np.arange(m); rows = np.arange(35); bad = None
        for j in range(nc):
            nz = (A[:, :, j] != 0) & (rows[None, :] >= rk[:, None]); has = nz.any(1)
            if j == nc - 1: bad = has; break
            h = idx[has]
            if not len(h): continue
            pv = nz[h].argmax(1); k = rk[h]; tmp = A[h, pv].copy(); A[h, pv] = A[h, k]; tmp = tmp*inv[tmp[:, j]][:, None] % p; A[h, k] = tmp
            f = A[h][:, :, j].copy(); f[np.arange(len(h)), k] = 0; A[h] = (A[h] - f[:, :, None]*tmp[:, None, :]) % p; rk[h] += 1
        tot += m; sol += [tuple(int(v) for v in x) for x in g[~bad]]
    print('F_%d (p = %d mod 3): %d rays, solvable %d %s   [%.1fs]' % (p, p % 3, tot, len(sol), sol[:3], time.time() - t0)); sys.stdout.flush(); return len(sol)
if __name__ == '__main__':
    r = {int(x): run(int(x)) for x in sys.argv[1:] or (5, 7, 11, 13, 17)}
    ok = all(v == (16 if p == 5 else 0) for p, v in r.items()); print('expected: 16 at p = 5 (archived note), 0 for p > 5'); print('RESULT: as stated' if ok else 'RESULT: FAILED')
