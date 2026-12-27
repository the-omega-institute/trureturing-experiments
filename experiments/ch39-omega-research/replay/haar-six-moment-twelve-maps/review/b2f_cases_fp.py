"""Section 9.2: exhaustive test of the case analysis over F_p.
For every ray of P^3(F_p) with N != 0 decide whether there are x, y with
   16 (x+y)(1-kappa) = 1,   (x+y)(F_g(w) + F_h(w)) has no w_i^3, w_i w_j^2 terms,   (9.3).
The argument of the note uses only field operations (and unit rows/columns), so over any field of characteristic > 3 solvability must force R_2k^2 = 1 for some k.
Over F_p with 2 a square the families kappa = 0 with a column (1,1,0)/sqrt 2 really occur, so every sub-case is exercised.
usage: python3 b2f_cases_fp.py p1 p2 ..."""
import sys, time
import numpy as np
from r2_fp_census import rays
def mats(g, p):
    a, b, c, d = g.T
    return [[(a*a + b*b - c*c - d*d) % p, 2*(b*c - a*d) % p, 2*(b*d + a*c) % p], [2*(b*c + a*d) % p, (a*a - b*b + c*c - d*d) % p, 2*(c*d - a*b) % p], [2*(b*d - a*c) % p, 2*(c*d + a*b) % p, (a*a - b*b - c*c + d*d) % p]]
def run(p):
    t0 = time.time(); inv = np.array([pow(int(x), -1, p) if x else 0 for x in range(p)], dtype=np.int64); st = dict(rays=0, solvable=0, k_nonzero=0, k_zero=0, col=[0, 0, 0], viol=0, xeqy=0)
    prods = 0
    for g in rays(p):
        g = g % p; n = (g*g).sum(1) % p; g = g[n != 0]; n = n[n != 0]; M = mats(g, p); ni = inv[n]; Rm = [[M[i][j]*ni % p for j in range(3)] for i in range(3)]
        st['rays'] += len(n)
        kap = np.zeros(len(n), dtype=np.int64)
        for (i, j, k) in ((0, 1, 2), (0, 2, 1), (1, 0, 2), (1, 2, 0), (2, 0, 1), (2, 1, 0)): kap = (kap + Rm[0][i]*Rm[1][j] % p*Rm[2][k]) % p
        # F_g(w) = prod_k (R^T w)_k ; F_h(w) = - F_g(P w): coefficients of w_i^3 and w_i w_j^2
        def cf(i, j, sg=None):
            rows = Rm if sg is None else [[Rm[1][k] for k in range(3)], [Rm[0][k] for k in range(3)], [-Rm[2][k] % p for k in range(3)]]
            if i == j: return rows[i][0]*rows[i][1] % p*rows[i][2] % p
            return (rows[i][0]*rows[j][1] % p*rows[j][2] + rows[j][0]*rows[i][1] % p*rows[j][2] + rows[j][0]*rows[j][1] % p*rows[i][2]) % p
        ok = kap != 1
        for i in range(3):
            for j in range(3): ok &= (cf(i, j) - cf(i, j, 1)) % p == 0                 # F_g(w) - F_g(Pw)
        # (9.3) with x + y = s, s = 1/(16 (1-kappa)); homogeneous in (x,y): scale so that x + y = 1, y = 1 - x
        A0, A1 = Rm[0][0]*Rm[1][0] % p, Rm[0][1]*Rm[1][1] % p; B0, B1 = Rm[2][0]*(Rm[1][0] - Rm[0][0]) % p, Rm[2][1]*(Rm[1][1] - Rm[0][1]) % p
        u1, v1, u2, v2 = (A0 - A1) % p, -A1 % p, (B0 - B1) % p, -B1 % p                                          # u x = v
        sol = ((u1*v2 - u2*v1) % p == 0) & ~((u1 == 0) & (v1 != 0)) & ~((u2 == 0) & (v2 != 0)); s = ok & sol
        pm = np.zeros(len(n), dtype=bool)
        for k in range(3): pm |= Rm[2][k]*Rm[2][k] % p == 1
        st['solvable'] += int(s.sum()); st['viol'] += int((s & ~pm).sum()); st['k_nonzero'] += int((ok & (kap != 0)).sum()); z = ok & (kap == 0); st['k_zero'] += int(z.sum())
        # the claims inside the two cases
        two0 = sum((Rm[2][k] == 0).astype(int) for k in range(3)); st.setdefault('kappa!=0 but not two zeros in row 2', 0); st['kappa!=0 but not two zeros in row 2'] += int((ok & (kap != 0) & (two0 < 2)).sum())
        any0 = np.zeros(len(n), dtype=bool)
        for k in range(3):
            f0 = ((Rm[0][k] - Rm[1][k]) % p == 0) & (Rm[2][k] == 0); any0 |= f0; st['col'][k] += int((z & f0).sum())
        st.setdefault('kappa=0 but no factor of (9.2) identically zero', 0); st['kappa=0 but no factor of (9.2) identically zero'] += int((z & ~any0).sum())
    good = st['viol'] == 0 and st['kappa!=0 but not two zeros in row 2'] == 0 and st['kappa=0 but no factor of (9.2) identically zero'] == 0
    print('F_%d (2 is %sa square): %s   [%.1fs]' % (p, '' if pow(2, (p - 1)//2, p) == 1 else 'not ', st, time.time() - t0)); sys.stdout.flush(); return good
if __name__ == '__main__':
    ok = all([run(int(x)) for x in sys.argv[1:] or (7, 11, 17, 23)]); print('RESULT: as stated' if ok else 'RESULT: FAILED')
