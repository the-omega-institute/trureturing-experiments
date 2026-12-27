"""Third reader: existence half of Theorem 3 (a) for ALL real angles, by a finite exact computation (does not use the note's Fourier tables).

 Label set: three labels, e pairwise different.  The labels are not ordered, so e = (0,1,2) may be assumed.
 Claimed law (symmetric, uniform on cosets; coinciding rays add up):
     g_x h^m K and its inverse:  b_{x,m} = cos phi_w / (12 sin phi_x sin(phi_x - phi_w)),  m != e_x, w the label with e_w not in {e_x, m};
     h^j K: m_0 = (s+2M)/3, m_1 = m_2 = (s-M)/3,  s = -2 sum_x (1-2q_x) B_x,  M = -2 sum_x (1-q_x) Re beta_x.
 Why a grid is a proof.  Let P = prod sin phi_x * sin(phi_1-phi_2) sin(phi_2-phi_3) sin(phi_3-phi_1).
   P * b_{x,m} is a trigonometric polynomial of degree 1 in phi_x and 3 in each other angle.  A sextic monomial at the unit
   quaternion (cos(phi/2) + i sin(phi/2)) h^m k is a trigonometric polynomial of degree <= 3 in phi.  So P*(84 equations) have
   degree <= 4 in every angle, and P*m_j have degree 3.  Nine different angles for every variable determine such a polynomial.
 The program checks the 84 equations exactly at 9*9*9 points with P != 0; hence they hold identically, that is for all
 real angles with P != 0 (angles not 0 mod pi, pairwise different mod pi).
 The same law in the cotangents c_x = cot phi_x (labels numbered by their exponent e = 0,1,2; {x,m,w} = {0,1,2}):
     b_{x,m} = c_w (1 + c_x^2) / (12 (c_w - c_x)),   m_0 = (1 + c_1 c_2)/6,   m_1 = m_2 = (2 + c_0 (c_1 + c_2))/12;
 this is checked at the same points (both sides times P have degree <= 4 in every angle, so it holds identically).
 --break=weight, --break=mass and --break=cot must fail.
"""
import sys
import time

from own_base import *

BREAK = [a.split("=")[1] for a in sys.argv[1:] if a.startswith("--break=")]
t0 = time.time()
pool = []
for a in range(1, 9):
    for b in range(-8, 9):
        if b and gcd(a, b) == 1 and not any(same_mod_pi((a, b), g) for g in pool):
            pool.append((a, b))
assert len(pool) >= 27
grid = [pool[0:9], pool[9:18], pool[18:27]]
print("angles (a+bi) per variable:", grid)
allg = [g for G in grid for g in G]
# 27 different angles mod pi, none of them 0
assert all(g[0] * g[1] != 0 for g in allg) and not any(same_mod_pi(allg[i], allg[j]) for i in range(27) for j in range(i))
assert all(len(set(cs(g) for g in G)) == 9 for G in grid)


def avg(quats):
    """average of the 84 monomials over a list of quaternions (normalised), exact"""
    v = [Fr(0)] * 84
    for q in quats:
        n = norm(q) ** 3
        v = [s + Fr(t, n) for s, t in zip(v, monos(q))]
    return [s / len(quats) for s in v]


TT = [avg([ray(mul(HP[j], k)) for k in K4]) for j in range(3)]
V = {}
for g in allg:
    for m in range(3):
        L = [ray(mul(label(g, m), k)) for k in K4]
        a, b = avg(L), avg([ray(conj(q)) for q in L])
        V[g, m] = [x + y for x, y in zip(a, b)]                     # coset plus inverse coset
H = [Fr(t, 192) for t in HAAR]
REOM = (Fr(1), Fr(-1, 2), Fr(-1, 2))
bad = pts = cotbad = 0
for g1 in grid[0]:
    for g2 in grid[1]:
        for g3 in grid[2]:
            gs = (g1, g2, g3)
            C = [cs(g) for g in gs]
            tot = [Fr(0)] * 84
            s = M = Fr(0)
            for x in range(3):
                q = C[x][1] ** 2
                for m in range(3):
                    if m == x:
                        continue
                    w = 3 - x - m
                    sd = C[x][1] * C[w][0] - C[x][0] * C[w][1]          # sin(phi_x - phi_w)
                    b = C[w][0] / (12 * C[x][1] * sd)
                    if "weight" in BREAK:
                        b = C[x][0] / (12 * C[x][1] * sd)
                    cx, cw = C[x][0] / C[x][1], C[w][0] / C[w][1]
                    cotbad += "weight" not in BREAK and b != cw * (1 + cx * cx) / (12 * (cw - cx))
                    s += -2 * (1 - 2 * q) * b
                    M += -2 * (1 - q) * b * REOM[m]
                    tot = [u + b * v for u, v in zip(tot, V[gs[x], m])]
            mj = [(s + 2 * M) / 3, (s - M) / 3, (s - M) / 3]
            c = [v[0] / v[1] for v in C]
            sh = 1 if "cot" in BREAK else 0
            cotbad += mj != [(1 + c[1] * c[2]) / 6 + sh, (2 + c[0] * (c[1] + c[2])) / 12, (2 + c[0] * (c[1] + c[2])) / 12]
            if "mass" in BREAK:
                mj = [mj[1], mj[0], mj[2]]
            for j in range(3):
                tot = [u + mj[j] * v for u, v in zip(tot, TT[j])]
            pts += 1
            bad += tot != H
print("grid points:", pts, "| points where one of the 84 equations fails:", bad, "| failures of the cotangent formulas:", cotbad,
      "|", round(time.time() - t0), "s")
ok = bad == 0 and cotbad == 0 and pts == 729
print("RESULT: as stated" if ok else "RESULT: FAILED")
sys.exit(0 if ok else 1)
