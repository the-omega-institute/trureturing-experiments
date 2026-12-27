"""Second reader: rank statements of section 3 of the note, recomputed in own Q(t) arithmetic"""
from fractions import Fraction as Fr
import core as c
from field import *
from field import _e
t = T
w = t + 2; e2 = t + Fr(3, 2); c2 = (1 + t) * (1 + t) / e2; a2 = (1 - t) * (1 - t) / (4 * c2)
b2 = Fr(5, 6) - t - a2; d2 = w - w * w * Fr(1, 6) - c2
ac = (1 - t) * Fr(1, 2); ce = 1 + t; ae = (1 - t) * e2 / (2 * (1 + t))
# errors by the shortest route: 16 of them +-t, the other four from the book's formulas
sg = {(0, 1): -1, (0, 2): 1, (0, 3): 1, (0, 4): -1, (0, 5): -1, (1, 2): -1, (1, 4): 1, (1, 6): -1, (2, 3): -1, (2, 5): 1,
      (2, 6): -1, (3, 4): -1, (3, 6): 1, (4, 5): -1, (4, 6): 1, (5, 6): -1}
oth = {(1, 3): 1 - 2 * ae, (3, 5): 1 - 2 * ae, (1, 5): 4 * b2 - Fr(4, 3), (2, 4): 4 * d2 + (2 - 2 * t) * (2 - 2 * t) * Fr(1, 6) - 2}
eps = [sg[p] * t if p in sg else oth[p] for p in c.PAIRS]
K = [[_e(x) * Fr(1, 2) for x in r] for r in c.full_from_upper(c.twoK_upper(eps))]
kern, rk = kernel(K)
N = tr_(kern)
B = [mm(tr_(N), mm([[E(Fr(c.TK[m][a][b], 2)) for b in range(6)] for a in range(6)], N)) for m in range(20)]
rows = [[x[0][0], x[1][1], x[2][2], x[0][1], x[0][2], x[1][2]] for x in B]
_, rL = kernel(rows)
ina = [c.INDEX[p] for p in oth]
_, rI = kernel([rows[m] for m in ina])
print("    rank K* = %d ; rank of L (20 x 6) = %d, so dim T = %d ; rank of the four inactive B_m = %d" % (rk, rL, 20 - rL, rI))
# characteristic polynomial of K* : x^3 (x^3 - e1 x^2 + e2 x - e3) with e1, e2, e3 > 0
A = [[x.iv() for x in r] for r in K]
TABLES_OK = rk == 3 and rL == 6 and rI == 4
