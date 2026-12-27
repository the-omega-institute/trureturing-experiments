"""Exact data of the book configuration in Q(t) (shared by the checkers)."""
from qt import *
from fractions import Fraction

PAIRS = [(i, j) for i in range(7) for j in range(i + 1, 7) if (i, j) != (0, 6)]
R = [[0] * 7 for _ in range(6)]
for k in range(1, 7):
    R[k - 1][k] = 1; R[k - 1][k - 1] = -1
def Kder(m):
    """dK/d eps_m as an integer matrix times 1/2: returns integer matrix 2*K_m."""
    i, j = PAIRS[m]
    ri = [R[r][i] for r in range(6)]; rj = [R[r][j] for r in range(6)]
    return [[-(ri[a] * rj[b] + rj[a] * ri[b]) for b in range(6)] for a in range(6)]
K2D = [Kder(m) for m in range(20)]          # 2*K_m, integer entries

def book_D():
    t = QT.gen(); one = QT(1)
    w = t + 2
    e2 = t + fmpq(3, 2)
    c2 = (t + 1) * (t + 1) / e2
    a2 = (one - t) * (one - t) / (c2 * 4)
    b2 = fmpq(5, 6) - t - a2
    d2 = w - w * w / 6 - c2
    ce = t + 1; ac = (one - t) / 2; ae = (one - t) * e2 / ((t + 1) * 2)
    bd = (t * 5 + 1) / 6
    checks = {
        'b2*d2 == bd^2': (b2 * d2 - bd * bd).is_zero(),
        'b2 > 0': b2.sign() > 0, 'd2 > 0': d2.sign() > 0, 'e2 > 0': e2.sign() > 0,
        'c = (1+t)/e > 0, bd > 0': (t + 1).sign() > 0 and bd.sign() > 0,
        'a = (1-t)/(2c) > 0': (one - t).sign() > 0,
        'ac*ac == a2*c2': (ac * ac - a2 * c2).is_zero(),
        'ae*ae == a2*e2': (ae * ae - a2 * e2).is_zero(),
        'ce*ce == c2*e2': (ce * ce - c2 * e2).is_zero(),
    }
    Z = [QT(0), QT(1), w, QT(3), QT(6) - w, QT(5), QT(6)]
    H = [[QT(0)] * 7 for _ in range(7)]
    def setH(i, j, v): H[i][j] = v; H[j][i] = v
    setH(1, 1, a2 + b2); setH(1, 2, ac + bd); setH(1, 3, ae); setH(1, 4, ac - bd); setH(1, 5, a2 - b2)
    setH(2, 2, c2 + d2); setH(2, 3, ce); setH(2, 4, c2 - d2); setH(2, 5, ac - bd)
    setH(3, 3, e2); setH(3, 4, ce); setH(3, 5, ae)
    setH(4, 4, c2 + d2); setH(4, 5, ac + bd); setH(5, 5, a2 + b2)
    G = [[H[i][j] + Z[i] * Z[j] / 6 for j in range(7)] for i in range(7)]   # Gram of x_0..x_6 (x_0 = 0)
    D = [[G[i][i] + G[j][j] - G[i][j] * 2 for j in range(7)] for i in range(7)]
    return D, G, checks

def K_from_G(G):
    return [[G[k][l] - G[k][l - 1] - G[k - 1][l] + G[k - 1][l - 1] for l in range(1, 7)] for k in range(1, 7)]
