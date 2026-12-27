"""Additive third compound L_3(X) on wedge^3 R^6 and exact positive-definiteness test."""
from itertools import combinations
import flint
TRIPLES = list(combinations(range(6), 3))
TIDX = {tr: i for i, tr in enumerate(TRIPLES)}
_OFF = []   # (row, col, l, i, sign): L[row][col] += sign * X[l][i]
for c, T in enumerate(TRIPLES):
    for p in range(3):
        for l in range(6):
            if l in T: continue
            new = list(T); new[p] = l
            # sign of permutation sorting `new`
            arr = list(new); sgn = 1
            for a in range(3):
                for b in range(2 - a):
                    if arr[b] > arr[b + 1]: arr[b], arr[b + 1] = arr[b + 1], arr[b]; sgn = -sgn
            _OFF.append((TIDX[tuple(arr)], c, l, T[p], sgn))
_DIAG = [(c, T) for c, T in enumerate(TRIPLES)]
def L3_flat(X):
    """X: 6x6 symmetric (ints or fmpz/fmpq). Returns the 400 entries of L_3(X) row-major."""
    L = [0] * 400
    for c, T in _DIAG:
        L[c * 20 + c] = X[T[0]][T[0]] + X[T[1]][T[1]] + X[T[2]][T[2]]
    for r, c, l, i, s in _OFF:
        L[r * 20 + c] += s * X[l][i]
    return L
def alternating_strict(cp):
    """cp: fmpz_poly = det(xI - A). True iff all roots > 0 (A symmetric => PD)."""
    n = cp.degree()
    cs = [cp[i] for i in range(n + 1)]
    # coefficient of x^i must have sign (-1)^(n-i), nonzero
    for i, c in enumerate(cs):
        s = 1 if (n - i) % 2 == 0 else -1
        if c * s <= 0: return False
    return True
def is_pd_int(Lflat):
    M = flint.fmpz_mat(20, 20, Lflat)
    return alternating_strict(M.charpoly())
