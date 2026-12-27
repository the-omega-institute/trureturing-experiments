"""Second reader: checks of core.py against things it does not use."""
import random
from fractions import Fraction as Fr
import numpy as np
import core as c

random.seed(20903)


def main():
    # (1) K(eps) from the definition equals the Gram matrix of increments of random rational points
    #     (here x_6 arbitrary, so the (0,6) error is added by hand).
    for _ in range(50):
        dim = random.choice([1, 2, 3, 4, 5, 6])
        x = [[Fr(0)] * dim] + [[Fr(random.randint(-50, 50), random.randint(1, 9)) for _ in range(dim)] for _ in range(6)]
        D = [[sum((a - b) ** 2 for a, b in zip(x[i], x[j])) for j in range(7)] for i in range(7)]
        y = [[x[k][d] - x[k - 1][d] for d in range(dim)] for k in range(1, 7)]
        G2 = [[2 * sum(a * b for a, b in zip(y[i], y[j])) for j in range(6)] for i in range(6)]
        assert c.twoK_from_D(D) == G2
        # affine formula, with the (0,6) direction added
        eps = [D[i][j] - (j - i) for (i, j) in c.PAIRS]
        U = c.twoK_upper(eps)
        e06 = D[0][6] - 6
        Z = [[0] * 7 for _ in range(7)]
        Z[0][6] = Z[6][0] = 1
        E06 = c.twoK_from_D(Z)
        for n, (a, b) in enumerate(c.UP):
            assert U[n] + e06 * E06[a][b] == G2[a][b]
    print("K(eps) equals the Gram matrix of increments: 50 random rational point sets, dims 1..6")
    # (2) linear map R^21 -> Sym_6 is bijective: rank 21 over Q
    rows = [c.TKU[m][:] for m in range(20)]
    Z = [[0] * 7 for _ in range(7)]
    Z[0][6] = Z[6][0] = 1
    E06 = c.twoK_from_D(Z)
    rows.append([E06[a][b] for (a, b) in c.UP])
    A = [[Fr(v) for v in r] for r in rows]
    rank = 0
    for col in range(21):
        p = next((r for r in range(rank, 21) if A[r][col] != 0), None)
        if p is None:
            continue
        A[rank], A[p] = A[p], A[rank]
        for r in range(rank + 1, 21):
            f = A[r][col] / A[rank][col]
            if f:
                A[r] = [x - f * y for x, y in zip(A[r], A[rank])]
        rank += 1
    assert rank == 21
    print("the 21 direction matrices are a basis of Sym_6 (rank 21)")
    # (3) the 21 readings of K: D(i,j) = sum of K over the block (i,j]x(i,j]; readings of 2K_m
    for m, (i0, j0) in enumerate(c.PAIRS):
        for i in range(7):
            for j in range(i + 1, 7):
                s = sum(c.TK[m][a][b] for a in range(i, j) for b in range(i, j))
                assert s == (2 if (i, j) == (i0, j0) else 0)
    print("reading (i,j) of K_m is 1 for the m-th pair and 0 for the other 20 pairs (incl. (0,6))")
    # (4) the two exact criteria agree with each other and with floating eigenvalues away from the boundary
    agree = 0
    near = 0
    pos = 0
    for trial in range(4000):
        kind = trial % 4
        if kind == 0:
            M = [[random.randint(-9, 9) for _ in range(6)] for _ in range(6)]
            M = [[M[a][b] + M[b][a] + (30 if a == b else 0) * random.choice([0, 1]) for b in range(6)] for a in range(6)]
        elif kind == 1:
            # integer matrix with prescribed small sums
            Y = [[random.randint(-6, 6) for _ in range(6)] for _ in range(random.choice([2, 3, 4]))]
            M = [[sum(r[a] * r[b] for r in Y) for b in range(6)] for a in range(6)]
            sh = random.choice([-1, 0, 1])
            for a in range(6):
                M[a][a] += sh
        elif kind == 2:
            eps = [random.choice([-1, 1]) * c.T1 for _ in range(20)]
            M = c.full_from_upper(c.integral(c.twoK_upper(eps)))
        else:
            d = [random.randint(-5, 9) for _ in range(6)]
            M = [[d[a] if a == b else 0 for b in range(6)] for a in range(6)]
        U = [M[a][b] for (a, b) in c.UP]
        g1 = c.three_sum_positive(U)
        g2 = c.three_sum_positive_ldl(U)
        assert g1 == g2, (M, g1, g2)
        w = np.linalg.eigvalsh(np.array(M, dtype=float))
        f = w[:3].sum()
        if abs(f) > 1e-7 * max(1, abs(w).max()):
            assert g1 == (f > 0)
            agree += 1
        else:
            assert not g1 or f > 0
            near += 1
        pos += g1
    print("criterion 1 (power sums on 6x6) = criterion 2 (Bareiss on own 20x20): 4000 matrices, positive", pos,
          "; float agrees on", agree, "; near-zero cases", near)
    # diagonal cases with exact zero sum
    assert not c.three_sum_positive([0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 1, 0, 1])
    U = [0] * 21
    for n, (a, b) in enumerate(c.UP):
        if a == b:
            U[n] = [-1, 0, 1, 1, 1, 1][a]
    assert not c.three_sum_positive(U) and not c.three_sum_positive_ldl(U)
    U[0] = 0
    assert c.three_sum_positive(U) and c.three_sum_positive_ldl(U)
    print("exact zero sum is not positive; smallest positive sum accepted")
    # (5) reflection
    for _ in range(20):
        eps = [Fr(random.randint(-9, 9), 7) for _ in range(20)]
        ref = [eps[c.REFL[m]] for m in range(20)]
        A = c.full_from_upper(c.twoK_upper(eps))
        B = c.full_from_upper(c.twoK_upper(ref))
        assert all(B[a][b] == A[5 - a][5 - b] for a in range(6) for b in range(6))
    print("reflection (i,j)->(6-j,6-i) acts on K as reversal of the six indices")
    print("RESULT: as stated")


main()
