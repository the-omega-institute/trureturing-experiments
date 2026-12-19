from fractions import Fraction as F
from itertools import combinations, product

# Fixed charge fixture and exact slow-window inclusion constants.
for cutoff, p in product([256, 257, 4096], [F(1), F(3, 2), F(2)]):
    ell = p / cutoff
    nu = 1 - 3 * ell / 2
    L = 1 / nu
    J_sq = F(4, 3) * (L * L - 1)
    assert 0 < ell <= F(1, 12) and F(7, 8) <= nu < 1
    assert J_sq / (2 * L * (L + 1)) == ell
lambda_lower = F(7, 8) * F(2, 3) ** 2
assert lambda_lower == F(7, 18)
assert 4 ** 4 == 256 and (4 * lambda_lower) ** 12 > 64
assert F(2, 9) * F(23, 12) * (8 - 1) == F(161, 54) > 2

# Kernel and slope constants used by the finite difference.
q_at_one = 1 + F(1, 4)
assert F(1, 2) * F(3, 2) * 2 * q_at_one == F(15, 8)
assert F(4, 3) * F(15, 8) * 4 == 10
j0_lower = 1 - F(1, 4)
assert j0_lower == F(3, 4)
assert 2 * F(1, 4) * j0_lower ** 2 * (F(1, 3) - F(1, 5)) == F(3, 80)
assert F(3, 80) * 9 > F(1, 3)
slope_floor = F(1, 2) * F(1, 3) / (1 + 2 * 10) ** 2
assert slope_floor == F(1, 2646)

# Exact profile difference and signed endpoint-budget perturbations.
points = [1 + F(j, 8) for j in range(9)]
cases = 0
for (p1, p2), w, i in product(
    combinations(points, 2), [F(1, 2), F(2, 3), F(1)], [F(1, 3), F(4, 3), F(5), F(10)]
):
    for iL in [F(1, 3), (i + F(1, 3)) / 2, i]:
        h = p2 - p1
        profile = lambda p: 1 - p * w * iL / (1 + p * i)
        gap = p2 * w * iL / (1 + p2 * i) - p1 * w * iL / (1 + p1 * i)
        assert gap == w * iL * h / ((1 + p1 * i) * (1 + p2 * i))
        assert profile(p2) - profile(p1) == -gap
        assert slope_floor * h <= gap <= h / 4
        for e1, e2 in product([F(-1, 2000), F(1, 2000)], repeat=2):
            delta = (profile(p2) + e2) - (profile(p1) + e1)
            assert -h / 4 - abs(e1) - abs(e2) <= delta <= -slope_floor * h + abs(e1) + abs(e2)
        cases += 1

print(f"exact finite-difference arithmetic OK: {cases} quotient cases and {4 * cases} signed endpoint perturbations")
