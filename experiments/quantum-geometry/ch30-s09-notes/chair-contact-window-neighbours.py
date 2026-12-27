"""Check program for chair-contact-window-neighbours.md (standard library only)."""
from fractions import Fraction as F
from itertools import product
from math import log as flog, pi as PI

from exact_tools import add, atan, check, div, finish, log, mul, pi, sqrt, sub

d = F(1, 8)
unit = list(product((0, 1), repeat=3))
central = [(i - 1, j - 1, k - 1) for i, j, k in unit if (i, j, k) != (1, 1, 1)]
outer = []                              # lower corners, z coordinate relative to the central chair
for s in product((-1, 1), repeat=3):
    if s == (1, 1, 1):
        continue
    for c in unit[1:]:
        low = [min(s[i] * (c[i] + d * (i < 2)), s[i] * (c[i] + 1 + d * (i < 2))) for i in range(3)]
        outer.append(tuple(low))
check("cells: central, outer", (len(central), len(outer)), (7, 49))


def square(x, y):
    return [(x + i, y + j) for i, j in product((0, 1), repeat=2)]


def overlap(p, q, axes):
    """Interior overlap of two rectangles (separating axes)."""
    return all(min(max(a), max(b)) > max(min(a), min(b)) for u, v in axes
               for a, b in [([u * x + v * y for x, y in p], [u * x + v * y for x, y in q])])


good = floor_ok = True
tested = 0
for k in range(-52, 53):
    t = F(k, 128)                       # half-angle tangent, |yaw| below 45 degrees
    c, s = (1 - t * t) / (1 + t * t), 2 * t / (1 + t * t)
    clear_expected = c + abs(s) <= 1 + d
    for turn in range(4):
        def rot(p):
            return [(c * x - s * y, s * x + c * y) for x, y in p]
        axes = ((1, 0), (0, 1), (c, s), (-s, c))
        clear = not any(overlap(rot(square(x, y)), square(u, v), axes)
                        for x, y, z in central for u, v, w in outer if z == w)
        good &= clear == clear_expected
        if k == 0:
            floor_ok &= overlap(rot(square(0, 0)), square(d, d), axes) == (turn == 0)
        if clear and turn == 0:
            floor_ok &= all(0 < c * x + s * y < 1 and 0 < -s * x + c * y < 1
                            for x, y in product((F(1, 4), F(1, 2)), repeat=2))
        c, s = -s, c
        tested += 1
check(f"{tested} yaws: clear exactly when cos j + sin j <= 9/8 (j is the folded yaw)", good)
check("the marked panel keeps contact at the right quarter turn and has none at the three others", floor_ok)

# beta: tan beta is the smaller root of 64(1+t)^2 = 81(1+t^2), i.e. 17t^2 - 128t + 17 = 0
tan_b = div(sub(64, sqrt(F(64 ** 2 - 17 ** 2))), 17)
beta = (atan(tan_b[0])[0], atan(tan_b[1])[1])
h1, h2 = atan(F(144, 745)), atan(F(65, 756))
check("h2 < beta < min(h1, 2 h2)", h2[1] < beta[0] and beta[1] < min(h1[0], 2 * h2[0]))
check("beta < 1/2, so tan beta < 1/2 holds too", beta[1] < F(1, 2) and tan_b[1] < F(1, 2))
print(f"      beta = {float(beta[0]):.12f}, beta - h2 = {float(sub(beta, h2)[0]):.12f}")

# ---- the phase test ----
L = {p: log(F(p)) for p in (2, 3, 5, 7, 11)}
D = div(pi(), mul(2, log(F(22, 9))))
delta = mul(mul(4, D), log(F(22, 21)))
print(f"      D_* = {float(D[0]):.12f}, delta = {float(delta[0]):.12f}")
check("e_* = delta/4 = 0.0817543 to 7 digits", all(abs(x / 4 - F("0.0817543")) < F(1, 2 * 10 ** 7) for x in delta))
rate = div(delta, pi())
check("delta/pi = 10.4093 percent to 4 digits", all(abs(100 * x - F("10.4093")) < F(1, 2 * 10 ** 4) for x in rate))
two_pi = mul(2, pi())


def residual(p, q):
    """4(D_* + q)(log p - log 3)."""
    return mul(mul(4, add(D, q)), sub(L[p], L[3]))


q = (F(-1, 100), F(1, 100))
check("prime 7: residual is -delta modulo a turn at q = 0",
      max(abs(x) for x in sub(add(residual(7, 0), delta), two_pi)) < F(1, 10 ** 30))
check("prime 5: residual in (3, 4)", 3 < residual(5, q)[0] and residual(5, q)[1] < 4)
check("prime 2 (own value): residual in (-3, -2)", -3 < residual(2, q)[0] and residual(2, q)[1] < -2)
r11 = sub(residual(11, q), two_pi)
check("prime 11 (own value): residual minus a turn in (2, 4)", 2 < r11[0] and r11[1] < 4)
check("the two swap residuals cancel at q = 0: 4 D_* log(22/9) = 2 pi",
      max(abs(x) for x in sub(mul(mul(4, D), log(F(22, 9))), two_pi)) < F(1, 10 ** 30))
check("(7/3)^2 > 22/9, so the two phase arcs overlap", F(49, 9) > F(22, 9))

# floating-point test of the compatibility rule, starting from the five programmed centres
primes = (2, 3, 5, 7, 11)
offset = {2: 0.3, 3: -0.7, 5: 0.1, 7: 1.3, 11: -0.2}
rho = {p: 4 * flog(p) for p in primes}
Df = PI / (2 * flog(22 / 9))
df = 4 * Df * flog(22 / 21)
a, b, c = (rho[p] - rho[3] for p in (7, 11, 2))


def least_error(x, y, suspects):
    best = 9.0
    for names in (primes, (11, 3, 5, 7, 2)):
        for bad_x, bad_y in product(suspects, repeat=2):
            res = sorted((rho[p] * x + offset[p] - rho[r] * y - offset[r]) % (2 * PI)
                         for p, r in zip(primes, names) if p != bad_x and r != bad_y)
            gap = max(v - u for u, v in zip(res, res[1:] + [res[0] + 2 * PI]))
            best = min(best, (2 * PI - gap) / 4)
    return best


good, cases = True, 0
for suspects in ((2, 5), (5, 11)):
    for q in (-0.01, -0.003, 0.0, 0.003, 0.01):
        lo, hi = -df - b * q, df + c * q
        for u in [k * PI / 60 for k in range(-60, 60)] + [lo - 1e-6, lo + 1e-6, hi - 1e-6, hi + 1e-6]:
            x = (u - 18 * PI - Df * b - offset[2] + offset[11]) / (rho[2] - rho[11])
            fits = least_error(x, x - Df - q, suspects) <= df / 4 + 1e-11
            good &= fits == (q >= 0 and lo < u < hi)
            cases += 1
check(f"{cases} synthetic cases agree with the rule q >= 0 and -delta - bq <= u <= delta + cq", good)
finish()
