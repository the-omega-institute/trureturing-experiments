from fractions import Fraction as F
from math import factorial, isqrt

primes = (150001, 150011, 160001, 160009, 194483,
          194507, 234259, 234271, 279847, 279857)
signs = (1, -1, -1, 1, 1, -1, -1, 1, 1, -1)
X = 300000**12
h = F(1, 4 * (X + 1))
T = 8000 * (X + 1)
J, Q = 10**45, 10**55

def W(k, j):
    return sum(F(m, k**m - 1) for m in (8 + j, 12 + j))

def floor(x):
    return x.numerator // x.denominator

def ceil(x):
    return -floor(-x)

rows = [[W(k, j) for j in range(4)] + [-W(k, 4)]
        for k in (20, 21, 22, 23)]
for j in range(4):
    pivot = next(i for i in range(j, 4) if rows[i][j] != 0)
    rows[j], rows[pivot] = rows[pivot], rows[j]
    rows[j] = [x / rows[j][j] for x in rows[j]]
    for i in range(4):
        if i != j:
            factor = rows[i][j]
            rows[i] = [x - factor * y for x, y in zip(rows[i], rows[j])]
c = [row[-1] for row in rows] + [F(1)]
assert all(sum(c[j] * W(k, j) for j in range(5)) == 0
           for k in (20, 21, 22, 23))

e_lo = F(1359, 500)
e_hi = F(11, 4)
assert e_lo < sum(F(1, factorial(k)) for k in range(7))
assert sum(F(1, factorial(k)) for k in range(5)) + F(1, 100) < e_hi
assert e_hi**11 < min(primes) and max(primes) < e_lo**13
assert T < e_lo**161 and h * T == 2000

prime_lo = prime_hi = a_lo = a_hi = b_hi = 0
for p, sign in zip(primes, signs):
    s = isqrt(p)
    assert p > 1 and all(p % d != 0 for d in range(2, s + 1))
    b = isqrt(isqrt(p * J**4))
    assert b**4 <= p * J**4 < (b + 1)**4
    x_lo, x_hi = F(J, b + 1), F(J, b)
    for r in range(1, 13):
        lo = hi = F(0)
        for j, weight in enumerate(c):
            for m in (8 + j, 12 + j):
                v = weight * x_lo**(r * m)
                w = weight * x_hi**(r * m)
                lo += min(v, w)
                hi += max(v, w)
        assert 0 < lo <= hi
        v, w = sign * lo / r, sign * hi / r
        prime_lo += floor(Q * min(v, w))
        prime_hi += ceil(Q * max(v, w))
        a_lo += floor(Q * lo * s**r / (26 * r))
        a_hi += ceil(Q * hi * (s + 1)**r / (22 * r))
        b_hi += ceil(Q * hi * (s + 1)**(2 * r) / (22 * r))

A_lo, A_hi, B_hi = F(a_lo, Q), F(a_hi, Q), F(b_hi, Q)
derivative_lo = F(4, 3) * A_lo * factorial(22) / 2000**21
derivative_hi = 11 * A_hi * factorial(22) * 4**21 * factorial(20) / 2000**21
assert F(3, 10**65) < derivative_lo <= derivative_hi < F(3896, 10**36)
count_factor = 22 * (F(16, 5) * (F(161, 21) + F(1, 21**2)) + F(11, 105))
assert count_factor == F(1195546, 2205)
tail = count_factor * derivative_hi
assert tail < F(2113, 10**33)
correction = 16 * h * B_hi + 8 * h * A_hi
assert correction < F(2122, 10**82)
error = correction + tail
endpoints = (floor(-prime_hi - Q * error), ceil(-prime_lo + Q * error))
assert endpoints == (-9070745513978753948782663367803,
                     -9070703273478554604049064264525)
print(prime_lo, prime_hi)
print(*endpoints)
