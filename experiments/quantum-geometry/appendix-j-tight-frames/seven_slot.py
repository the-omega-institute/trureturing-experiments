"""Shared data and exact arithmetic for the programs in this directory.

The seven-slot example of Appendix J.3.2 fixes four anchor columns of squared
length 7884 in the metric diag(1, 7, 7). Everything here is exact: integers and
fractions.Fraction from the Python standard library.
"""
import sys
from fractions import Fraction as F
from math import gcd

# The four anchor columns, one per column of the 3 x 4 matrix.
V = [[4, 24, 25, 88], [32, -12, 14, 2], [10, 30, 29, -4]]
QDIAG = (1, 7, 7)
NORM = 7884
# The four spectral ratios r of the four-cycle problem (retention 97/195).
SCALES = [F(1), F(772, 675), F(4, 3), F(773, 507)]


def anchor(i):
    """Anchor i (1-based) as an integer column."""
    return [V[k][i - 1] for k in range(3)]


def qdot(u, v):
    return sum(QDIAG[k] * u[k] * v[k] for k in range(3))


def gram():
    """4 x 4 Gram matrix of the unit anchors, indices 1..4 stored at 0..3."""
    return [[F(qdot(anchor(i), anchor(j)), NORM) for j in range(1, 5)] for i in range(1, 5)]


class Checker:
    """Counts checks, prints one line per check, ends with PASS or exits 1."""

    def __init__(self):
        self.n = 0
        self.fail = 0

    def __call__(self, label, ok):
        self.n += 1
        if ok:
            print("ok   " + label)
        else:
            self.fail += 1
            print("FAIL " + label)

    def eq(self, label, got, expected):
        self.n += 1
        if got == expected:
            print("ok   %s: %r" % (label, got))
        else:
            self.fail += 1
            print("FAIL %s: got %r, expected %r" % (label, got, expected))

    def finish(self):
        if self.fail:
            print("FAIL %d of %d checks" % (self.fail, self.n))
            sys.exit(1)
        print("PASS %d checks" % self.n)


def vp(x, p):
    """p-adic valuation of a nonzero rational."""
    x = F(x)
    if x == 0:
        raise ValueError("valuation of zero")
    v, n, d = 0, x.numerator, x.denominator
    while n % p == 0:
        n //= p
        v += 1
    while d % p == 0:
        d //= p
        v -= 1
    return v


def _rho(n):
    """A nontrivial factor of the odd composite n (Pollard-Brent)."""
    from math import gcd as _g
    for c in range(1, 200):
        y, r, q, g, x, ys = 2, 1, 1, 1, 2, 2
        f = lambda t: (t * t + c) % n
        while g == 1:
            x = y
            for _ in range(r):
                y = f(y)
            k = 0
            while k < r and g == 1:
                ys = y
                for _ in range(min(128, r - k)):
                    y = f(y)
                    q = q * abs(x - y) % n
                g = _g(q, n)
                k += 128
            r *= 2
        if g == n:
            g = 1
            while g == 1:
                ys = f(ys)
                g = _g(abs(x - ys), n)
        if g != n:
            return g
    raise ArithmeticError("no factor found")


def factor(n):
    """Prime factorization {p: k} of a nonzero integer (trial division, then
    Pollard-Brent; prime factors above 10^6 are certified by is_prime)."""
    n, out, p = abs(n), {}, 2
    while p < 10 ** 6 and p * p <= n:
        while n % p == 0:
            out[p] = out.get(p, 0) + 1
            n //= p
        p += 1 if p == 2 else 2
    stack = [n] if n > 1 else []
    while stack:
        m = stack.pop()
        if m < 10 ** 12 or is_prime(m):
            if m < 10 ** 12 and not is_prime(m):
                # m < 10^12 has no factor below 10^6 left, so it is prime
                raise ArithmeticError("unexpected composite")
            out[m] = out.get(m, 0) + 1
        else:
            d = _rho(m)
            stack += [d, m // d]
    return out


def is_prime(n):
    """Deterministic Miller-Rabin for n < 3.3e24, plus extra bases (a strong
    probable-prime test beyond that; the programs say where they rely on it)."""
    if n < 2:
        return False
    small = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71]
    for p in small:
        if n % p == 0:
            return n == p
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in small:
        x = pow(a, d, n)
        if x in (1, n - 1):
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def squarefree(x):
    """Signed squarefree integer in the square class of the nonzero rational x."""
    x = F(x)
    r = 1
    for p, k in factor(x.numerator * x.denominator).items():
        if k % 2:
            r *= p
    return r if x > 0 else -r


def legendre(a, p):
    a %= p
    if a == 0:
        return 0
    return 1 if pow(a, (p - 1) // 2, p) == 1 else -1


def mod(x, m):
    """Image of a p-integral rational in Z/m."""
    x = F(x)
    return x.numerator * pow(x.denominator, -1, m) % m


def hilbert(a, b, p):
    """Hilbert symbol (a, b)_p of nonzero rationals; p = -1 means the real place."""
    a, b = F(a), F(b)
    if p == -1:
        return -1 if (a < 0 and b < 0) else 1
    # reduce to integers, then to p-adic unit times power of p
    a = a.numerator * a.denominator
    b = b.numerator * b.denominator
    alpha, u = 0, a
    while u % p == 0:
        u //= p
        alpha += 1
    beta, v = 0, b
    while v % p == 0:
        v //= p
        beta += 1
    if p != 2:
        s = (-1) ** (alpha * beta * ((p - 1) // 2))
        return s * legendre(u, p) ** beta * legendre(v, p) ** alpha
    eps = lambda t: ((t - 1) // 2) % 2
    om = lambda t: ((t * t - 1) // 8) % 2
    u, v = u % 8, v % 8
    e = eps(u) * eps(v) + alpha * om(v) + beta * om(u)
    return -1 if e % 2 else 1


def det(m):
    """Determinant of a square matrix of Fractions or integers (fraction-free)."""
    n = len(m)
    a = [[F(x) for x in row] for row in m]
    d = F(1)
    for c in range(n):
        piv = next((r for r in range(c, n) if a[r][c] != 0), None)
        if piv is None:
            return F(0)
        if piv != c:
            a[c], a[piv] = a[piv], a[c]
            d = -d
        d *= a[c][c]
        for r in range(c + 1, n):
            f = a[r][c] / a[c][c]
            if f:
                for k in range(c, n):
                    a[r][k] -= f * a[c][k]
    return d


def matmul(a, b):
    return [[sum(a[i][k] * b[k][j] for k in range(len(b))) for j in range(len(b[0]))] for i in range(len(a))]


def inverse_mod(m, p):
    """Inverse of a square matrix over F_p; ValueError if singular."""
    n = len(m)
    a = [[x % p for x in row] + [int(i == j) for j in range(n)] for i, row in enumerate(m)]
    for c in range(n):
        piv = next((i for i in range(c, n) if a[i][c]), None)
        if piv is None:
            raise ValueError("singular")
        a[c], a[piv] = a[piv], a[c]
        inv = pow(a[c][c], -1, p)
        a[c] = [x * inv % p for x in a[c]]
        for i in range(n):
            if i != c and a[i][c]:
                f = a[i][c]
                a[i] = [(x - f * y) % p for x, y in zip(a[i], a[c])]
    return [row[n:] for row in a]
