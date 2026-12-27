"""Exact helpers shared by the check programs of this directory.

Standard library only. An interval is a pair (low, high) of Fractions that
encloses the real number it stands for.
"""
from fractions import Fraction as F
from math import isqrt
import sys

_count = 0
_failed = 0


def check(label, got, expected=True):
    """Compare two exact values and print one line."""
    global _count, _failed
    _count += 1
    good = got == expected
    _failed += not good
    shown = "" if expected is True and good else f": {got!r}"
    print(("ok    " if good else "FAIL  ") + label + shown)
    if not good:
        print("      expected", repr(expected))


def finish():
    if _failed:
        print(f"FAIL {_failed} of {_count} checks")
        sys.exit(1)
    print(f"PASS {_count} checks")


# ---- intervals ----

def iv(x):
    return x if isinstance(x, tuple) else (F(x), F(x))


def add(x, y):
    x, y = iv(x), iv(y)
    return x[0] + y[0], x[1] + y[1]


def neg(x):
    x = iv(x)
    return -x[1], -x[0]


def sub(x, y):
    return add(x, neg(y))


def mul(x, y):
    x, y = iv(x), iv(y)
    v = [a * b for a in x for b in y]
    return min(v), max(v)


def inv(x):
    x = iv(x)
    if x[0] <= 0 <= x[1]:
        raise ZeroDivisionError("interval contains zero")
    return 1 / x[1], 1 / x[0]


def div(x, y):
    return mul(x, inv(y))


def shrink(x, bits=200):
    """Round outward to a common binary denominator."""
    x = iv(x)
    s = 1 << bits
    return F((x[0] * s).__floor__(), s), F(-((-x[1] * s).__floor__()), s)


def _log_small(y):
    # log y = 2 artanh z with z = (y-1)/(y+1); positive series, geometric tail
    z = (y - 1) / (y + 1)
    low = 2 * sum(z ** (2 * j + 1) / (2 * j + 1) for j in range(40))
    return low, low + 2 * z ** 81 / (81 * (1 - z * z))


def log(y):
    """Enclosure of log y for a positive rational y."""
    y = F(y)
    if y < 1:
        return neg(log(1 / y))
    k = 0
    while y > 2:
        y /= 2
        k += 1
    return shrink(add(_log_small(y), mul(k, _log_small(F(2)))))


def atan(y):
    """Enclosure of arctan y for a rational y (half-angle reduction, then the alternating series)."""
    y = F(y)
    if y < 0:
        return neg(atan(-y))
    if y > 1:
        return sub(div(pi(), 2), atan(1 / y))
    if y > F(1, 2):
        # arctan y = arctan(1/2) + arctan((y - 1/2)/(1 + y/2))
        return add(atan(F(1, 2)), atan((y - F(1, 2)) / (1 + y / 2)))
    n = 100
    low = sum((-1) ** j * y ** (2 * j + 1) / (2 * j + 1) for j in range(n))
    return shrink((low, low + y ** (2 * n + 1) / (2 * n + 1)))


_pi = None


def pi():
    """Machin's formula."""
    global _pi
    if _pi is None:
        _pi = shrink(sub(mul(16, atan(F(1, 5))), mul(4, atan(F(1, 239)))))
    return _pi


def sqrt(y, bits=200):
    """Enclosure of the square root of a non-negative rational or interval."""
    y = iv(y)
    s = 1 << bits
    low = isqrt((y[0] * s * s).__floor__())
    high = isqrt((y[1] * s * s).__floor__()) + 1
    return F(low, s), F(high, s)


def _cos_sin_point(x):
    # 0 <= |x| <= 8: Taylor sums, remainder below |x|^m/m!
    c, s, term = F(0), F(0), F(1)
    m = 0
    while m < 80:
        if m % 2 == 0:
            c += (-1) ** (m // 2) * term
        else:
            s += (-1) ** (m // 2) * term
        m += 1
        term = term * x / m
    e = abs(term) * 2
    return (c - e, c + e), (s - e, s + e)


def cos_sin(x):
    """Enclosures of cos and sin over a short interval (both are 1-Lipschitz)."""
    x = iv(x)
    mid = F(((x[0] + x[1]) / 2 * (1 << 200)).__floor__(), 1 << 200)
    rad = max(abs(x[1] - mid), abs(x[0] - mid))
    c, s = _cos_sin_point(mid)
    return (shrink((max(F(-1), c[0] - rad), min(F(1), c[1] + rad))),
            shrink((max(F(-1), s[0] - rad), min(F(1), s[1] + rad))))


# ---- the slope a = 4 - sqrt(15) and the strip words ----

def floor_a(n):
    """floor(n(4 - sqrt 15)) for an integer n."""
    if n > 0:
        return 4 * n - isqrt(15 * n * n) - 1
    return -floor_a(-n) - 1 if n < 0 else 0


def a_interval(bits=200):
    return sub(4, sqrt(F(15), bits))


# The nine ordered child words of the section (vacant third slot of Gamma left out).
CHILDREN = {
    "Gamma": "Pi Delta Theta Sigma Xi Phi Gamma".split(),
    "Delta": "Xi Delta Xi Phi Sigma Pi Phi Gamma".split(),
    "Theta": "Psi Delta Pi Phi Sigma Pi Phi Gamma".split(),
    "Lambda": "Psi Delta Xi Phi Sigma Pi Phi Gamma".split(),
    "Xi": "Psi Delta Pi Phi Sigma Psi Phi Gamma".split(),
    "Pi": "Psi Delta Xi Phi Sigma Psi Phi Gamma".split(),
    "Sigma": "Xi Delta Xi Phi Sigma Pi Lambda Gamma".split(),
    "Phi": "Psi Delta Psi Phi Sigma Pi Phi Gamma".split(),
    "Psi": "Psi Delta Psi Phi Sigma Psi Phi Gamma".split(),
}


def inflate(word):
    return tuple(c for parent in word for c in CHILDREN[parent])


def binary_word(levels, seed="0"):
    """Iterates of 0 -> 00000001, 1 -> 0000001 (0 is S, 1 is M)."""
    for _ in range(levels):
        seed = "".join("0000001" if c == "1" else "00000001" for c in seed)
    return seed
