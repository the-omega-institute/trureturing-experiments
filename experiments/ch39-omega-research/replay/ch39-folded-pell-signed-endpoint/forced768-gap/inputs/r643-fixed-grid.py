"""Outward rational intervals on the decimal grid used by the suffix audit."""

from fractions import Fraction
from typing import NamedTuple

GRID = 10**110
GRID_SQUARED = GRID**2


def ceil_div(numerator, denominator):
    return -(-numerator // denominator)


class Interval(NamedTuple):
    lo: int
    hi: int

    @classmethod
    def enclose(cls, lo, hi):
        assert lo <= hi
        return cls(lo.numerator * GRID // lo.denominator,
                   ceil_div(hi.numerator * GRID, hi.denominator))

    @property
    def ends(self):
        return Fraction(self.lo, GRID), Fraction(self.hi, GRID)

    def __add__(self, other):
        return Interval(self.lo + other.lo, self.hi + other.hi)

    def __neg__(self):
        return Interval(-self.hi, -self.lo)

    def __sub__(self, other):
        return self + (-other)

    def __mul__(self, other):
        products = (self.lo * other.lo, self.lo * other.hi,
                    self.hi * other.lo, self.hi * other.hi)
        return Interval(min(products) // GRID, ceil_div(max(products), GRID))

    def __truediv__(self, other):
        assert other.lo > 0
        lo, hi = self.lo * GRID, self.hi * GRID
        return Interval(min(lo // other.lo, lo // other.hi),
                        max(ceil_div(hi, other.lo), ceil_div(hi, other.hi)))

    def square(self):
        lo, hi = self.lo**2, self.hi**2
        return Interval(0 if self.lo <= 0 <= self.hi else min(lo, hi) // GRID,
                        ceil_div(max(lo, hi), GRID))

    def meet(self, other):
        lo, hi = max(self.lo, other.lo), min(self.hi, other.hi)
        assert lo <= hi
        return Interval(lo, hi)


ONE = Interval(GRID, GRID)
TWO = Interval(2 * GRID, 2 * GRID)
B = GRID * 137 // 10000
PHYSICAL = (Interval(0, GRID // 16), Interval(0, B), Interval(-B, B))


def blend(first, second, weight):
    low = min(first.lo * (GRID - w) + second.lo * w for w in weight)
    high = max(first.hi * (GRID - w) + second.hi * w for w in weight)
    return Interval(low // GRID, ceil_div(high, GRID))


def advance(chart, row, c, e):
    ratio, residual, t, h = chart
    assert ratio.lo > 0 and 0 < e.lo <= e.hi < GRID and 0 <= t.lo <= t.hi < GRID
    low, high = ratio.lo**2, ratio.hi**2
    weight = Interval(low * GRID // (GRID_SQUARED + low),
                      ceil_div(high * GRID, GRID_SQUARED + high))
    if row == "3":
        attenuation, mixing, j, g, gain = ONE, c, t, h, c
    else:
        assert row in "12"
        signed = h if row == "1" else -h
        assert -GRID < signed.lo <= signed.hi < GRID
        el, eh = e
        tl, th = t
        sl, sh = signed
        attenuation = Interval((GRID - eh) * GRID_SQUARED // (GRID_SQUARED + eh * th),
                               ceil_div((GRID - el) * GRID_SQUARED, GRID_SQUARED + el * tl))
        mixing = Interval(
            min((GRID_SQUARED + eta * sl) * GRID // (GRID_SQUARED + eta * th) for eta in e),
            max(ceil_div((GRID_SQUARED + eta * sh) * GRID, GRID_SQUARED + eta * tl) for eta in e),
        )
        j = Interval((el + tl) * GRID_SQUARED // (GRID_SQUARED + el * tl),
                     ceil_div((eh + th) * GRID_SQUARED, GRID_SQUARED + eh * th))
        g = Interval((el + sl) * GRID_SQUARED // (GRID_SQUARED + el * sl),
                     ceil_div((eh + sh) * GRID_SQUARED, GRID_SQUARED + eh * sh))
        gain = Interval((GRID_SQUARED + el * sl) // (GRID - el),
                        ceil_div(GRID_SQUARED + eh * sh, GRID - eh))
    mixing_squared = mixing.square()
    z = (ONE - residual) * blend(attenuation.square(), mixing_squared, weight)
    y = (ONE - residual) * weight * mixing_squared
    denominator = ONE + z
    next_h = j * g
    shape = ((TWO / denominator - ONE).square(),
             (j.square() + g.square() * y) / denominator,
             -next_h if row == "2" else next_h)
    return ratio * gain, *(span.meet(bound) for span, bound in zip(shape, PHYSICAL, strict=True))
