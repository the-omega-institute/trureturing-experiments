"""Outward Pell guide arithmetic extracted from the R517/R520 exact verifier."""
from dataclasses import dataclass
from fractions import Fraction as F
from functools import lru_cache

GRID = 10**60


def ceil_div(numerator, denominator):
    return -((-numerator) // denominator)


@dataclass(frozen=True, slots=True)
class Box:
    """Endpoints are grid numerators. The constructor accepts raw integers."""
    lo: int
    hi: int

    @staticmethod
    def make(lo, hi=None):
        lo, hi = F(lo), F(lo if hi is None else hi)
        assert lo <= hi
        return Box(lo.numerator * GRID // lo.denominator,
                   ceil_div(hi.numerator * GRID, hi.denominator))

    @staticmethod
    def wrap(value):
        return value if isinstance(value, Box) else Box.make(value)

    def __add__(self, other):
        b = Box.wrap(other)
        return Box(self.lo + b.lo, self.hi + b.hi)

    __radd__ = __add__

    def __neg__(self):
        return Box(-self.hi, -self.lo)

    def __sub__(self, other):
        return self + -Box.wrap(other)

    def __rsub__(self, other):
        return Box.wrap(other) + -self

    def __mul__(self, other):
        b = Box.wrap(other)
        products = (self.lo * b.lo, self.lo * b.hi, self.hi * b.lo, self.hi * b.hi)
        return Box(min(products) // GRID, ceil_div(max(products), GRID))

    __rmul__ = __mul__

    def __truediv__(self, other):
        b = Box.wrap(other)
        assert b.lo > 0
        # For each numerator endpoint, use the denominator that extremizes it.
        low_den = b.hi if self.lo >= 0 else b.lo
        high_den = b.lo if self.hi >= 0 else b.hi
        return Box(self.lo * GRID // low_den, ceil_div(self.hi * GRID, high_den))

    def sq(self):
        end_squares = self.lo**2, self.hi**2
        low = 0 if self.lo <= 0 <= self.hi else min(end_squares)
        return Box(low // GRID, ceil_div(max(end_squares), GRID))

    def probability(self):
        assert self.lo >= 0
        return Box(self.lo * GRID // (GRID + self.lo),
                   ceil_div(self.hi * GRID, GRID + self.hi))

    def midpoint(self):
        middle = (self.lo + self.hi) // 2
        return Box(middle, middle)

ZERO, ONE = Box(0, 0), Box(GRID, GRID)

def configure_grid(grid):
    """Set precision before loading a replay that constructs interval constants."""
    global GRID, ONE
    GRID = grid
    ONE = Box.make(1)



@dataclass(frozen=True, slots=True)
class Jet:
    value: Box
    dx: Box = ZERO
    dc: Box = ZERO

    @staticmethod
    def wrap(value):
        return value if isinstance(value, Jet) else Jet(Box.wrap(value))

    def __add__(self, other):
        b = Jet.wrap(other)
        return Jet(self.value + b.value, self.dx + b.dx, self.dc + b.dc)

    __radd__ = __add__

    def __neg__(self):
        return Jet(-self.value, -self.dx, -self.dc)

    def __sub__(self, other):
        return self + -Jet.wrap(other)

    def __rsub__(self, other):
        return Jet.wrap(other) + -self

    def __mul__(self, other):
        b = Jet.wrap(other)
        return Jet(self.value * b.value, self.dx * b.value + self.value * b.dx,
                   self.dc * b.value + self.value * b.dc)

    __rmul__ = __mul__

    def __truediv__(self, other):
        b = Jet.wrap(other)
        inverse = ONE / b.value
        value = self.value / b.value
        return Jet(value, (self.dx - value * b.dx) * inverse,
                   (self.dc - value * b.dc) * inverse)

    def sq(self):
        factor = 2 * self.value
        return Jet(self.value.sq(), factor * self.dx, factor * self.dc)

    def probability(self):
        factor = ONE / (1 + self.value).sq()
        return Jet(self.value.probability(), factor * self.dx, factor * self.dc)


def audit_grid():
    points = [-F(10, 3), -F(1, 7), F(0), F(1, 9), F(5, 2)]

    def contains(box, *values):
        assert box.lo <= box.hi
        assert all(F(box.lo, GRID) <= value <= F(box.hi, GRID) for value in values)

    for lo in points:
        for hi in (p for p in points if p >= lo):
            a = Box.make(lo, hi)
            assert 0 <= lo - F(a.lo, GRID) < F(1, GRID)
            assert 0 <= F(a.hi, GRID) - hi < F(1, GRID)
            contains(a.sq(), lo**2, hi**2, (0 if lo <= 0 <= hi else lo**2))
            if lo >= 0:
                contains(a.probability(), lo / (1 + lo), hi / (1 + hi))
            for left in points:
                for right in (p for p in points if p >= left):
                    b = Box.make(left, right)
                    contains(a + b, lo + left, hi + right)
                    contains(a - b, lo - right, hi - left)
                    contains(a * b, *(p * q for p in (lo, hi) for q in (left, right)))
                    if left > 0:
                        contains(a / b, *(p / q for p in (lo, hi) for q in (left, right)))


@lru_cache(maxsize=16)
def parameters(word, c):
    e = (1 - c) / (1 + c)
    factor = type(c).wrap(1)
    reversed_factors = []
    for row in reversed(word):
        factor = factor * c if row == "3" else factor / (1 - e)
        reversed_factors.append(factor)
    return e, reversed_factors[::-1]


def terminal(word, x, c):
    e, factors = parameters(word, c)
    s = t = h = type(c).wrap(0)
    for row, factor in zip(word, factors, strict=True):
        ratio = x / factor
        p = ratio.sq().probability()
        if row == "3":
            d, j, g = c, t, h
            next_h = t * h
            a_squared = 1
        else:
            sign = 1 if row == "1" else -1
            perturbation = 1 + sign * e * h
            denominator = 1 + e * t
            a = (1 - e) / denominator
            d = perturbation / denominator
            j = (e + t) / denominator
            g = (e + sign * h) / perturbation
            next_h = sign * j * g
            a_squared = a.sq()
            x = x * perturbation
        mass = 1 - s.sq()
        d_squared = d.sq()
        y = mass * p * d_squared
        z = mass * (a_squared + p * (d_squared - a_squared))
        s, t, h = (1 - z) / (1 + z), (j.sq() + g.sq() * y) / (1 + z), next_h
    return x, s, t, h
