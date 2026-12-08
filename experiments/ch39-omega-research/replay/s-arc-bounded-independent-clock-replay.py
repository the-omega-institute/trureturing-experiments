"""Certify a bounded two-parameter exact forward schedule by outward rounding."""

from fractions import Fraction
from math import isqrt


SCALE = 10**15


class Interval:
    def __init__(self, lo, hi):
        assert lo <= hi
        self.lo, self.hi = lo, hi

    @staticmethod
    def exact(value):
        if isinstance(value, Interval):
            return value
        lower = Fraction(value) * SCALE
        return Interval(lower.numerator // lower.denominator,
                        -(-lower.numerator // lower.denominator))

    def __add__(self, other):
        other = self.exact(other)
        return Interval(self.lo + other.lo, self.hi + other.hi)

    __radd__ = __add__

    def __neg__(self):
        return Interval(-self.hi, -self.lo)

    def __sub__(self, other):
        return self + -self.exact(other)

    def __rsub__(self, other):
        return self.exact(other) + -self

    def __mul__(self, other):
        other = self.exact(other)
        products = [left * right for left in (self.lo, self.hi) for right in (other.lo, other.hi)]
        return Interval(min(products) // SCALE, -(-max(products) // SCALE))

    __rmul__ = __mul__

    def __truediv__(self, other):
        other = self.exact(other)
        assert other.lo > 0 or other.hi < 0
        reciprocal = Interval(SCALE**2 // other.hi, -(-SCALE**2 // other.lo))
        return self * reciprocal

    def __rtruediv__(self, other):
        return self.exact(other) / self

    def square(self):
        left, right = self.lo**2, self.hi**2
        lower = 0 if self.lo <= 0 <= self.hi else min(left, right)
        return Interval(lower // SCALE, -(-max(left, right) // SCALE))

    def sqrt(self):
        assert self.lo >= 0
        upper = self.hi * SCALE
        return Interval(isqrt(self.lo * SCALE), isqrt(upper - 1) + 1 if upper else 0)

    def abs_bound(self):
        return max(abs(self.lo), abs(self.hi))


iv = Interval.exact
center = (iv("0.2785"), iv("-0.2431"))
radius = iv("0.005").hi
box = tuple(Interval(x.lo-radius, x.hi+radius) for x in center)
inverse = tuple(tuple(map(iv, row)) for row in (("0.2987", "0.2836"), ("2.8810", "-0.6089")))
grid = 8192
assert SCALE % grid == 0


def arctangent_bounds(denominator, terms):
    assert terms % 2 == 0
    subtotal = sum(Fraction((-1)**n, (2*n+1)*denominator**(2*n+1)) for n in range(terms))
    return Interval(iv(subtotal).lo,
                    iv(subtotal + Fraction(1, (2*terms+1)*denominator**(2*terms+1))).hi)


pi = 16 * arctangent_bounds(5, 20) - 4 * arctangent_bounds(239, 8)


def integrands(chart, parameters, sigma):
    x, ds, cosine, C, B, H, C_over_x, C_over_x2 = chart
    W_A, W_B = ds, sigma * ds * cosine
    W = W_A*parameters[0] + W_B*parameters[1]
    w = x*W
    Q = C*w + sigma*B/2
    r = H + 3*Q.square()
    coefficient = 1-C.square()/4
    k = coefficient*W.square() - sigma*C_over_x*W*B/4 + C_over_x2*(1+C).square()*(2-C)/16
    root_r, root_k = r.sqrt(), k.sqrt()
    ell = 3 * Q * C * x / root_r
    phase = x * (1+(coefficient*W-sigma*C_over_x*B/8)/root_k)
    integrals = (ds*root_r, ds*x*(W+root_k))
    derivatives = tuple(ds * row * column for row in (ell, phase) for column in (W_A,W_B))
    readings = (w, x*root_k/root_r, root_r, H+3*w.square(), H+w.square()+2*Q.square())
    return integrals, derivatives, readings


values, jacobian = [iv(0)]*2, [iv(0)]*4
extrema = [Interval(0, 0), Interval(0, 0), Interval(SCALE, SCALE), Interval(0, 0), Interval(0, 0)]
for i in range(grid):
    x = Interval(i*SCALE//grid, (i+1)*SCALE//grid)
    x2, x4 = x.square(), x.square().square()
    C_raw = 2*x2/(1+x4)
    C = Interval(C_raw.lo, min(SCALE,C_raw.hi))
    B = 1-C.square()
    chart = (x, 2/(1+x2), (1-x2)/(1+x2), C, B, (1+C).square()/4, 2*x/(1+x4), 2/(1+x4))
    for sigma in (-1, 1):
        integral, _, _ = integrands(chart,center,sigma)
        _, derivative, reading = integrands(chart,box,sigma)
        values = [total+delta for total,delta in zip(values,integral)]
        jacobian = [total+delta for total,delta in zip(jacobian,derivative)]
        extrema = [Interval(min(old.lo,new.lo),max(old.hi,new.hi)) for old,new in zip(extrema,reading)]
values = (values[0]/grid-pi,values[1]/grid-pi/2)
jacobian = tuple(value/grid for value in jacobian)
displacement = max(sum(a*b for a,b in zip(row,values)).abs_bound() for row in inverse)
contraction = max(
    sum((int(i == j)-sum(inverse[i][k]*jacobian[2*k+j] for k in range(2))).abs_bound() for j in range(2))
    for i in range(2)
)
assert contraction < iv("0.5").lo
assert displacement + contraction*radius//SCALE + 1 < radius
assert extrema[0].abs_bound() < iv("0.36").lo
assert extrema[1].abs_bound() < iv("0.68").lo
assert extrema[2].lo > iv("0.80").hi and extrema[2].hi < iv("1.14").lo
assert extrema[3].hi < iv("1.30").lo and extrema[4].hi < iv("1.30").lo
print("PASS. Unique bounded schedule in the rational coefficient box.")
print("Contraction and centre displacement upper bounds:",
      Fraction(contraction,SCALE),Fraction(displacement,SCALE))
print("S fibre rate below .36, outer fibre rate below .68, and normalized squared speeds below 1.30.")
