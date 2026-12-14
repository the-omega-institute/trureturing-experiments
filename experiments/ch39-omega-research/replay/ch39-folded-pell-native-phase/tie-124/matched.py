"""Outward arithmetic and the matched backward comparison for depth 124.

The integer grid and secant recurrence come from the R542 tail audit.
The enclosures and terminal pullback are the audited R543/R544 routines.
"""

from fractions import Fraction

Q = Fraction
GRID = 10**166
B = Q(137, 10000)
PASSES = 10


def ceil_div(n, d):
    return -((-n) // d)


class Interval:
    def __init__(self, lo, hi=None):
        lo = Fraction(lo) * GRID
        hi = lo if hi is None else Fraction(hi) * GRID
        self.lo = lo.numerator // lo.denominator
        self.hi = ceil_div(hi.numerator, hi.denominator)

    @classmethod
    def bounds(cls, lo, hi):
        result = cls.__new__(cls)
        result.lo, result.hi = lo, hi
        return result

    @classmethod
    def coerce(cls, value):
        return value if isinstance(value, cls) else cls(value)

    def __add__(self, other):
        other = self.coerce(other)
        return self.bounds(self.lo + other.lo, self.hi + other.hi)

    __radd__ = __add__

    def __neg__(self):
        return self.bounds(-self.hi, -self.lo)

    def __sub__(self, other):
        return self + -self.coerce(other)

    def __rsub__(self, other):
        return self.coerce(other) + -self

    def __mul__(self, other):
        other = self.coerce(other)
        products = [x*y for x in (self.lo, self.hi) for y in (other.lo, other.hi)]
        return self.bounds(min(products)//GRID, ceil_div(max(products), GRID))

    __rmul__ = __mul__

    def __truediv__(self, other):
        other = self.coerce(other)
        assert other.lo > 0, (other.lo, other.hi)
        reciprocal = self.bounds(GRID*GRID//other.hi, ceil_div(GRID*GRID, other.lo))
        return self * reciprocal

    def __rtruediv__(self, other):
        return self.coerce(other) / self

    def grid_pair(self, grid):
        return (self.lo*grid//GRID, ceil_div(self.hi*grid, GRID))


def midpoint(a, b):
    return (a+b)*Fraction(1, 2)


class Secant:
    """Two endpoint values and a linear functional of the inlet difference."""

    def __init__(self, a, b, coefficients=(0, 0, 0, 0)):
        self.a, self.b = a, b
        self.coefficients = coefficients

    @classmethod
    def coerce(cls, value):
        return value if isinstance(value, cls) else cls(value, value)

    def __add__(self, other):
        other = self.coerce(other)
        return Secant(self.a+other.a, self.b+other.b,
                      tuple(x+y for x, y in zip(self.coefficients, other.coefficients)))

    __radd__ = __add__

    def __neg__(self):
        return Secant(-self.a, -self.b, tuple(-x for x in self.coefficients))

    def __sub__(self, other):
        return self + -self.coerce(other)

    def __rsub__(self, other):
        return self.coerce(other) + -self

    def __mul__(self, other):
        other = self.coerce(other)
        a, b = midpoint(self.a, self.b), midpoint(other.a, other.b)
        return Secant(self.a*other.a, self.b*other.b,
                      tuple(b*x+a*y for x, y in zip(self.coefficients, other.coefficients)))

    __rmul__ = __mul__

    def __truediv__(self, other):
        other = self.coerce(other)
        first, second = self.a/other.a, self.b/other.b
        numerator = midpoint(first, second)
        denominator = midpoint(other.a, other.b)
        return Secant(first, second,
                      tuple((x-numerator*y)/denominator
                            for x, y in zip(self.coefficients, other.coefficients)))

    def __rtruediv__(self, other):
        return self.coerce(other) / self


def step(state, row, c, e):
    ratio, ss, t, h = state
    if row == '3':
        a, d, j, g = 1, c, t, h
        sign, ratio_multiplier = 1, c
    else:
        sign = 1 if row == '1' else -1
        signed = 1+sign*e*h
        normalized = 1+e*t
        a, d = (1-e)/normalized, signed/normalized
        j, g = (e+t)/normalized, (e+sign*h)/signed
        ratio_multiplier = signed/(1-e)
    ratio_sq = ratio*ratio
    scale = (1-ss)/(1+ratio_sq)
    y = scale*ratio_sq*d*d
    z = scale*a*a+y
    radial = (1-z)/(1+z)
    return (ratio*ratio_multiplier, radial*radial, (j*j+g*g*y)/(1+z), sign*j*g)


def trace(word, inlet, c, e):
    path = [(inlet, Interval(0), Interval(0), Interval(0))]
    for row in word:
        path.append(step(path[-1], row, c, e))
    return path


def matrix(row, a, b, c, e):
    variables = [Secant(x, y, tuple(int(i == j) for i in range(4)))
                 for j, (x, y) in enumerate(zip(a, b))]
    return tuple(v.coefficients for v in
                 step(variables, row, Secant.coerce(c), Secant.coerce(e)))


def dot(u, v):
    return sum(a*b for a, b in zip(u, v))


def balance(ratio):
    return 4*(1+ratio)*(1+ratio)/(1+ratio*ratio)


def score(state):
    r, ss, t, _ = state
    return balance(r)*(1-ss)/((1+t)*(1+t))


def trailing_word(a, b):
    count = 0
    for x, y in zip(reversed(a), reversed(b)):
        if x != y:
            break
        count += 1
    assert count
    return a[-count:]


def weighted(word):
    n = word.count('3')
    return 5*Fraction(5, 8)**(len(word)-n)*Fraction(17, 40)**n


def intersect(x, y):
    lo, hi = max(x.lo, y.lo), min(x.hi, y.hi)
    assert lo <= hi
    return type(x).bounds(lo, hi)


class Enclosure:
    def __init__(self, eta, limits, cut):
        self.I = Interval
        self.grid = GRID
        a, b = eta
        self.c = self.I(1-b, 1-a)
        e_lo, e_hi = a/(2-a), b/(2-b)
        min_factor = min(1-b, (1-e_hi)/(1+e_hi*B))
        assert Q(15, 16)*min_factor**2 > Q(3, 5)
        assert (1+e_hi*B)**2 < Q(5, 3)
        assert ((e_hi+B)/(1+e_hi*B))**2 < B
        self.e = self.I(e_lo, e_hi)
        self.box = self.I(0, Q(1, 16)), self.I(0, B), self.I(-B, B)
        self.side_gain = self.I((1-e_hi*B)/(1-e_lo), (1+e_hi*B)/(1-e_hi))
        self.window = self.I(*limits)
        self.cut = self.I(*cut)

    def square(self, x):
        product = x*x
        return self.I.bounds(max(0, product.lo), product.hi)

    def convex_mix(self, x, y, p):
        """Enclose (1-p)x+py by monotonicity in x,y and endpoint tests in p."""
        grid = self.grid
        assert 0 <= p.lo <= p.hi <= grid
        lower = min(p.lo*(y.lo-x.lo), p.hi*(y.lo-x.lo))
        upper = max(p.lo*(y.hi-x.hi), p.hi*(y.hi-x.hi))
        return self.I.bounds(x.lo+lower//grid, x.hi+ceil_div(upper, grid))

    def step(self, state, row):
        r, ss, t, h = state
        p = 1-1/(1+self.square(r))
        if row == "3":
            a, d, j, g = self.I(1), self.c, t, h
            next_h = j*g
            gain = self.c
        else:
            sign = 1 if row == "1" else -1
            normalized = 1+self.e*t
            signed = 1+sign*self.e*h
            a, d = (1-self.e)/normalized, signed/normalized
            j, g = (self.e+t)/normalized, (self.e+sign*h)/signed
            next_h = sign*j*g
            gain = signed/(1-self.e)
        a_sq, d_sq = self.square(a), self.square(d)
        y = (1-ss)*p*d_sq
        z = (1-ss)*self.convex_mix(a_sq, d_sq, p)
        next_ss = self.square(2/(1+z)-1)
        next_t = (self.square(j)+self.square(g)*y)/(1+z)
        next_u = tuple(intersect(x, y) for x, y in zip((next_ss, next_t, next_h), self.box))
        return r*gain, *next_u

    def candidate_trace(self, context, suffix):
        # Use the archived ratio cut at row 50 to bound the ratio before context.
        start = self.cut
        for row in context:
            start /= self.c if row == "3" else self.side_gain
        state = (start, *self.box)
        for row in context:
            state = self.step(state, row)
        path = [(intersect(state[0], self.cut), *state[1:])]
        for row in suffix:
            path.append(self.step(path[-1], row))

        for _ in range(PASSES):
            path[-1] = (intersect(path[-1][0], self.window), *path[-1][1:])
            for i in reversed(range(len(suffix))):
                r, ss, t, h = path[i]
                row = suffix[i]
                if row == "3":
                    gain = self.c
                else:
                    sign = 1 if row == "1" else -1
                    gain = (1+sign*self.e*h)/(1-self.e)
                path[i] = (intersect(r, path[i+1][0]/gain), ss, t, h)
            for i, row in enumerate(suffix):
                image = self.step(path[i], row)
                path[i+1] = tuple(intersect(x, y) for x, y in zip(path[i+1], image))
        return path


def backward_contrast(shared, guide, candidate, enc):
    """Remove the ratio coordinate from the terminal boundary toward the inlet."""
    I = enc.I
    left_ss, left_t = guide[-1][1:3]
    right_t = candidate[-1][2]
    left_norm, right_norm = (1+left_t)*(1+left_t), (1+right_t)*(1+right_t)
    score = (-1/right_norm, -(1-left_ss)*(2+left_t+right_t)/(left_norm*right_norm), I(0))
    ratio = (I(0),)*3
    lower = enc.grid
    rows = list(zip(shared, guide[:-1], candidate[:-1], strict=True))
    for row, left, right in reversed(rows):
        ratio_row, *other_rows = matrix(row, left, right, enc.c, enc.e)
        m, a = ratio_row[0], ratio_row[1:]
        b = tuple(entries[0] for entries in other_rows)
        columns = tuple(zip(*(entries[1:] for entries in other_rows), strict=True))
        denominator = m-dot(ratio, b)
        assert denominator.lo > 0
        lower = min(lower, denominator.lo)
        ratio = tuple((dot(ratio, col)-term)/denominator for col, term in zip(columns, a, strict=True))
        score = tuple(dot(score, col) + dot(score, b)*slope
                      for col, slope in zip(columns, ratio, strict=True))
    delta = tuple(y-x for x, y in zip(guide[0][1:], candidate[0][1:], strict=True))
    return balance(enc.window)*dot(score, delta), lower
