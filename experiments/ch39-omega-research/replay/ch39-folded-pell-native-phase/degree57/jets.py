"""Exact stationary series in the gauge p=1, with the pure circle parametrized rationally."""

from fractions import Fraction as Q
from math import gcd


def convolve(a, b):
    """Use centered digits wide enough for every signed convolution coefficient."""
    size = len(a)
    assert len(b) == size
    a_max, b_max = max(map(abs, a)), max(map(abs, b))
    if not a_max or not b_max:
        return (0,) * size
    width = (2 * size * a_max * b_max).bit_length()
    base = 1 << width

    def pack(coefficients):
        number = 0
        for coefficient in reversed(coefficients):
            number = (number << width) + coefficient
        return number

    product = pack(a) * pack(b)
    midpoint = base // 2
    mask = base - 1
    digits = []
    for _ in range(size):
        # The base is a power of two, so masking and shifting recover the
        # same centered residue and floor quotient as divmod.
        product += midpoint
        digits.append((product & mask) - midpoint)
        product >>= width
    return tuple(digits)


class Series:
    def __init__(self, coefficients, shift=0):
        factor = gcd(1 << shift, *coefficients)
        self.coefficients = tuple(c // factor for c in coefficients)
        self.shift = shift - (factor.bit_length() - 1)

    @classmethod
    def constant(cls, value, size):
        value = Q(value)
        shift = value.denominator.bit_length() - 1
        assert value.denominator == 1 << shift
        return cls((value.numerator,) + (0,) * (size - 1), shift)

    @property
    def size(self):
        return len(self.coefficients)

    def values(self):
        return tuple(Q(coefficient, 1 << self.shift) for coefficient in self.coefficients)

    def resize(self, size):
        return Series(self.coefficients[:size] + (0,) * max(0, size - self.size), self.shift)

    def __neg__(self):
        return Series(tuple(-value for value in self.coefficients), self.shift)

    def __add__(self, other):
        if not isinstance(other, Series):
            other = Series.constant(other, self.size)
        shift = max(self.shift, other.shift)
        return Series(tuple((a << (shift - self.shift)) + (b << (shift - other.shift))
                            for a, b in zip(self.coefficients, other.coefficients, strict=True)), shift)

    __radd__ = __add__

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return -self + other

    def __mul__(self, other):
        if not isinstance(other, Series):
            other = Q(other)
            shift = other.denominator.bit_length() - 1
            assert other.denominator == 1 << shift
            return Series(tuple(other.numerator * c for c in self.coefficients), self.shift + shift)
        return Series(convolve(self.coefficients, other.coefficients), self.shift + other.shift)

    __rmul__ = __mul__

    def reciprocal(self):
        # Use the coefficient identity fg=1 at each successive degree.
        constant = self.coefficients[0]
        assert constant
        inverse_base = Q(1 << self.shift, constant)
        base_shift = inverse_base.denominator.bit_length() - 1
        assert inverse_base.denominator == 1 << base_shift
        if self.size == 1 or not any(self.coefficients[1:]):
            return Series.constant(inverse_base, self.size)
        # Rescale the series variable by a power of two so f/f(0) has
        # integer coefficients. Its reciprocal then has integer coefficients too.
        exponent = abs(constant).bit_length() - 1
        assert abs(constant) == 1 << exponent
        step = 0
        for i, coefficient in enumerate(self.coefficients[1:], start=1):
            if coefficient:
                valuation = (coefficient & -coefficient).bit_length() - 1
                step = max(step, (exponent - valuation + i - 1) // i)
        scaled = [coefficient * (1 << max(0, i * step - exponent))
                  // ((1 << max(0, exponent - i * step)) * (1 if constant > 0 else -1))
                  for i, coefficient in enumerate(self.coefficients)]
        assert scaled[0] == 1
        values = [1]
        for degree in range(1, self.size):
            values.append(-sum(a * b for a, b in zip(scaled[1:degree + 1], reversed(values))))
        return Series(tuple((value * inverse_base.numerator) << ((self.size - 1 - i) * step)
                            for i, value in enumerate(values)),
                      base_shift + (self.size - 1) * step)

    def __truediv__(self, other):
        return self * (other.reciprocal() if isinstance(other, Series) else 1 / Q(other))

    def log(self):
        assert self.coefficients[0] == 1 << self.shift
        deriv = Series(tuple(i * c for i, c in enumerate(self.coefficients) if i) + (0,), self.shift)
        ratios = (deriv * self.reciprocal()).values()
        return (Q(0),) + tuple(ratios[i - 1] / i for i in range(1, self.size))


class InletJet:
    """Value and coefficients of the first two powers of an inlet perturbation."""
    def __init__(self, value, linear, quadratic):
        self.value, self.linear, self.quadratic = value, linear, quadratic

    def __neg__(self):
        return self * -1

    def __add__(self, other):
        if isinstance(other, InletJet):
            return InletJet(self.value + other.value, self.linear + other.linear,
                            self.quadratic + other.quadratic)
        return InletJet(self.value + other, self.linear, self.quadratic)

    __radd__ = __add__

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return -self + other

    def __mul__(self, other):
        if isinstance(other, InletJet):
            return InletJet(self.value * other.value,
                            self.linear * other.value + self.value * other.linear,
                            self.quadratic * other.value + self.linear * other.linear
                            + self.value * other.quadratic)
        return InletJet(self.value * other, self.linear * other, self.quadratic * other)

    __rmul__ = __mul__

    def square(self):
        return InletJet(self.value * self.value, 2 * (self.value * self.linear),
                        2 * (self.value * self.quadratic) + self.linear * self.linear)

    def reciprocal(self):
        inverse = self.value.reciprocal()
        linear = -(self.linear * inverse) * inverse
        quadratic = -(self.quadratic * inverse + self.linear * linear) * inverse
        return InletJet(inverse, linear, quadratic)

    def __truediv__(self, other):
        return self * (other.reciprocal() if isinstance(other, InletJet) else 1 / Q(other))


def square(value):
    return value.square() if isinstance(value, InletJet) else value * value


def walk(rows, inlet, masses=(0, 0, 0)):
    value = inlet.value if isinstance(inlet, InletJet) else inlet
    eta = Series((0, 1) + (0,) * (value.size - 2)) if value.size > 1 else Series((0,))
    zero = Series.constant(0, value.size)
    if isinstance(inlet, InletJet):
        # Lift eta and zero so every product has the same coefficient type.
        eta, zero = (InletJet(series, zero, zero) for series in (eta, zero))
    b, q, t = (square(eta) * mass for mass in masses)
    gauge = (1 - q).reciprocal()
    circle = square(inlet)
    cosine, sine = (1 - circle) / (1 + circle), 2 * inlet / (1 + circle)
    pure_radius = 1 - 2 * b * gauge
    u, v = (cosine - sine) * pure_radius, (cosine + sine) * pure_radius
    q, t = q * gauge, t * gauge
    p = zero + 1
    for row in rows:
        if row == "2":
            sp, sq, su, sv, st = p, q, u, v * (1 - eta), t * (1 - eta)
        else:
            parity = 1 if row == "0" else -1
            shift_p = eta * (p - q) / 2
            shift_v = eta * (v - parity * t) / 2
            sp, sq = p - shift_p, q + shift_p
            su, sv, st = u * (1 - eta), v - shift_v, t + parity * shift_v
        inv_plus = (square(sp) + (square(su) + square(sv)) / 2).reciprocal()
        factor = 2 * sp * inv_plus
        q = (square(sq) + square(st) / 2) * inv_plus
        u, v, t = su * factor, sv * factor, 2 * sq * st * inv_plus
    return (v - u) / (v + u), 1 - (u + v) / (2 * (1 + q))


def differentiated(rows, inlet, masses=(0, 0, 0)):
    return walk(rows, InletJet(inlet, Series.constant(1, inlet.size),
                              Series.constant(0, inlet.size)), masses)


def stationary(rows, degree, return_target=False):
    precision = degree // 2 + 1
    inlet = Series.constant(0, 1)
    while inlet.size < precision:
        inlet = inlet.resize(min(precision, 2 * inlet.size))
        _, loss = differentiated(rows, inlet)
        assert loss.quadratic.values()[0] == 2
        inlet -= loss.linear / (2 * loss.quadratic)
    phase, loss = differentiated(rows, inlet)
    assert not any(loss.linear.coefficients)
    exact_loss = walk(rows, inlet.resize(degree + 1))[1].values()
    if return_target:
        return exact_loss, phase.value
    return exact_loss


def matched(rows, target, degree, masses=(0, 0, 0)):
    inlet = Series.constant(0, 1)
    while inlet.size < target.size:
        inlet = inlet.resize(min(target.size, 2 * inlet.size))
        phase, _ = differentiated(rows, inlet, masses)
        assert phase.linear.values()[0] == 2
        inlet += (target.resize(inlet.size) - phase.value) / phase.linear
    phase, _ = walk(rows, inlet, masses)
    assert phase.values() == target.values()
    return walk(rows, inlet.resize(degree + 1), masses)[1].values()
