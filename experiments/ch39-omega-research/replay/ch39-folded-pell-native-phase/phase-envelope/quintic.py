"""Check the fifth-order Pell endpoint radial coefficients over Q."""

from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path


ORDER = 6
MODEL_SHA256 = "1e1b64fafb081f4f6103dc4b7107d801987ef81877e1703ca4e1f0e618636ad5"


class Series:
    def __init__(self, coefficients):
        values = tuple(map(Fraction, coefficients))
        self.coefficients = (values + (Fraction(0),) * ORDER)[:ORDER]

    @staticmethod
    def coerce(value):
        return value if isinstance(value, Series) else Series((value,))

    def __add__(self, other):
        other = self.coerce(other)
        return Series(a + b for a, b in zip(self.coefficients, other.coefficients))

    __radd__ = __add__

    def __neg__(self):
        return Series(-a for a in self.coefficients)

    def __sub__(self, other):
        return self + (-self.coerce(other))

    def __rsub__(self, other):
        return self.coerce(other) - self

    def __mul__(self, other):
        other = self.coerce(other)
        a, b = self.coefficients, other.coefficients
        return Series(sum(a[i] * b[k - i] for i in range(k + 1)) for k in range(ORDER))

    __rmul__ = __mul__

    def square(self):
        return self * self

    def __truediv__(self, divisor):
        numerator = self.coefficients
        denominator = self.coerce(divisor).coefficients
        assert denominator[0] != 0
        quotient = []
        for k in range(ORDER):
            prior = sum(denominator[k - i] * value for i, value in enumerate(quotient))
            quotient.append((numerator[k] - prior) / denominator[0])
        return Series(quotient)

    def sqrt_unit(self):
        assert self.coefficients[0] == 1
        root = [Fraction(1)]
        for k in range(1, ORDER):
            known_square = sum(root[i] * root[k - i] for i in range(1, k))
            root.append((self.coefficients[k] - known_square) / 2)
        return Series(root)


ONE = Series((1,))
ZERO = Series((0,))
ETA = Series((0, 1))
C = 1 - ETA
A = 1 - ETA / 2


def step(masses, ratio, row):
    b, q, t_scaled = masses
    p = 1 - q
    radius = p - 2 * b
    u_scaled = radius * ((ONE * 2) / (1 + ratio.square())).sqrt_unit()
    v_scaled = ratio * u_scaled
    if row == 2:
        v_scaled *= C
        t_scaled *= C
    else:
        side = 1 - 2 * row
        p = C * p + ETA / 2
        q = C * q + ETA / 2
        u_scaled *= C
        v_scaled, t_scaled = (
            A * v_scaled + side * ETA * t_scaled / 2,
            A * t_scaled + side * ETA * v_scaled / 2,
        )
    radius_squared = (u_scaled.square() + v_scaled.square()) / 2
    inlet_minor = (p - radius_squared.sqrt_unit()) / 2
    kernel_squared = q.square() + t_scaled.square() / 2
    normalization = (p.square() + radius_squared + kernel_squared) / 2
    return (
        inlet_minor.square() / normalization,
        (kernel_squared / 2) / normalization,
        (q * t_scaled) / normalization,
    )


def main():
    here = Path(__file__).resolve().parent
    if sha256((here / "model.json").read_bytes()).hexdigest() != MODEL_SHA256:
        raise ValueError("Pell phase model is incompatible")
    table = {}
    for fourth in (0, 1, 2):
        fourth_masses = step((ZERO, ZERO, ZERO), ONE, fourth)
        third_masses = step(fourth_masses, C / A.square(), 0)
        second_masses = step(third_masses, ONE / A, 2)
        for last in (0, 1):
            b, q, _ = step(second_masses, C / A, last)
            radial = list(map(str, (2 * b + q).coefficients))
            key = f"{fourth},0,2,{last}"
            table[key] = radial
    result = {"powers": list(range(ORDER)), "radial_coefficients": table}
    if result != json.loads((here / "quintic-exact.json").read_bytes()):
        raise ValueError("computed Pell coefficients differ from the recorded result")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
