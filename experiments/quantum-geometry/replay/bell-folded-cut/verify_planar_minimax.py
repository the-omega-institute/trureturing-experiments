"""Check the planar Folded Bell optimum over the exact field Q(sqrt(2))."""
from dataclasses import dataclass
from fractions import Fraction as F
import json


@dataclass(frozen=True)
class Number:
    rational: F
    radical: F = F(0)

    def __add__(self, rhs):
        return Number(self.rational + rhs.rational, self.radical + rhs.radical)

    def __neg__(self):
        return Number(-self.rational, -self.radical)

    def __sub__(self, rhs):
        return self + -rhs

    def __mul__(self, rhs):
        return Number(
            self.rational * rhs.rational + 2 * self.radical * rhs.radical,
            self.rational * rhs.radical + self.radical * rhs.rational,
        )

    def nonnegative(self):
        a, b = self.rational, self.radical
        if a >= 0 and b >= 0:
            return True
        if a <= 0 and b <= 0:
            return False
        return a*a >= 2*b*b if a > 0 else 2*b*b >= a*a

    def record(self):
        return [str(self.rational), str(self.radical)]


def q(numerator, denominator=1):
    return Number(F(numerator, denominator))


def check():
    alpha = Number(F(13, 70), F(9, 70))
    u = (alpha - q(1, 10)) * q(1, 2)
    v = (alpha + q(1, 10)) * q(1, 2)
    assert all(x.nonnegative() and (q(1, 4) - x).nonnegative() for x in (u, v))
    coefficients = ((-q(2)*u, q(2)*v), (-q(2)*v,-q(2)*u))
    for weight in (u, v):
        assert (q(1) - q(4)*weight).nonnegative()
    assert alpha == u + v
    c, s = q(3, 5), q(4, 5)
    parallel = -c*u - s*v
    skew = -s*u + c*v
    radius_sq = (q(1, 2) + parallel)*(q(1, 2) + parallel) + skew*skew
    radius = q(2)*alpha - q(1, 2)
    assert radius.nonnegative() and radius*radius == radius_sq
    assert radius == (q(7,10) - alpha)*Number(F(0), F(1,2))
    eigenvalues = [alpha, alpha, alpha-q(1,2)-radius, alpha-q(1,2)+radius]
    assert all((alpha-e).nonnegative() and (alpha+e).nonnegative() for e in eigenvalues)
    assert eigenvalues[2] == -alpha
    return {
        "field": "[rational, coefficient of sqrt(2)]",
        "optimal_error": alpha.record(),
        "correlation_coefficients": [[x.record() for x in row] for row in coefficients],
        "error_spectrum": [e.record() for e in eigenvalues],
        "maximum_compatible_acceptance": [(q(4)*u).record(),(q(4)*v).record()],
        "separable_effect_optimal_error": "1/4",
    }


if __name__ == "__main__":
    print(json.dumps(check(), indent=2))
