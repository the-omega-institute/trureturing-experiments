"""Recompute the continuous TT witnesses with rational integration bounds."""

from dataclasses import dataclass
from fractions import Fraction as Q
from math import comb
import json


B = Q(20, 9)
GAMMA = Q(3, 10)
TERMS = 36


@dataclass(frozen=True)
class Interval:
    lo: Q
    hi: Q

    @classmethod
    def exact(cls, value):
        return cls(Q(value), Q(value))

    def __add__(self, other):
        return Interval(self.lo + other.lo, self.hi + other.hi)

    def __sub__(self, other):
        return self + other.scale(-1)

    def scale(self, factor):
        endpoints = (factor * self.lo, factor * self.hi)
        return Interval(min(endpoints), max(endpoints))

    def ratio(self, denominator):
        assert denominator.lo > 0 and self.lo >= 0
        return Interval(self.lo / denominator.hi, self.hi / denominator.lo)

    def times_positive(self, other):
        assert min(self.lo, other.lo) >= 0
        return Interval(self.lo * other.lo, self.hi * other.hi)

    def check(self, other):
        assert max(self.lo, other.lo) <= min(self.hi, other.hi)
        assert self.hi - self.lo < Q(1, 10**16)
        assert other.hi - other.lo < Q(1, 10**16)

    def decimal_bounds(self, digits):
        unit = 10**digits
        integers = (self.lo * unit // 1, -(-self.hi * unit // 1))
        return [f"{i // unit}.{i % unit:0{digits}d}" for i in integers]


def alternating(term):
    partial = sum((-1)**n * term(n) for n in range(TERMS))
    return Interval(partial, partial + term(TERMS))


def integral(a, power, denominator_power):
    """Integrate x**power/(4+x**2)**denominator_power from 0 to a."""
    if denominator_power == 0:
        return Interval.exact(a**(power + 1) / (power + 1))
    assert 0 < a <= 1 and 1 <= denominator_power <= 3
    # The successive absolute terms have ratio at most 3/4.
    return alternating(
        lambda n: Q(comb(n + denominator_power - 1, n), 4**(n + denominator_power))
        * a**(power + 2*n + 1) / (power + 2*n + 1)
    )


def r(x):
    return 3*x*x / (4 + x*x)


def raw_probe(a, s, density_power, density_denominator, density_factor):
    """Read the real filtered probe from the original transfer kernel."""
    def moment(extra_power=0, extra_denominator=0):
        return integral(a, density_power + extra_power,
                        density_denominator + extra_denominator).scale(density_factor)

    # Transfer weight is u(x)(x*x+9)(1+x*x)dM.
    # Hence Im G(-is)/s is the integral of (x*x+9)(1+x*x)/(x*x+s*s).
    raw = moment(2) + moment().scale(10 - s*s)
    if s == 2:
        raw = raw - moment(extra_denominator=1).scale(15)
    # The affine interpolation at ±3i has Im L(-is)/s = ∫(1+x*x)dM.
    affine = moment() + moment(2)
    return (raw - affine).scale(Q(s*s, 9 - s*s))


def power_case(p):
    a = Q(1)
    if p == 1:
        inverse_tangent = alternating(lambda n: Q(1, 2**(2*n+1) * (2*n+1)))
        j = Interval.exact(3) - inverse_tangent.scale(6)
    else:
        logarithm = alternating(lambda n: Q(1, 4**(n+1) * (n+1)))
        j = Interval.exact(3) - logarithm.scale(12)

    cap = Interval.exact(B).ratio(Interval.exact(1) + j.scale(Q(1, 2)))
    epsilon = cap.times_positive(j).scale(Q(1, 2))
    # Layer cake for unit C is r(a)a**p - ∫ r'(x)x**p dx.
    layer = Interval.exact(r(a) * a**p) - integral(a, p + 1, 2).scale(24)
    j.check(layer)
    first = raw_probe(a, 1, p-1, 0, p)
    second = raw_probe(a, 2, p-1, 0, p)
    first.check(Interval.exact(1))
    (second - first).check(j)
    cap.times_positive(first).check(Interval.exact(B) - epsilon)
    cap.times_positive(second).check(Interval.exact(B) + epsilon)
    epsilon_decimal = epsilon.decimal_bounds(8)
    expected = {1: ["0.21851828", "0.21851829"], 2: ["0.30839208", "0.30839209"]}
    assert epsilon_decimal == expected[p]
    return {"critical_epsilon": epsilon_decimal, "C": cap.decimal_bounds(8)}


def coordinate_case(a, cap):
    y = r(a)
    z = cap*y
    moment = cap*y*y/2
    epsilon = moment/2
    atom = B - epsilon - z
    assert atom >= 0
    # The Jacobian of y=r(x) is 24x/(4+x*x)^2.
    first, second = (raw_probe(a, s, 1, 2, 24*cap) for s in (1, 2))
    first.check(Interval.exact(z))
    second.check(Interval.exact(z + moment))
    (Interval.exact(atom) + first).check(Interval.exact(B - epsilon))
    (Interval.exact(atom) + second).check(Interval.exact(B + epsilon))
    return {
        "a": a, "C": cap, "z": z, "moment": moment, "epsilon": epsilon,
        "R1_active": B - epsilon, "R2_active": B + epsilon, "least_9K": 9*atom,
        "u_min": 1/(1 + GAMMA*a), "original_positive_weight_upper": 20*z,
    }


def main():
    # A complex TT polarization has Q=(1/25)[[9,-12i],[12i,16]].
    q11, q22, abs_q12 = Q(9, 25), Q(16, 25), Q(12, 25)
    assert q11*q22 == abs_q12**2 and q11 + q22 == 1
    cap = B / (r(Q(1)) * (1 + r(Q(1))/4))
    critical = coordinate_case(Q(1), cap)
    subcritical = coordinate_case(Q(1, 2), cap)
    assert (critical["epsilon"], critical["least_9K"]) == (Q(20, 69), 0)
    assert (subcritical["epsilon"], subcritical["least_9K"]) == (Q(500, 19941), Q(97440, 6647))

    print(json.dumps({
        "b": B, "gamma": GAMMA,
        "power_caps_at_a_1": {p: power_case(p) for p in (1, 2)},
        "r_cap_critical": critical, "r_cap_subcritical": subcritical,
        "complex_projection_entries": {"Q11": q11, "Q22": q22, "Im_Q12": -abs_q12},
        "hard_gap_g_1_reference": Q(20, 39),
    }, indent=2, default=str))


if __name__ == "__main__":
    main()
