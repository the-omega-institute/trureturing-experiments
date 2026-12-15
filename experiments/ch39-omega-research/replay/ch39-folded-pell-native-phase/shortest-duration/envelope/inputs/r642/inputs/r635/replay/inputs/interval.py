"""Certify the matched physical transfer neighborhood by exact interval arithmetic."""
from fractions import Fraction as Q
import json
from math import isqrt


class Interval:
    def __init__(self, lower, upper=None):
        self.lower = Q(lower)
        self.upper = Q(lower if upper is None else upper)
        assert self.lower <= self.upper

    def __add__(self, other):
        return Interval(self.lower + other.lower, self.upper + other.upper)

    def __sub__(self, other):
        return Interval(self.lower - other.upper, self.upper - other.lower)

    def __mul__(self, other):
        products = [a*b for a in (self.lower, self.upper) for b in (other.lower, other.upper)]
        return Interval(min(products), max(products))

    def __truediv__(self, other):
        assert other.lower * other.upper > 0
        return self * Interval(1/other.upper, 1/other.lower)

    def magnitude(self):
        return max(abs(self.lower), abs(self.upper))

    def sqrt(self):
        assert self.lower > 0
        grid = 2**64

        def tick(value):
            return isqrt(value.numerator * grid**2 // value.denominator)

        return Interval(Q(tick(self.lower), grid), Q(tick(self.upper)+1, grid))


class Dual:
    def __init__(self, value, gradients):
        self.value = value
        self.gradients = tuple(gradients)

    @classmethod
    def make(cls, value, coordinate=None):
        return cls(value, (Interval(int(i == coordinate)) for i in range(4)))

    def __add__(self, other):
        return Dual(self.value + other.value, (a+b for a, b in zip(self.gradients, other.gradients)))

    def __sub__(self, other):
        return Dual(self.value - other.value, (a-b for a, b in zip(self.gradients, other.gradients)))

    def __mul__(self, other):
        return Dual(self.value * other.value,
                    (a*other.value + self.value*b for a, b in zip(self.gradients, other.gradients)))

    def __truediv__(self, other):
        value = self.value / other.value
        return Dual(value, ((a-value*b)/other.value for a, b in zip(self.gradients, other.gradients)))

    def sqrt(self):
        value = self.value.sqrt()
        return Dual(value, (grad/(Interval(2)*value) for grad in self.gradients))


def constant(value):
    return Dual.make(Interval(value))


def scaled_row(row, eta, j_b, j_q, j_t, z):
    zero, one, two = map(constant, (0, 1, 2))
    p, q, t = one - eta*j_q, eta*j_q, eta*j_t
    radius = p - two*eta*j_b
    unit = (one + z*z).sqrt()
    u, v = radius*(one-z)/unit, radius*(one+z)/unit
    if row == 2:
        dp, du, dv, dt = zero, zero, zero-v, zero-t
    else:
        sign = constant((-1)**row)
        dp, du, dv = (q-p)/two, zero-u, (sign*t-v)/two
        dt = (zero-sign)*dv
    change = u*du + v*dv + eta*(du*du+dv*dv)/two
    radius_pinched = (radius*radius+eta*change).sqrt()
    b_scaled = j_b + (dp-change/(radius_pinched+radius))/two
    q_scaled, t_scaled = j_q-dp, j_t+dt
    p_pinched = p+eta*dp
    q_pinched, t_pinched = eta*q_scaled, eta*t_scaled
    norm = (p_pinched*p_pinched+radius_pinched*radius_pinched
            +q_pinched*q_pinched+t_pinched*t_pinched/two)/two
    phi = (b_scaled*b_scaled/norm,
           (q_scaled*q_scaled+t_scaled*t_scaled/two)/(two*norm),
           q_scaled*t_scaled/norm)
    psi = ((one-z)*dv-(one+z)*du)/(u+v+eta*(du+dv))
    return phi, psi


def main():
    epsilon = Q(1, 2**12)
    eta_cap = epsilon/128
    eta = Dual.make(Interval(0, eta_cap))
    coordinates = [Dual.make(Interval(-epsilon, epsilon), i) for i in range(4)]
    expected = (Q(2), Q(1), Q(1), Q(2))
    records = {}
    for row in range(3):
        phi, psi = scaled_row(row, eta, *coordinates)
        bounds = (max(sum(grad.magnitude() for grad in entry.gradients[:3]) for entry in phi),
                  max(entry.gradients[3].magnitude() for entry in phi),
                  sum(grad.magnitude() for grad in psi.gradients[:3]),
                  psi.gradients[3].magnitude())
        assert all(bound <= limit for bound, limit in zip(bounds, expected))
        grid = 2**16
        records[row] = [Q(-((-bound.numerator*grid)//bound.denominator), grid) for bound in bounds]
        assert all(bound <= limit for bound, limit in zip(records[row], expected))
    assert 3*eta_cap < epsilon and epsilon/2+36*eta_cap < epsilon
    assert 72*eta_cap <= Q(1, 2) and (2+72*eta_cap) <= 3
    assert Q(3, 4)/(1-35*eta_cap) <= Q(6, 7)
    r = Q(1, 2**16)
    assert eta_cap <= r/2
    assert Q(1, 16)+72*r < Q(1, 8)
    assert 2*Q(111, 128)*Q(127, 128) > 1
    assert Q(18, 128)**2+Q(17, 128)**2 < Q(1, 8)
    assert Q(3, 2)*Q(17, 128)**2 < Q(1, 8)
    assert 2*Q(17, 128)**2 < Q(1, 8)
    assert (1+Q(1, 8))/(1-Q(1, 128)) < 2
    print(json.dumps({
        "eta_cap": eta_cap, "J_and_z_box_radius": epsilon,
        "column_order": ["D_J_Phi", "D_z_Phi", "D_J_Psi", "D_z_Psi"],
        "derivative_bounds_by_row_rounded_up": records,
        "transfer_absorption_factor": 3, "physical_loss_error_factor": 9*3**36,
        "complex_eta_radius": r, "complex_y_radius": Q(1, 64),
        "matched_loss_analytic_bound": 3,
    }, default=str, allow_nan=False, indent=2))


if __name__ == "__main__":
    main()
