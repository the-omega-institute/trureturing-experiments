#!/usr/bin/env python3
"""Test the constrained curl and the primitive material row over the rationals."""

from dataclasses import dataclass
from fractions import Fraction as F
from itertools import product


@dataclass(frozen=True)
class Jet:
    value: F
    rate: F = F(0)
    acceleration: F = F(0)
    jerk: F = F(0)

    def __add__(self, other):
        return Jet(
            self.value + other.value,
            self.rate + other.rate,
            self.acceleration + other.acceleration,
            self.jerk + other.jerk,
        )

    def __neg__(self):
        return self.scaled(-1)

    def __sub__(self, other):
        return self + (-other)

    def __mul__(self, other):
        return Jet(
            self.value * other.value,
            self.rate * other.value + self.value * other.rate,
            self.acceleration * other.value + 2 * self.rate * other.rate
            + self.value * other.acceleration,
            self.jerk * other.value + 3 * self.acceleration * other.rate
            + 3 * self.rate * other.acceleration + self.value * other.jerk,
        )

    def scaled(self, factor):
        return Jet(
            factor * self.value, factor * self.rate,
            factor * self.acceleration, factor * self.jerk,
        )

    def derivative(self):
        return Jet(self.rate, self.acceleration, self.jerk)

    def reciprocal(self):
        value, rate, acceleration, jerk = self.value, self.rate, self.acceleration, self.jerk
        return Jet(
            1 / value,
            -rate / value**2,
            2 * rate**2 / value**3 - acceleration / value**2,
            -6 * rate**3 / value**4 + 6 * rate * acceleration / value**3 - jerk / value**2,
        )


def from_log_rate(value, log_rate):
    speed, acceleration, jerk = log_rate.value, log_rate.rate, log_rate.acceleration
    return Jet(
        value, value * speed, value * (speed**2 + acceleration),
        value * (speed**3 + 3 * speed * acceleration + jerk),
    )


def check_curl_equations(kx, kz, inv_x, inv_z, kappa, sigma, damping, density):
    radius = inv_x.scaled(kx**2) + inv_z.scaled(kz**2)
    electric_x, electric_z = kappa * inv_x, kappa * inv_z
    magnetic = kappa * inv_x * inv_z
    momentum, curl = F(5, 11), F(-7, 9)
    # Electric coefficients are imaginary and the magnetic curl is real.
    if kx:
        dz = F(11, 13)
        dx = (-momentum - kz * dz) / kx
    else:
        dx = F(11, 13)
        dz = -momentum / kz
    assert -kx * dx - kz * dz == momentum
    dx_rate, dz_rate = kz * magnetic.value * curl, -kx * magnetic.value * curl
    assert -kx * dx_rate - kz * dz_rate == 0
    curl_rate = -kz * dx / electric_x.value + kx * dz / electric_z.value
    curl_acceleration = (
        -kz * (dx_rate / electric_x.value - dx * electric_x.rate / electric_x.value**2)
        + kx * (dz_rate / electric_z.value - dz * electric_z.rate / electric_z.value**2)
    )
    assert dx == -(inv_x.value * kx * momentum + magnetic.value * kz * curl_rate) / radius.value
    assert dz == -(inv_z.value * kz * momentum - magnetic.value * kx * curl_rate) / radius.value
    curl_row = (
        radius.value * curl_acceleration + (damping * radius.value - radius.rate) * curl_rate
        + radius.value**2 * curl
    )
    assert curl_row == 2 * sigma * kx * kz * momentum / kappa.value

    vorticity = -kx * momentum / density
    curl_readout = -kx**2 * kz
    assert curl_readout * curl_row == 2 * sigma * density * kx**2 * kz**2 * vorticity / kappa.value
    psi = kx * kz * dz
    psi_rate = kx * kz * dz_rate
    dz_acceleration = -kx * (magnetic.rate * curl + magnetic.value * curl_rate)
    psi_acceleration = kx * kz * dz_acceleration
    assert psi_rate == magnetic.value * curl_readout * curl
    assert psi_acceleration - damping * psi_rate + radius.value * psi == (
        density * inv_z.value * kz**2 * vorticity
    )


def check_cancellation(kx, kz, inv_x, inv_z, kappa, hx, hz, density):
    shear = hx - hz
    radius = inv_x.scaled(kx**2) + inv_z.scaled(kz**2)
    ell = ((shear * inv_x * inv_z).scaled(2)).reciprocal()
    damping = 2 * hx.value - hz.value
    enthalpy_factor = Jet(F(3, 2), F(-1, 5), F(2, 13))
    vorticity_factor = kappa.reciprocal().scaled(density)
    n_two = ell * enthalpy_factor
    n_one = ell * vorticity_factor
    n = n_two * radius * radius + n_one * radius
    b = n_two.derivative() * radius + (n_two * radius.derivative()).scaled(2)
    b = b + n_one.derivative()

    # Compute the wave-vector-independent quotient from its horizontal coefficient.
    horizontal = ell * inv_x.derivative()
    nu = horizontal.derivative() * inv_x.reciprocal()
    product_rate = (ell * radius.derivative()).derivative()
    assert product_rate.value == (nu * radius).value
    assert product_rate.rate == (nu * radius).rate

    # Each side is linear in four strain jets and the conserved vorticity.
    for j in range(5):
        a0, a1, a2, a3, vort = (F(i == j) for i in range(5))
        strain = Jet(a0, a1, a2, a3)
        reading = ell * (radius * strain.derivative() - radius.derivative() * strain) + n.scaled(vort)
        undivided = (
            radius.value * reading.acceleration + (damping * radius.value - radius.rate) * reading.rate
            + radius.value**2 * reading.value
            - 2 * shear.value * vorticity_factor.value * kx**2 * kz**2 * vort
        )
        primitive = (
            ell.value * a3 + (2 * ell.rate + damping * ell.value) * a2
            + (ell.acceleration + damping * ell.rate - nu.value + ell.value * radius.value) * a1
            - (nu.rate + damping * nu.value + ell.value * radius.rate) * a0
            + (
                b.rate + damping * b.value + n.value + vorticity_factor.value * nu.value
                + 4 * ell.value * vorticity_factor.value * hx.value * hz.value
            ) * vort
        )
        assert undivided == radius.value**2 * primitive

    # Evaluate r' on the complex null line of r with kz² = 1.
    null_kx_squared = -inv_z.value / inv_x.value
    assert inv_x.value * null_kx_squared + inv_z.value == 0
    null_rate = inv_x.rate * null_kx_squared + inv_z.rate
    assert null_rate == 2 * shear.value * inv_z.value != 0


def main():
    modes = [(kx, kz) for kx, kz in product(range(-3, 4), repeat=2) if kx or kz]
    rates = [
        (Jet(F(-3, 5), F(2, 9), F(-1, 17)), Jet(F(7, 6), F(-3, 10), F(2, 11))),
        (Jet(F(4, 5), F(1, 13), F(-3, 8)), Jet(F(-1, 6), F(1, 8), F(5, 21))),
        (Jet(F(2, 3), F(2, 9)), Jet(F(2, 3), F(-3, 10))),
    ]
    curl_checks, primitive_checks = 0, 0
    for (kx, kz), (hx, hz) in product(modes, rates):
        inv_x = from_log_rate(F(2, 3), hx.scaled(-2))
        inv_z = from_log_rate(F(5, 7), hz.scaled(-2))
        kappa = from_log_rate(F(7, 2), hx.scaled(4) + hz)
        damping = 2 * hx.value - hz.value
        density = F(4, 3)
        check_curl_equations(kx, kz, inv_x, inv_z, kappa, hx.value - hz.value, damping, density)
        curl_checks += 1
        if hx.value != hz.value:
            check_cancellation(kx, kz, inv_x, inv_z, kappa, hx, hz, density)
            primitive_checks += 1
    assert (curl_checks, primitive_checks) == (144, 96)
    print(f"Verified {curl_checks} curl systems and {primitive_checks} primitive cancellations.")


if __name__ == "__main__":
    main()
