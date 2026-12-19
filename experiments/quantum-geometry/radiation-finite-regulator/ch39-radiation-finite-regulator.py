"""Check the spectral inverse of the finite invariant-mass TT symbol."""

import cmath
from math import exp, log1p, pi


def scalar_inverse(p, coupling, mass_squared):
    log_ratio = cmath.log(p) - cmath.log(p + mass_squared)
    return 1 / (p * (1 + coupling * p * log_ratio))


def isolated_pole(coupling, mass_squared):
    """Use a real decreasing denominator on the relevant side of the cut."""
    product = coupling * mass_squared
    if product == 1:
        return None
    left, right = (-100 * mass_squared, -1.0000001 * mass_squared) if product < 1 else (
        0.0000001 * mass_squared, 100 * mass_squared)

    def denominator(p):
        return 1 - coupling * p * log1p(mass_squared / p)

    assert denominator(left) > 0 > denominator(right)
    for _ in range(64):
        midpoint = (left + right) / 2
        if denominator(midpoint) > 0:
            left = midpoint
        else:
            right = midpoint
    pole = (left + right) / 2
    residue = 1 / (-1 + product * pole / (pole + mass_squared))
    assert abs(denominator(pole)) < 1e-13
    assert (pole < -mass_squared and residue > 0 if product < 1 else pole > 0 and residue < 0)
    return pole, residue


def continuum(coupling, mass_squared, p, panels):
    """Integrate after s=B/(1+exp(-x)), including the Jacobian."""
    limit = 40
    step = 2 * limit / panels
    weight = 0.0
    inverse = 0j
    derivative = 0j
    for index in range(panels + 1):
        x = -limit + index * step
        e = exp(-abs(x))
        s = mass_squared * ((1 if x >= 0 else e) / (1 + e))
        ds_dx = mass_squared * e / (1 + e)**2
        rho = coupling / ((1 - coupling * s * x)**2 + (pi * coupling * s)**2)
        simpson_weight = 1 if index in (0, panels) else (4 if index % 2 else 2)
        contribution = simpson_weight * rho * ds_dx
        weight += contribution
        inverse += contribution / (p + s)
        derivative -= contribution / (p + s)**2
    return weight * step / 3, inverse * step / 3, derivative * step / 3


def check(coupling, mass_squared):
    product = coupling * mass_squared
    pole, residue = isolated_pole(coupling, mass_squared) or (0, 0)
    contact = 2 / mass_squared if product == 1 else 0
    for p in (max(0, pole) + 0.7, complex(1.4, 3.1)):
        weight, spectral, derivative = continuum(coupling, mass_squared, p, 16000)
        coarse = continuum(coupling, mass_squared, p, 8000)
        assert max(abs(a-b) for a, b in zip((weight, spectral, derivative), coarse)) < 1e-11
        expected_weight = 1/3 if product == 1 else 1/(1-product) - 1 - residue
        assert abs(weight - expected_weight) < 1e-11
        full_value = contact + 1/p + spectral + residue/(p-pole)
        assert abs(full_value - scalar_inverse(p, coupling, mass_squared)) < 1e-11

        # The first derivative evaluates the same resolvent identity on a
        # two-dimensional Jordan block with a unit superdiagonal.
        log_ratio = cmath.log(p) - cmath.log(p + mass_squared)
        q = 1 + coupling * p * log_ratio
        q_prime = coupling * (log_ratio + mass_squared/(p+mass_squared))
        matrix_derivative = -1/p**2 + derivative - residue/(p-pole)**2
        assert abs(matrix_derivative * (p*q) + full_value * (q + p*q_prime)) < 1e-10
    print(f"lambda B={product:.1f}: contact={contact:.6f}, atom={pole if residue else 'none'}, "
          f"residue={residue:.6f}, continuum weight={weight:.6f}")


if __name__ == "__main__":
    for scaled_coupling in (0.6, 1.0, 1.6):
        check(scaled_coupling/2, 2)
