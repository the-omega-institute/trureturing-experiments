#!/usr/bin/env python3
"""Compare the local 3D curl symbols to rotated planar equations exactly."""

from fractions import Fraction as F
from itertools import product


def dot(u, v):
    return sum(a * b for a, b in zip(u, v))


def curl_coefficient(wave, vector):
    kx, ky = wave
    return kx * vector[1] - ky * vector[0]


def div_curl_coefficient(wave, rows):
    return -sum(component * curl_coefficient(wave, row) for component, row in zip(wave, rows))


def check_mode(kx, ky, kz, magnitude):
    wave = (F(kx), F(ky))
    normal = tuple(component / magnitude for component in wave)
    transverse = (-normal[1], normal[0])
    inverse_x, inverse_z, kappa = F(2, 3), F(7, 5), F(3, 2)
    kinetic_h, kinetic_z = kappa * inverse_x, kappa * inverse_z
    magnetic = kappa * inverse_x * inverse_z
    damping = F(-5, 9)
    density = F(4, 3)
    lam = dot(normal, wave)
    assert lam == magnitude
    laplace_h = -lam**2

    def metric_horizontal(row):
        # Include even diagonal perturbations, which the horizontal curl of
        # the divergence removes in each wave frame.
        return [
            F(3, 8) * (normal[row] * transverse[col] + transverse[row] * normal[col])
            + F(2, 7) * normal[row] * normal[col] + F(-4, 9) * transverse[row] * transverse[col]
            for col in range(2)
        ]

    horizontal = div_curl_coefficient(wave, tuple(metric_horizontal(row) for row in range(2)))
    vertical = tuple(F(-5, 11) * e + F(11, 13) * n for n, e in zip(normal, transverse))
    vertical_curl = curl_coefficient(wave, vertical)
    assert horizontal == laplace_h * F(3, 8)
    assert vertical_curl == lam * F(-5, 11)
    magnetic_imaginary = kz * F(3, 8) - lam * F(-5, 11)
    full_curl_imaginary = kz * horizontal - laplace_h * vertical_curl
    assert full_curl_imaginary == laplace_h * magnetic_imaginary

    dx, dz = F(1, 7), F(-2, 11)
    p_imaginary = lam * dx + kz * dz
    dx_rate = -magnetic * kz * magnetic_imaginary
    dz_rate = magnetic * lam * magnetic_imaginary
    magnetic_imaginary_rate = kz * dx / kinetic_h - lam * dz / kinetic_z
    u, w_imaginary, p3 = laplace_h * dx, lam * dz, -lam * p_imaginary
    u_rate, w_imaginary_rate = laplace_h * dx_rate, lam * dz_rate
    curl_rate = laplace_h * magnetic_imaginary_rate
    assert u - kz * w_imaginary == p3
    assert -lam * (lam * dx_rate + kz * dz_rate) == 0
    assert u_rate == -magnetic * kz * full_curl_imaginary
    assert w_imaginary_rate == -magnetic * full_curl_imaginary
    assert curl_rate == kz * u / kinetic_h - laplace_h * w_imaginary / kinetic_z

    spatial_symbol = -inverse_x * laplace_h + inverse_z * kz**2
    w_imaginary_acceleration = -magnetic * (damping * full_curl_imaginary + curl_rate)
    assert w_imaginary_acceleration - damping * w_imaginary_rate + spatial_symbol * w_imaginary == (
        -inverse_z * kz * p3
    )

    # Apply the factors on both conjugate modes in the canonical brackets.
    bracket_hu = laplace_h**2
    bracket_zw = lam**2
    bracket_curvature_electric = -laplace_h * bracket_zw
    bracket_strain_vorticity = -(inverse_x * bracket_hu + inverse_z * kz**2 * bracket_zw) / density
    assert bracket_curvature_electric == laplace_h**2
    assert bracket_strain_vorticity == laplace_h * spatial_symbol / density
    assert magnetic * bracket_curvature_electric > 0


def main():
    # Integer Pythagorean directions give rational rotation coefficients.
    base = ((1, 0, 1), (0, 1, 1), (3, 4, 5), (4, 3, 5), (5, 12, 13), (12, 5, 13))
    horizontal = {
        (sx * kx, sy * ky, magnitude)
        for (kx, ky, magnitude), sx, sy in product(base, (-1, 1), (-1, 1))
    }
    for (kx, ky, magnitude), kz in product(sorted(horizontal), range(-3, 4)):
        check_mode(kx, ky, kz, magnitude)
    # A purely vertical wave with nonzero metric and momentum components
    # gives zero horizontal-curl data without invoking a mode projection.
    vertical = (0, 0)
    assert curl_coefficient(vertical, (F(2, 3), F(5, 7))) == 0
    assert div_curl_coefficient(vertical, ((F(3, 7), F(5, 8)), (F(5, 8), F(-1, 4)))) == 0
    print(f"Verified {len(horizontal) * 7} rotated modes, including horizontal propagation.")


if __name__ == "__main__":
    main()
