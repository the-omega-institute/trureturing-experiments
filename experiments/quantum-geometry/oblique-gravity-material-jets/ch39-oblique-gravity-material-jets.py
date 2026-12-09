#!/usr/bin/env python3
"""Replay the odd-sector observation map using rational Fourier amplitudes."""

from fractions import Fraction as F
from itertools import permutations, product
from math import prod


def determinant_from_columns(columns):
    return sum(
        (-1) ** sum(order[i] > order[j] for i in range(4) for j in range(i + 1, 4))
        * prod(columns[order[i]][i] for i in range(4))
        for order in permutations(range(4))
    )


def check_mode(kx, kz, expansion_x, expansion_z):
    inv_x, inv_z = F(2, 3), F(5, 7)
    expansion_x_dot, expansion_z_dot = F(-2, 9), F(3, 10)
    inv_x_dot, inv_z_dot = -2 * expansion_x * inv_x, -2 * expansion_z * inv_z
    inv_x_ddot = (4 * expansion_x**2 - 2 * expansion_x_dot) * inv_x
    inv_z_ddot = (4 * expansion_z**2 - 2 * expansion_z_dot) * inv_z
    upper_x, upper_z = kx * inv_x, kz * inv_z
    upper_x_dot, upper_z_dot = kx * inv_x_dot, kz * inv_z_dot
    rho_squared = kx * upper_x + kz * upper_z
    rho_squared_dot = kx * upper_x_dot + kz * upper_z_dot
    rho_squared_ddot = kx**2 * inv_x_ddot + kz**2 * inv_z_ddot
    gamma_yy = 1 / inv_x
    gamma_yy_dot = 2 * expansion_x * gamma_yy
    mass_volume, density, enthalpy, enthalpy_dot = F(7, 2), F(4, 3), F(5, 4), F(-3, 8)
    mass_volume_dot = (2 * expansion_x + expansion_z) * mass_volume

    fluid_inertia = density * enthalpy * gamma_yy
    fluid_inertia_dot = density * (enthalpy_dot * gamma_yy + enthalpy * gamma_yy_dot)
    shift_inertia = mass_volume * gamma_yy * rho_squared / 2
    shift_inertia_log_dot = (
        mass_volume_dot / mass_volume + gamma_yy_dot / gamma_yy
        + rho_squared_dot / rho_squared
    )
    shear = expansion_x - expansion_z
    shear_dot = expansion_x_dot - expansion_z_dot
    denominator = gamma_yy * rho_squared**2
    denominator_log_dot = gamma_yy_dot / gamma_yy + 2 * rho_squared_dot / rho_squared
    eta = -2 * shear * upper_x * upper_z / denominator
    eta_dot = (
        -2 * (shear_dot * upper_x * upper_z
              + shear * (upper_x_dot * upper_z + upper_x * upper_z_dot)) / denominator
        - eta * denominator_log_dot
    )
    s = 1 / fluid_inertia + 1 / shift_inertia
    s_dot = -fluid_inertia_dot / fluid_inertia**2 - shift_inertia_log_dot / shift_inertia

    # The transverse metric velocity has these imaginary Fourier coefficients
    # for unit real tensor-curl velocity and zero tensor configuration.
    xy_velocity, zy_velocity = -upper_z / rho_squared, upper_x / rho_squared
    assert upper_x * xy_velocity + upper_z * zy_velocity == 0
    tensor_kinetic = mass_volume * (inv_x * xy_velocity**2 + inv_z * zy_velocity**2)
    tensor_kinetic /= 4 * gamma_yy
    assert tensor_kinetic == mass_volume * inv_x * inv_z / (4 * gamma_yy * rho_squared)
    assert tensor_kinetic > 0
    assert fluid_inertia - fluid_inertia**2 / (fluid_inertia + shift_inertia) == 1 / s > 0

    alpha = kx * rho_squared
    alpha_dot = kx * rho_squared_dot
    alpha_ddot = kx * rho_squared_ddot
    beta = -kx / density

    def observed(p, q, tensor, tensor_dot):
        # Compute the shift from h and its derivative before using eta.
        curl_ratio = tensor / rho_squared
        curl_ratio_dot = (tensor_dot - rho_squared_dot * curl_ratio) / rho_squared
        xy_imag, zy_imag = -upper_z * curl_ratio, upper_x * curl_ratio
        xy_imag_dot = -upper_z_dot * curl_ratio - upper_z * curl_ratio_dot
        zy_imag_dot = upper_x_dot * curl_ratio + upper_x * curl_ratio_dot
        assert kz * xy_imag - kx * zy_imag == -tensor
        assert kz * xy_imag_dot - kx * zy_imag_dot == -tensor_dot
        assert upper_x * xy_imag + upper_z * zy_imag == 0
        weighted_x, weighted_z = expansion_x * upper_x, expansion_z * upper_z
        weighted_x_dot = expansion_x_dot * upper_x + expansion_x * upper_x_dot
        weighted_z_dot = expansion_z_dot * upper_z + expansion_z * upper_z_dot
        w_imag = weighted_x * xy_imag + weighted_z * zy_imag
        w_imag_dot = (
            weighted_x_dot * xy_imag + weighted_x * xy_imag_dot
            + weighted_z_dot * zy_imag + weighted_z * zy_imag_dot
        )
        shift = (p + mass_volume * w_imag) / shift_inertia
        shift_dot = (
            (mass_volume_dot * w_imag + mass_volume * w_imag_dot) / shift_inertia
            - shift_inertia_log_dot * shift
        )
        q_dot = p / fluid_inertia + shift
        q_ddot = -p * fluid_inertia_dot / fluid_inertia**2 + shift_dot
        # The four readouts each have an overall factor i.
        return (
            beta * p,
            alpha * q,
            alpha_dot * q + alpha * q_dot,
            alpha_ddot * q + 2 * alpha_dot * q_dot + alpha * q_ddot,
        )

    def reconstructed(vorticity, strain, strain_dot, strain_ddot):
        p, q = vorticity / beta, strain / alpha
        q_dot = (strain_dot - alpha_dot * q) / alpha
        tensor = (q_dot - s * p) / eta
        q_ddot = (strain_ddot - alpha_ddot * q - 2 * alpha_dot * q_dot) / alpha
        tensor_dot = (q_ddot - s_dot * p - eta_dot * tensor) / eta
        return p, q, tensor, tensor_dot

    basis = [tuple(F(i == j) for i in range(4)) for j in range(4)]
    columns = [observed(*data) for data in basis]
    determinant = determinant_from_columns(columns)
    assert determinant == beta * alpha**3 * eta**2
    observable = bool(kx * kz * shear)
    assert bool(determinant) == observable
    assert columns[-1] == (0, 0, 0, alpha * eta)
    if observable:
        data_samples = basis + [(F(-7, 11), F(5, 8), F(6, 13), F(-2, 7))]
        for data in data_samples:
            assert reconstructed(*observed(*data)) == data
    return observable


def main():
    modes = [(kx, kz) for kx, kz in product(range(-3, 4), repeat=2) if kx or kz]
    expansion_cases = [(F(-3, 5), F(7, 6)), (F(4, 5), F(-1, 6)), (F(2, 3), F(2, 3))]
    recovered = sum(
        check_mode(*mode, *expansion)
        for mode, expansion in product(modes, expansion_cases)
    )
    total = len(modes) * len(expansion_cases)
    assert (recovered, total - recovered) == (72, 72)
    print(f"Verified {recovered} recoveries and {total - recovered} singular cases.")


if __name__ == "__main__":
    main()
