"""Replay direction-dependent Gaussian-smeared radiation normal forms.

Run with Python 3 and NumPy. Both samples use the full set of lattice pairs
within the stated physical detuning cutoff. The Fourier time profiles are
exp(-s^2/2) and its zero-mean derivative fixture i*s*exp(-s^2/2).
"""

from itertools import product
from math import ceil, exp, floor, gcd, pi, sqrt

import numpy as np


SOUND_SPEED = 1 / sqrt(3)
COUPLING, VOLUME = 0.4, 7
CUTOFF_ROUNDING = 2e-12  # Include points on the detuning boundary after rounding.


def evaluated_pair(k_squared, p_squared, k_dot_p, cross_squared):
    q_squared = k_squared + p_squared - 2 * k_dot_p
    p_length, q_length, k_length = np.sqrt(p_squared), np.sqrt(q_squared), sqrt(k_squared)
    length_product = p_length * q_length
    p_dot_q = k_dot_p - p_squared
    # The Cauchy determinant keeps the near-parallel mismatch positive.
    alignment = np.array(length_product - p_dot_q, dtype=float)
    np.divide(cross_squared, length_product + p_dot_q, out=alignment, where=(p_dot_q >= 0))
    gap = 2 * alignment / (p_length + q_length + k_length)
    bracket = p_length * (k_squared - k_dot_p) + q_length * k_dot_p - k_length * alignment
    vertex_squared = COUPLING**2 * bracket**2 / (8 * VOLUME * SOUND_SPEED * k_length * length_product)
    return gap, vertex_squared


def sliced_norms(incoming, max_detuning):
    k_x, k_y = incoming
    k_squared = k_x**2 + k_y**2
    k_length = sqrt(k_squared)
    cutoff = max_detuning + CUTOFF_ROUNDING
    extra = cutoff / SOUND_SPEED
    transverse_sq = extra * (2 * k_length + extra) / 4
    major = (k_length + extra) / 2

    # The ellipsoid of allowed pairs has center k/2 and shape matrix
    # B^2 I + kk^T/4. At fixed x its y center shifts along the axis.
    x_sq = transverse_sq + k_x**2 / 4
    conditional_y_sq = transverse_sq * major**2 / x_sq
    shear = k_x * k_y / (4 * x_sq)
    total_mean, total_derivative = 0.0, 0.0
    mode_count, resonance_count = 0, 0
    for x in range(floor(k_x / 2 - sqrt(x_sq)), ceil(k_x / 2 + sqrt(x_sq)) + 1):
        offset = x - k_x / 2
        section = 1 - offset**2 / x_sq
        if section < -1e-12:
            continue
        half_y = sqrt(conditional_y_sq * max(section, 0))
        half_z = sqrt(transverse_sq * max(section, 0))
        center_y = k_y / 2 + shear * offset
        y = np.arange(floor(center_y - half_y), ceil(center_y + half_y) + 1)[:, None]
        z = np.arange(ceil(half_z) + 1)[None, :]
        p_squared = x**2 + y**2 + z**2
        k_dot_p = k_x * x + k_y * y
        q_squared = k_squared + p_squared - 2 * k_dot_p
        cross_squared = k_squared * z**2 + (k_x * y - k_y * x)**2
        resonant = (cross_squared == 0) & (k_dot_p > p_squared)
        resonance_count += np.count_nonzero(resonant)
        selected = (p_squared > 0) & (q_squared > 0) & ~resonant
        diagonal = (2 * x == k_x) & (2 * y == k_y) & (z == 0)
        assert not np.any(diagonal & selected)
        gap, vertex_squared = evaluated_pair(
            k_squared, p_squared[selected], np.broadcast_to(k_dot_p, selected.shape)[selected],
            cross_squared[selected],
        )
        detuning = SOUND_SPEED * gap
        inside = detuning <= cutoff
        assert np.all(detuning > 0)
        detuning = detuning[inside]
        # The z reflection restores both signs. The remaining factor two
        # converts the ordered list to the squared two-creation amplitudes.
        z_weight = np.broadcast_to(np.where(z == 0, 1, 2), selected.shape)[selected][inside]
        weighted = 2 * z_weight * vertex_squared[inside] * np.exp(-detuning**2)
        mode_count += z_weight.sum()
        total_mean += np.sum(weighted / detuning**2)
        total_derivative += np.sum(weighted)
    assert resonance_count == gcd(k_x, k_y) - 1
    assert mode_count % 2 == 0
    return np.array([total_mean, total_derivative]), mode_count


def check_complete_small_ellipsoids():
    cutoff = 4
    for k_x, k_y in ((3, 2), (5, 4), (6, 0)):
        k_squared = k_x**2 + k_y**2
        k_length = sqrt(k_squared)
        extent = ceil(k_length + cutoff / SOUND_SPEED)
        axis = range(-extent, extent + 1)
        count = 0
        expected = np.zeros(2)
        for x, y, z in product(axis, repeat=3):
            p_squared = x**2 + y**2 + z**2
            q_squared = (k_x - x)**2 + (k_y - y)**2 + z**2
            k_dot_p = k_x * x + k_y * y
            p_dot_q = k_dot_p - p_squared
            if p_squared == 0 or q_squared == 0:
                continue
            if p_dot_q > 0 and p_dot_q**2 == p_squared * q_squared:
                continue
            p_length, q_length = sqrt(p_squared), sqrt(q_squared)
            detuning = SOUND_SPEED * (p_length + q_length - k_length)
            if detuning > cutoff + CUTOFF_ROUNDING:
                continue
            count += 1
            omega_p, omega_q, omega_k = SOUND_SPEED * np.array([p_length, q_length, k_length])
            omega_product = omega_p * omega_q * omega_k
            term = (
                omega_k * p_dot_q + omega_p * (k_squared - k_dot_p)
                + omega_q * k_dot_p - 3 * omega_product
            )
            vertex = -1j * COUPLING * term / (2 * sqrt(2 * VOLUME * omega_product))
            gaussian = exp(-detuning**2 / 2)
            expected += 2 * np.abs(vertex / detuning * np.array([
                gaussian, 1j * detuning * gaussian,
            ]))**2
        sliced, selected = sliced_norms((k_x, k_y), cutoff)
        assert count == selected
        np.testing.assert_allclose(sliced, expected, rtol=5e-14)
    print("Three complete small ellipsoids agree with independent coordinate enumeration.")


def normalized_split(n, area, transverse):
    k_x = 2 * n + 1
    k_squared = k_x**2 + 4
    k_length = sqrt(k_squared)
    x = (k_x * transverse - area) // 2
    assert k_x * transverse - 2 * x == area
    gap, vertex_squared = evaluated_pair(k_squared, x**2 + transverse**2, k_x * x + 2 * transverse, area**2)
    detuning = SOUND_SPEED * gap
    contribution = 2 * vertex_squared * exp(-detuning**2) / (detuning**2 * k_length**9)
    return k_length**3 * gap, contribution


def check_fixed_cross_products():
    prefactor = 9 * COUPLING**2 * SOUND_SPEED / (16 * VOLUME)
    for area in (-5, -3, -1, 1, 3, 5):
        gap, value = normalized_split(4096, area, transverse=1)
        np.testing.assert_allclose(gap, 2 * area**2, rtol=1e-5)
        np.testing.assert_allclose(value, prefactor / area**4, rtol=1e-5)
    even_start = [normalized_split(16, area, transverse=2)[1] for area in (2, 4)]
    even_end = [normalized_split(1024, area, transverse=2)[1] for area in (2, 4)]
    assert all(last < first / 1000 for first, last in zip(even_start, even_end))
    print("Six signed odd cross products give the predicted effective weight. Even endpoint weights decay.")


def check_directional_sums():
    oblique_limit = 3 * pi**4 * COUPLING**2 * SOUND_SPEED / (256 * VOLUME)
    derivative_scale = 3 * pi * COUPLING**2 * SOUND_SPEED**2 * sqrt(pi) / (10 * VOLUME)
    print(f"Predicted oblique K^9 coefficient {oblique_limit:.10f}, derivative scale {derivative_scale:.10f}.")
    oblique_errors, axial_controls = [], []
    for n in (16, 32, 64, 128, 256, 512, 1024):
        for k_x, k_y in ((2 * n + 1, 2), (2 * n + 1, 0), (2 * n + 1, 2 * n)):
            k_length = sqrt(k_x**2 + k_y**2)
            norms, count = sliced_norms((k_x, k_y), 8)
            scaled_mean, scaled_derivative = norms / np.array([k_length**9, k_length**5])
            assert derivative_scale / 2 < scaled_derivative < 2 * derivative_scale
            print(
                f"k=({k_x:4d},{k_y:4d},0), pairs={count // 2:8d}, "
                f"mean norm^2/K^9={scaled_mean:.10e}, derivative norm^2/K^5={scaled_derivative:.10e}"
            )
            if k_y == 2:
                oblique_errors.append(abs(scaled_mean / oblique_limit - 1))
            if k_y == 0:
                axial_controls.append(scaled_mean * k_length**3)

    assert oblique_errors[-1] < 1e-5 and oblique_errors[-1] < oblique_errors[0] / 50
    assert 0.019 < axial_controls[-1] < 0.022
    oblique = (2049, 2)
    narrow, _ = sliced_norms(oblique, 5)
    wide, _ = sliced_norms(oblique, 8)
    np.testing.assert_allclose(narrow, wide, rtol=3e-11)
    print(f"Relative changes widening the detuning cutoff from 5 to 8 {np.abs(narrow / wide - 1)}.")


def check_logarithmic_family():
    expected_log_coefficient = 72 * COUPLING**2 * SOUND_SPEED / VOLUME
    for incoming in (65, 257, 1025, 4097):
        k_squared = incoming**2 + 1
        k_length = sqrt(k_squared)
        leg = np.arange(1, incoming // 2 + 1)
        gap, vertex_squared = evaluated_pair(k_squared, leg**2, incoming * leg, leg**2)
        detuning = SOUND_SPEED * gap
        # The interior branch and its exchange each occur in the ordered sum.
        interior = np.sum(4 * vertex_squared * np.exp(-detuning**2) / detuning**2) / k_length**6
        normalized_harmonic = np.sum((1 - leg / incoming)**3 / leg)
        np.testing.assert_allclose(interior, expected_log_coefficient * normalized_harmonic, rtol=0.002)
        print(f"k=({incoming},1,0), interior norm^2/K^6={interior:.8f}")
    earlier, _ = sliced_norms((257, 1), 8)
    later, _ = sliced_norms((2049, 1), 8)
    growth = later[0] / sqrt(2049**2 + 1)**6 - earlier[0] / sqrt(257**2 + 1)**6
    np.testing.assert_allclose(growth / np.log(2049 / 257), expected_log_coefficient, rtol=0.018)
    print(f"Full ellipsoids give a logarithmic slope {growth / np.log(2049 / 257):.8f}.")


if __name__ == "__main__":
    check_complete_small_ellipsoids()
    check_fixed_cross_products()
    check_directional_sums()
    check_logarithmic_family()
