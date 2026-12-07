"""Exact rational checks for the frozen-volume Pell transitions."""

from fractions import Fraction as F
from math import isqrt


# M_P^2 V_0 is set to one in the replay.
CLOCK_B = F(2, 63)
MASS_SQUARED = F(1, 2)


def sqrt_bounds(value):
    """Enclose a positive rational square root on a fixed rational lattice."""
    assert value > 0
    scale = 10**30
    lower = F(isqrt(value.numerator * scale**2 // value.denominator), scale)
    upper = lower + F(1, scale)
    assert lower**2 <= value < upper**2
    return lower, upper


def hamiltonian_entry_squared(scale, wave_number, daughter_squared):
    # The three factors are the tensor, the two covector oscillators,
    # and the Fourier derivative and mass coefficient.
    daughter_frequency_squared = scale**2 * daughter_squared
    tensor_frequency = 2 * scale * wave_number
    amplitude_squared = 1 / (4 * tensor_frequency * daughter_frequency_squared)
    coefficient = daughter_frequency_squared - F(1, 4) * (
        scale**2 * wave_number**2
    ) + MASS_SQUARED * scale**3
    assert coefficient > 0
    return amplitude_squared * coefficient**2


def check_exact_volume(scale, daughter_root, extra_energy, initial_root, final_root):
    daughter_squared = 1 + MASS_SQUARED * (scale - 1)
    assert daughter_root**2 == daughter_squared
    initial_energy = 4 * scale + extra_energy
    final_energy = 2 * scale * (1 + daughter_root) + extra_energy
    assert initial_root**2 == initial_energy
    assert final_root**2 == final_energy
    root_sum = final_root + initial_root

    energy_difference = final_energy - initial_energy
    assert energy_difference == 2 * scale * MASS_SQUARED * (scale - 1) / (1 + daughter_root)
    detuning_times_sqrt_b = energy_difference / root_sum
    assert detuning_times_sqrt_b == final_root - initial_root

    entry_squared = hamiltonian_entry_squared(scale, 1, daughter_squared)
    return detuning_times_sqrt_b, entry_squared / root_sum**2, entry_squared / energy_difference**2


def check_large_volume(scale, wave_number, extra_energy):
    delta = MASS_SQUARED * (scale - 1)
    daughter_squared = wave_number**2 + delta
    daughter_lower, daughter_upper = sqrt_bounds(daughter_squared)
    initial_lower, initial_upper = sqrt_bounds(4 * scale * wave_number + extra_energy)
    final_lower, _ = sqrt_bounds(2 * scale * (wave_number + daughter_lower) + extra_energy)
    _, final_upper = sqrt_bounds(2 * scale * (wave_number + daughter_upper) + extra_energy)
    sum_lower = initial_lower + final_lower
    sum_upper = initial_upper + final_upper

    # Compare the entire inferred interval to a rational tolerance around each limit.
    tolerance = F(1, 100_000)
    clock_limit_squared = F(567, 4096)
    entry_squared = hamiltonian_entry_squared(scale, wave_number, daughter_squared)
    assert (1 - tolerance) * clock_limit_squared < entry_squared / (CLOCK_B * sum_upper**2)
    assert entry_squared / (CLOCK_B * sum_lower**2) < (1 + tolerance) * clock_limit_squared

    scaled_detuning_numerator = 4 * scale**2 * delta**2 * wave_number**3
    scaled_detuning_limit = scale * delta**2 / (16 * CLOCK_B)
    divisor_lower = CLOCK_B * (wave_number + daughter_lower)**2 * sum_lower**2
    divisor_upper = CLOCK_B * (wave_number + daughter_upper)**2 * sum_upper**2
    assert (1 - tolerance) * scaled_detuning_limit < scaled_detuning_numerator / divisor_upper
    assert scaled_detuning_numerator / divisor_lower < (1 + tolerance) * scaled_detuning_limit

    divisor_growth_squared = entry_squared * (wave_number + daughter_lower)**2 / (2 * scale * delta)**2
    dressing_limit_squared = F(9, 128) / (scale * delta**2)
    assert divisor_growth_squared > (1 - tolerance) * wave_number**3 * dressing_limit_squared


def test():
    # The outputs are sqrt(b) Delta_G, b |(G_3)_fi|^2, and |(P_1)_fi|^2.
    assert check_exact_volume(
        F(1, 8), F(3, 4), F(2177, 4096), F(65, 64), F(63, 64)
    ) == (F(-1, 32), F(1, 1024), F(1))
    assert check_exact_volume(
        F(17, 8), F(5, 4), F(2313, 256), F(67, 16), F(69, 16)
    ) == (F(1, 8), F(361, 27200), F(361, 425))

    pell_x, pell_y = 1, 1
    for _ in range(10):
        pell_x, pell_y = 2 * pell_x + 3 * pell_y, pell_x + 2 * pell_y
        assert pell_x**2 - 3 * pell_y**2 == -2
    assert pell_y == 413403
    for scale in (F(1, 2), F(2)):
        check_large_volume(scale, pell_y, 3)
    print("Exact volume fixtures and large-Pell detuning, vertex and dressing bounds verified.")


if __name__ == "__main__":
    test()
