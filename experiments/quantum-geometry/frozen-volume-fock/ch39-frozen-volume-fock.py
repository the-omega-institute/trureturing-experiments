"""Exact arithmetic checks for frozen-volume Bogoliubov comparisons."""

from fractions import Fraction as F
from itertools import product


def beta_squares(root_width_ratio, width_product, scale, shear):
    """Return the squares of the real and imaginary parts of beta."""
    direct = scale * root_width_ratio
    inverse = 1 / direct
    return (direct - inverse)**2 / 4, shear**2 / (4 * width_product)


def check_cube_counts():
    for cutoff in range(1, 6):
        lattice = range(-cutoff, cutoff + 1)
        waves = {n for n in product(lattice, repeat=3) if n != (0, 0, 0)}
        wave_count = (2 * cutoff + 1)**3 - 1
        assert len(waves) == wave_count
        assert sum(max(map(abs, wave)) == cutoff for wave in waves) == 24 * cutoff**2 + 2

        pair_representatives = {wave for wave in waves if wave > (0, 0, 0)}
        assert 2 * len(pair_representatives) == wave_count
        # Two real oscillators per pair for each of two tensor polarizations.
        real_oscillators = 4 * len(pair_representatives)
        assert real_oscillators == 2 * wave_count
        alpha = (F(2) + F(1, 2)) / 2
        beta_squared = F(9, 16)
        assert alpha**2 - beta_squared == 1
        fidelity = alpha**(-real_oscillators)
        assert fidelity == F(4, 5)**(2 * wave_count)
        expected_particles = real_oscillators * beta_squared
        assert expected_particles == F(9, 8) * wave_count


def check_scale_and_shear():
    # Tensor with a_0=0, a_1=log 2 and widths 1, 4 in chosen units.
    assert beta_squares(F(2), F(4), F(1), F(0)) == (F(9, 16), F(0))
    assert beta_squares(F(2), F(4), F(1, 2), F(0)) == (F(0), F(0))
    assert beta_squares(F(2), F(4), F(1, 2), F(2)) == (F(0), F(1, 4))

    # Covector at c^2 |k|^2=1, M^2=123/133 on the same volumes.
    # Widths are 16/sqrt(133) and 25/sqrt(133).
    mass_squared = F(123, 133)
    width0_squared = 1 + mass_squared
    width1_squared = 1 + 4 * mass_squared
    assert width0_squared == F(256, 133)
    assert width1_squared == F(625, 133)
    assert width1_squared / width0_squared == F(5, 4)**4
    assert width0_squared * width1_squared == F(400, 133)**2
    assert beta_squares(F(5, 4), F(400, 133), F(1), F(0)) == (F(81, 1600), F(0))
    assert beta_squares(F(5, 4), F(400, 133), F(1), F(2)) == (F(81, 1600), F(133, 400))

    # Without radicals, check the k^-4 comparison for the covector
    # using lower/upper block bounds on the width product and sum.
    for dyadic_wave in (1, 2, 4, 8, 16):
        spatial_term = F(dyadic_wave**2, 4)
        delta = 3 * mass_squared
        lower = delta**2 / (16 * (spatial_term + 4 * mass_squared)**2)
        upper = delta**2 / (16 * spatial_term**2)
        assert 0 < lower < upper
        next_upper = delta**2 / (16 * (4 * spatial_term)**2)
        assert next_upper == upper / 16

    # At a=0 and a=log 2, the respective required positive scales
    # are 1/2 (tensor) and 1 (covector), from their UV width ratios.
    tensor_root_ratio, covector_limit_ratio = F(2), F(1)
    assert 1 / tensor_root_ratio != 1 / covector_limit_ratio


if __name__ == "__main__":
    check_cube_counts()
    check_scale_and_shear()
    print("Frozen-width, shear, signed pair counts and exact cutoff overlap verified.")
