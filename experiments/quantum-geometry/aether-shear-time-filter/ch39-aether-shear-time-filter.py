from fractions import Fraction as Q
from math import hypot, isclose, sqrt


AETHER_SPEED_SQUARED = Q(3, 5)
ROD_SPEED_SQUARED = Q(1, 4)
GAP = AETHER_SPEED_SQUARED - ROD_SPEED_SQUARED


def spectral_terms(beta, momentum):
    momentum_squared = momentum**2
    gyro_squared = beta * momentum_squared / (momentum_squared + 2 * beta)
    aether_potential = AETHER_SPEED_SQUARED * momentum_squared + beta / 8 - gyro_squared
    rod_potential = ROD_SPEED_SQUARED * momentum_squared + beta / 2
    trace = aether_potential + rod_potential + gyro_squared
    discriminant = hypot(
        aether_potential - rod_potential,
        sqrt(gyro_squared * (2 * (aether_potential + rod_potential) + gyro_squared)),
    )
    high_sq = (trace + discriminant) / 2
    low_sq = aether_potential * rod_potential / high_sq
    if aether_potential < rod_potential:
        high_residue = (high_sq - aether_potential) / discriminant
    else:
        high_residue = gyro_squared * high_sq / ((high_sq - rod_potential) * discriminant)
    low_residue = 1 - high_residue
    shear_scale = (momentum_squared + 2 * beta) / beta
    high_weight = shear_scale * high_residue / (2 * sqrt(high_sq))
    low_weight = shear_scale * low_residue / (2 * sqrt(low_sq))
    return (low_sq, high_sq), (low_weight, high_weight)


def main():
    # Linearize (A-lambda)(B-lambda)-g² lambda at beta=0, k=1.
    rod_shift = Q(1, 2) - ROD_SPEED_SQUARED / GAP
    aether_shift = -Q(7, 8) + AETHER_SPEED_SQUARED / GAP
    high_residue_slope = AETHER_SPEED_SQUARED / GAP**2
    assert (rod_shift, aether_shift, high_residue_slope) == (Q(-3, 14), Q(47, 56), Q(240, 49))

    # At k=M_P=1 the filter has Fourier multiplier -(omega²-1/4).
    filtered_limit = sqrt(AETHER_SPEED_SQUARED) / 2
    for beta in (1 / 64, 1 / 1024, 1 / 16384, 1 / 1048576):
        (low_sq, high_sq), (low_weight, high_weight) = spectral_terms(beta, 1)
        filtered = (
            low_weight * (low_sq - ROD_SPEED_SQUARED) ** 2
            + high_weight * (high_sq - ROD_SPEED_SQUARED) ** 2
        )
        print(f"beta={beta:.9f}  beta W_low={beta * low_weight:.8f}  filtered weight={filtered:.8f}")

    assert isclose((low_sq - ROD_SPEED_SQUARED) / beta, float(rod_shift), rel_tol=1e-5)
    assert isclose((high_sq - AETHER_SPEED_SQUARED) / beta, float(aether_shift), rel_tol=1e-5)
    assert isclose(filtered, filtered_limit, rel_tol=1e-5)
    for scaled_momentum in (1 / 2, 1, 2):
        (low_sq, high_sq), weights = spectral_terms(beta, sqrt(beta) * scaled_momentum)
        (test_low_sq, test_high_sq), test_weights = spectral_terms(beta / 4, sqrt(beta / 4) * scaled_momentum)
        assert isclose(test_low_sq / low_sq, 1 / 4, rel_tol=1e-12)
        assert isclose(test_high_sq / high_sq, 1 / 4, rel_tol=1e-12)
        assert all(isclose(new / old, 2, rel_tol=1e-12) for new, old in zip(test_weights, weights))


if __name__ == "__main__":
    main()
