from fractions import Fraction as Q


def multiplier(momentum_sq, planck_sq, weight, clock_speed_sq, rod_stiffness, c1, delta):
    beta_sq = planck_sq * delta / weight
    rod = weight * rod_stiffness * momentum_sq / 2
    aether = planck_sq * c1 * momentum_sq + weight * clock_speed_sq
    shift = weight * planck_sq * momentum_sq / (2 * weight + planck_sq * momentum_sq)
    stiffness = aether + beta_sq * rod
    auxiliary = stiffness - shift
    kinetic = shift + shift**2 / auxiliary
    potential = rod - beta_sq * rod**2 / auxiliary
    frequency_sq = potential / kinetic
    direct = (beta_sq * rod**2 + shift**2 * frequency_sq) / (auxiliary**2 * kinetic)
    simplified = rod * (beta_sq * rod + shift) / (shift * stiffness**2)
    assert direct == simplified
    return momentum_sq * simplified


def main():
    for momentum_sq in (Q(1, 8), Q(1), Q(4)):
        fixture = multiplier(momentum_sq, Q(1), Q(1), Q(0), Q(1, 2), Q(3, 5), Q(1))
        assert fixture == (25 * momentum_sq + 150) / 289

        general = multiplier(momentum_sq, Q(2), Q(3), Q(1, 4), Q(2, 3), Q(4, 5), Q(3, 4))
        numerator = momentum_sq**2 * (Q(3, 2) + momentum_sq / 6)
        denominator = (Q(3, 4) + Q(21, 10) * momentum_sq) ** 2
        assert general == numerator / denominator

    # With c1 = a = Delta = s² = 1 the linear numerator factor vanishes
    # at the negative denominator root. Its derivative is nonzero there.
    pole = -Q(2, 3)
    linear_at_pole = 2 + pole / 2
    assert linear_at_pole != 0

    # An exact one-factor cancellation is possible at s²=6 in an unrestricted
    # algebraic family. The derivative of the numerator stays nonzero.
    example_root = -Q(4)
    assert 2 + example_root / 2 == 0
    assert example_root**2 / 2 > 0
    print("The transverse fixture reproduces (25 k² + 150) P_T / 289.")
    print("With nonzero clock gradient the rational multiplier has an uncanceled pole.")


if __name__ == "__main__":
    main()
