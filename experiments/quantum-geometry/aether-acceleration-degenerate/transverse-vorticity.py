from fractions import Fraction as F


def check_transverse_mode(momentum_sq):
    shift_weight = momentum_sq / (momentum_sq + 2)
    rod_stiffness = momentum_sq / 4
    aether_stiffness = 3 * momentum_sq / 5
    auxiliary_stiffness = aether_stiffness + rod_stiffness - shift_weight
    assert auxiliary_stiffness == momentum_sq * (17 * momentum_sq + 14) / (20 * (momentum_sq + 2))
    assert auxiliary_stiffness > 0

    kinetic = shift_weight + shift_weight**2 / auxiliary_stiffness
    potential = rod_stiffness - rod_stiffness**2 / auxiliary_stiffness
    assert kinetic == 17 * momentum_sq / (17 * momentum_sq + 14) > 0
    assert potential == momentum_sq * (3 * momentum_sq + 1) / (17 * momentum_sq + 14) > 0
    squared_frequency = potential / kinetic
    assert squared_frequency == (3 * momentum_sq + 1) / 17

    q, q_dot, source = F(2, 3), F(-7, 5), F(3, 11)
    aether = (shift_weight * q_dot + rod_stiffness * q) / auxiliary_stiffness
    shift = 2 * (q_dot + aether) / (momentum_sq + 2)
    assert aether == (20 * q_dot + 5 * (momentum_sq + 2) * q) / (17 * momentum_sq + 14)
    assert shift == 2 * (17 * q_dot + 5 * q) / (17 * momentum_sq + 14)

    forced_aether = aether + source / auxiliary_stiffness
    assert (
        shift_weight * q_dot + rod_stiffness * q
        - auxiliary_stiffness * forced_aether + source
    ) == 0
    forced_auxiliary_action = (
        (shift_weight * q_dot + rod_stiffness * q + source) * forced_aether
        - auxiliary_stiffness * forced_aether**2 / 2
    )
    free_auxiliary_action = auxiliary_stiffness * aether**2 / 2
    assert forced_auxiliary_action - free_auxiliary_action == (
        source * aether + source**2 / (2 * auxiliary_stiffness)
    )

    velocity_readout = shift_weight / auxiliary_stiffness
    position_readout = rod_stiffness / auxiliary_stiffness
    aether_bracket = (position_readout**2 + velocity_readout**2 * squared_frequency) / kinetic
    assert aether_bracket == (25 + 150 / momentum_sq) / 289


def main():
    # Both sides have degree at most two in x, so three exact evaluations
    # prove the numerator cancellation in the vorticity multiplier.
    for momentum_sq in map(F, (0, 1, 2)):
        unreduced = 17 * 25 * (momentum_sq + 2)**2 + 400 * (3 * momentum_sq + 1)
        factored = (25 * momentum_sq + 150) * (17 * momentum_sq + 14)
        assert unreduced == factored

    for momentum_sq in (F(3, 4), F(1), F(5)):
        check_transverse_mode(momentum_sq)

    # At unit separation along axis one, multiply the Hessian of
    # the Newton kernel by pi to retain rational arithmetic.
    axial_tail_times_pi = F(150, 289) * F(2, 4)
    assert axial_tail_times_pi == F(75, 289)
    print("Transverse frequency squared: (3 k² + 1)/17.")
    print("Equal-time vorticity derivative multiplier: (25 k² + 150) P_T / 289.")
    print(f"Axial vorticity tail at unit separation: {axial_tail_times_pi}/pi.")


if __name__ == "__main__":
    main()
