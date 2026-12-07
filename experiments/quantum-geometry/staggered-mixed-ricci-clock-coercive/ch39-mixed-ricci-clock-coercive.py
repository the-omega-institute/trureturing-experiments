"""Exact checks of the regularized flat lapse Hessian on plane-symmetric modes."""

from fractions import Fraction as F


def flat_hessian(k, trace, matter, curvature, lapse_gradient, regulator, masses):
    wave_square = k**2
    direct = (32 * regulator * wave_square**2 - 4 * curvature * wave_square) * trace**2
    direct += sum((wave_square + mass**2) * value**2 for mass, value in zip(masses, matter))
    if k == 0:
        assert trace == 0
        return direct

    # The trace force in the first lapse problem is 4c k² times the mode.
    derivative_force = 4 * curvature * wave_square * trace
    inverse_lapse = derivative_force / (4 * lapse_gradient * wave_square)
    response = 2 * inverse_lapse * derivative_force
    value = direct + response
    expected = (
        32 * regulator * wave_square**2
        + (8 * curvature**2 / lapse_gradient - 4 * curvature) * wave_square
    ) * trace**2
    expected += sum((wave_square + mass**2) * entry**2 for mass, entry in zip(masses, matter))
    assert value == expected
    return value


def main():
    c, f, g = F(3), F(3), F(1, 32)
    masses = F(3), F(2)
    for k in map(F, (0, 1, 4, 16, 64)):
        trace = F(2, 3) if k else F(0)
        matter = F(1, 5), F(-3, 4)
        value = flat_hessian(k, trace, matter, c, f, g, masses)
        norm = (1 + k**2 + k**4) * trace**2 + (1 + k**2) * sum(entry**2 for entry in matter)
        assert value >= norm > 0

    # The compact data have coefficient -15/2 before adding -g R².
    rayleigh = -F(15, 2) - 8 * g
    trace_momentum_square = 3 * (-9) * rayleigh
    assert rayleigh == -F(31, 4)
    assert trace_momentum_square == F(837, 4)
    # At unit curvature spike and coupling, the two matter gradients
    # get a negative coefficient in the zero-width limit.
    assert 2 - 4 * abs(F(1) * F(1)) == -2
    print("Exact flat coercivity holds on all sampled modes, including homogeneous massive matter.")
    print("Retuned trace-momentum square coefficient = 837/4.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run this replay with Python assertions enabled.")
    main()
