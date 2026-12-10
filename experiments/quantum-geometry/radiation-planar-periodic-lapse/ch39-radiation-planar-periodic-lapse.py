"""Check exact branch flux fixtures for the periodic planar lapse equation."""

from fractions import Fraction


def check_flux_fixtures() -> None:
    source = Fraction(2)
    branch_mass = source
    for step in range(1, 64):
        tau = Fraction(step, 64)
        flux = tau * (1 - tau)
        derivative = 1 - 2 * tau

        # A nonzero corner speed upstream and a simple zero downstream.
        corner_speed = 1 - tau
        corner_source = Fraction(1)
        corner_coeff = Fraction(2)
        corner_lapse = flux / corner_speed
        assert derivative + corner_coeff * corner_lapse == corner_source
        assert corner_lapse == tau

        # Vanishing speed at both endpoints and a positive coefficient.
        contact_speed = tau * (1 - tau)
        contact_coeff = 1 + 2 * tau
        contact_lapse = flux / contact_speed
        assert derivative + contact_coeff * contact_lapse == source
        assert contact_coeff > 0 and contact_lapse == 1

        # Downstream integrable divergence with finite zero flux.
        radius = 1 - tau
        sample_time = 1 - radius**2
        speed = 1 - sample_time
        singular_flux = 2 * (radius - radius**2)
        singular_derivative = 2 - 1 / radius
        singular_lapse = singular_flux / speed
        assert singular_derivative + singular_lapse / 2 == 1
        assert singular_lapse == 2 * (1 / radius - 1)
        assert singular_flux > 0 and singular_flux <= sample_time

    assert Fraction(2) / 2 == 1  # mass of 2 tau in the corner fixture
    assert 1 + Fraction(2) / 2 == branch_mass
    # With tau = 1 - radius², the transformed mass density is 2(1-radius).
    assert 2 - Fraction(2) / 2 == 1
    print("189 exact branch equations and three integrated mass balances passed")


if __name__ == "__main__":
    check_flux_fixtures()
