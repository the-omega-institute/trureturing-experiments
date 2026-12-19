"""Check the signed momentum constraint and symmetric radiation rarefactions."""

from decimal import Decimal, localcontext
from fractions import Fraction


def check_constraint():
    checks = 0
    for ell in (Fraction(1), Fraction(5, 4), Fraction(4), Fraction(22, 5)):
        for wave_scale in (Fraction(1, 3), Fraction(1), Fraction(9, 5)):
            for orientation in (-1, 1):
                # Only w' changes sign under reflection. The quotient v/w' is exact.
                v_per_slope = -wave_scale / (6 * ell)
                rest_energy = 3 / ell**2
                lorentz_squared = ell**3
                enthalpy = Fraction(4, 3) * rest_energy
                assert enthalpy * lorentz_squared * v_per_slope == -2 * wave_scale / 3
                assert orientation * v_per_slope * orientation < 0
                assert 1 - 1 / lorentz_squared == (ell**2 - 1 / ell) / ell**2
                checks += 3
    return checks


def check_fan():
    one = Decimal(1)
    sound = one / Decimal(3).sqrt()
    k = sound / (one + sound**2)
    tolerance = Decimal("1e-44")
    checks = 0

    def rapidity(velocity):
        return ((one + velocity) / (one - velocity)).ln() / 2

    for speed in map(Decimal, ("0.01", "0.2", "0.5", "0.99", "0.999999")):
        mu = rapidity(speed)
        left = (-speed - sound) / (one + sound * speed)
        right = -sound
        central = (-mu / k).exp()
        assert -one < left < right < 0
        assert 0 < central < one
        checks += 2
        for index in range(11):
            coordinate = left + (right - left) * index / 10
            velocity = (coordinate + sound) / (one + sound * coordinate)
            density = ((-mu - rapidity(velocity)) / k).exp()
            assert abs((velocity - sound) / (one - sound * velocity) - coordinate) < tolerance
            if index == 0:
                assert abs(velocity + speed) < tolerance
                assert abs(density - one) < tolerance
            if index == 10:
                assert abs(velocity) < tolerance
                assert abs(density - central) < tolerance

            # For the state F=(T^00, T^01, n*gamma) and flux
            # G=(T^01, T^11, n*gamma*v), verify G'=coordinate*F'.
            dv = (one - sound**2) / (one + sound * coordinate)**2
            gamma_squared = one / (one - velocity**2)
            gamma = gamma_squared.sqrt()
            d_gamma_squared = 2 * velocity * gamma_squared**2 * dv
            d_density = -density * gamma_squared * dv / k
            enthalpy = 4 * density / 3
            d_enthalpy = 4 * d_density / 3
            derivative = d_enthalpy * gamma_squared + enthalpy * d_gamma_squared
            d_energy = derivative - d_density / 3
            d_momentum = derivative * velocity + enthalpy * gamma_squared * dv
            d_stress = derivative * velocity**2 + 2 * enthalpy * gamma_squared * velocity * dv + d_density / 3
            number = (3 * density.ln() / 4).exp()
            d_number = 3 * number * d_density / (4 * density)
            d_current = d_number * gamma + number * d_gamma_squared / (2 * gamma)
            d_flux = d_current * velocity + number * gamma * dv
            for state, flux in ((d_energy, d_momentum), (d_momentum, d_stress), (d_current, d_flux)):
                assert abs(flux - coordinate * state) <= tolerance * (one + abs(state))
            checks += 4
        checks += 4
    return checks


if __name__ == "__main__":
    print(f"PASS {check_constraint()} exact momentum and constitutive checks")
    with localcontext() as context:
        context.prec = 65
        print(f"PASS {check_fan()} high-precision fan and conservation checks")
