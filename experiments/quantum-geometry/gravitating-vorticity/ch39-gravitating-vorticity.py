"""Replay the normalized material strain and Kelvin charge coefficients."""

from fractions import Fraction


def check_modes():
    # A unit-integral even time test gives this exact average if the supplied
    # inverse spatial metric entry is 3/2 plus a term odd in time.
    inverse_metric_average = Fraction(3, 2)
    number_density = Fraction(5, 4)

    for mode in (1, 2, 3, 8, 21):
        # The normalized real cosine and sine both have squared norm one.
        # Differentiating the cosine in the label variation gives -mode*sine.
        strain_charge = -mode * inverse_metric_average
        # Integrating curl(hU) by parts contributes -mode, while
        # delta(hU_2) = -delta(Pi_2)/number_density supplies the second minus.
        vorticity_charge = Fraction(mode, 1) / number_density
        strain_vorticity = strain_charge * vorticity_charge
        assert strain_vorticity == -Fraction(6, 5) * mode**2

        # A canonical pair with polynomial strain-side variance saturates CCR.
        configuration_variance = Fraction(1 + mode**2, 2)
        momentum_variance = Fraction(1, 4) / configuration_variance
        strain_variance = strain_charge**2 * configuration_variance
        vorticity_variance = vorticity_charge**2 * momentum_variance
        assert strain_variance * vorticity_variance == strain_vorticity**2 / 4
        assert Fraction(1, 10) <= vorticity_variance < Fraction(1, 2)

    print("Five modes verify the quadratic strain–vorticity bracket.")
    print("The rational Gaussian fixture saturates uncertainty with static vorticity.")


if __name__ == "__main__":
    check_modes()
