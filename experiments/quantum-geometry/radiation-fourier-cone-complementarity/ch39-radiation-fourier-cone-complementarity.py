#!/usr/bin/env python3
"""Replay the Fourier cone weights exactly after factoring out powers of pi."""

from fractions import Fraction


def interval_polynomial_integral(lower, upper):
    """Integrate 1 + tau^2 on a spectral time interval."""
    return upper - lower + (upper**3 - lower**3) / 3


def main():
    for momentum in (Fraction(1, 3), Fraction(1), Fraction(5, 2), Fraction(7)):
        # The angular substitution gives density (2*pi/momentum) in dr db.
        for time in (momentum / 2, momentum + 1, momentum + 5):
            if time < momentum:
                length = 0
            else:
                length = (time + momentum) / 2 - (time - momentum) / 2
            expected_density_over_pi = 2 if time > momentum else 0
            assert 2 * length / momentum == expected_density_over_pi

        end = momentum + 2
        spacelike = interval_polynomial_integral(-momentum, momentum)
        future_timelike = interval_polynomial_integral(momentum, end)
        spacetime_mass = interval_polynomial_integral(-end, end) / 2**4
        # Physical mass is spacetime_mass/pi^4. The squared pair norm
        # is pair_norm/pi^5, and the squared ray norms are ray_norm/pi^3.
        pair_norm = 2 * future_timelike / (4 * 2**6)
        bare_ray_norm = spacelike / (2**4 * momentum)
        filtered_ray_norm = momentum * bare_ray_norm
        assert 16 * pair_norm + filtered_ray_norm == spacetime_mass
        assert 16 * pair_norm == 2 * future_timelike / 2**4
        assert bare_ray_norm == spacelike / (2**4 * momentum)

        # These values bound the H^-1/2 weight on each cone, including
        # momentum below one, where the unfiltered ray weight exceeds one.
        sample_times = (momentum / 4, 2 * momentum)
        for time in sample_times:
            upper = 1 / momentum if time < momentum else Fraction(1)
            assert upper**2 >= 1 / (1 + time**2 + momentum**2)

    print("Pair density 2*pi and normalized ray weight pi/|q| agree.")
    print("Filtered cone masses add exactly on all rational fixtures.")


if __name__ == "__main__":
    main()
