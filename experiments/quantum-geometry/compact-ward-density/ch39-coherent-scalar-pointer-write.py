"""Independent controls for a coherent pointer write and its joint effects."""
from cmath import exp as complex_exp
from fractions import Fraction
from math import exp, fsum, pi, sin, sinh, sqrt
from pathlib import Path
from runpy import run_path


def integrate_position(function):
    count = 16000
    step = 24 / count
    return step * fsum(function(-12 + (i + 0.5)*step) for i in range(count))


def check_quadrature(number, real_probe, imaginary_probe):
    variance = real_probe**2 + imaginary_probe**2
    theta = 2*sqrt(number)*real_probe
    gamma = 2*sqrt(number)*imaginary_probe
    separation = theta/sqrt(variance)
    coherence = exp(-2*number)
    discrimination = sqrt(1-coherence**2)
    mean = exp(-variance/2)*sin(theta)
    off_diagonal = coherence*exp(-variance/2)*sinh(gamma)

    def density(position):
        return exp(-position**2/2)/sqrt(2*pi)

    direct_mean = integrate_position(
        lambda x: density(x-separation)*sin(sqrt(variance)*x))
    direct_cross = integrate_position(
        lambda x: density(x)*exp(-separation**2/2)*sin(sqrt(variance)*x)
        * complex_exp(1j*gamma*x/sqrt(variance)).imag)
    assert abs(direct_mean-mean) < 4e-14
    assert abs(direct_cross-off_diagonal) < 4e-14
    u = mean/discrimination
    w = off_diagonal/discrimination
    assert u*u+w*w <= 1
    maximum = sqrt((1-u*u-w*w)/(1-u*u))
    assert abs(maximum-1) < 1e-13 if gamma == 0 else maximum < 1
    plus = sqrt((maximum+u)**2+w*w)
    minus = sqrt((maximum-u)**2+w*w)
    assert abs(plus+minus-2) < 5e-14
    optimum = sqrt(1-w*w)
    transverse = u*w/optimum
    joint_correlation = u/optimum
    for r in (-1, 1):
        for sign in (-1, 1):
            scalar = 1+r*sign*joint_correlation
            radius = sqrt((r*optimum+sign*u)**2 + (r*transverse+sign*w)**2)
            assert abs(scalar-radius) < 5e-14
    assert abs((discrimination*optimum)*joint_correlation - mean) < 5e-14
    return discrimination, u, w, maximum, optimum


def check_joint_boundary():
    eta = u = Fraction(3, 5)
    w = Fraction(16, 25)
    correlation = Fraction(9, 25)
    assert (1-eta**2)*(1-u*u) == w*w
    for r in (-1, 1):
        for sign in (-1, 1):
            scalar = 1+r*sign*correlation
            norm_sq = (r*eta+sign*u)**2+w*w
            assert scalar > 0 and scalar**2 == norm_sq
    assert (1-(eta+Fraction(1, 100))**2)*(1-u*u) < w*w
    print("Exact rational four-effect boundary and stricter incompatible contrast passed.")


def check_source_profile():
    base = run_path(str(Path(__file__).with_name("ch39-radial-scalar-ward-packet.py")))
    bump = base["bump"]
    for time in (Fraction(7, 4), Fraction(15, 8), Fraction(2)):
        assert 3-time < time
        for index in range(26):
            radius = Fraction(index, 4)
            if radius > 3-time:
                assert bump(time-radius-2) == bump(time+radius-2) == 0
    # After the switching window the source profile is the unforced wave.
    assert bump(Fraction(5, 2)-2) == 1
    assert bump(Fraction(13, 2)-2) == 0
    print("Compact source support and unit outgoing plateau checked.")


def main():
    check_source_profile()
    check_joint_boundary()
    for number, real_probe, imaginary_probe in ((0.2, 0.8, 0.0), (0.2, 0.8, 0.45),
                                                 (0.6, 0.55, -0.7)):
        distance, u, w, maximum, optimum = check_quadrature(number, real_probe, imaginary_probe)
        print(f"N={number}, beta=({real_probe},{imaginary_probe}): "
              f"D={distance:.9f}, u={u:.9f}, w={w:.9f}, "
              f"axis contrast={maximum:.9f}, optimal contrast={optimum:.9f}.")
        if imaginary_probe == 0:
            assert abs(u-distance**2*u) > 0.01
            print(f"Sharp same-pointer correlation {u:.9f}, separate conditional-copy "
                  f"correlation {distance**2*u:.9f}.")


if __name__ == "__main__":
    main()
