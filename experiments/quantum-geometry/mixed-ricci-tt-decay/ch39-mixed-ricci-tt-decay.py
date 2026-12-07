"""Exact angular and polarization checks for the canonical TT decay."""

from fractions import Fraction as F


def dot(left, right):
    return sum(a * b for a, b in zip(left, right))


def angular_moment(power):
    """Integral of u**power (1-u**2)**2 on [-1, 1]."""
    if power % 2:
        return F(0)
    return 2 * (F(1, power + 1) - F(2, power + 3) + F(1, power + 5))


def main():
    heavy, light, energy, momentum = F(3), F(2), F(5), F(4)
    delta = heavy**2 - light**2
    beta = momentum / energy
    assert energy**2 - momentum**2 == heavy**2
    # Rational direction and screen basis for one polarization check.
    direction, first, second = (F(3, 5), 0, F(4, 5)), (F(4, 5), 0, F(-3, 5)), (0, 1, 0)
    incoming = (0, 0, momentum)
    assert dot(direction, first) == dot(direction, second) == 0
    assert dot(direction, direction) == dot(first, first) == dot(second, second) == 1
    px, py = dot(incoming, first), dot(incoming, second)
    polarization_sum = ((px**2 - py**2)**2 + 4 * px**2 * py**2) / 2
    assert polarization_sum == (momentum**2 - dot(incoming, direction)**2)**2 / 2

    for rest_cosine in map(F, (-1, F(-1, 2), 0, F(2, 3), 1)):
        clock_cosine = (rest_cosine + beta) / (1 + beta * rest_cosine)
        jacobian = (1 - beta**2) / (1 + beta * rest_cosine)**2
        assert (1 - clock_cosine**2)**2 * jacobian / (energy - momentum * clock_cosine)**6 == (
            (1 - rest_cosine**2)**2 / heavy**6
        )
        wave = delta / (2 * (energy - momentum * clock_cosine))
        assert wave == delta * (energy + momentum * rest_cosine) / (2 * heavy**2)
        assert energy - wave > 0
        assert (energy - wave)**2 - (
            momentum**2 + wave**2 - 2 * momentum * wave * clock_cosine
        ) == light**2

    integral = angular_moment(0)
    assert integral == F(16, 15) and angular_moment(2) / integral == F(1, 7)
    rate_times_pi = momentum**4 * delta**5 * integral / (4096 * energy * heavy**6)
    mean = delta * energy / (2 * heavy**2)
    variance = (delta * momentum / (2 * heavy**2))**2 / 7
    assert rate_times_pi == F(625, 10935)
    assert mean == F(25, 18) and variance == F(100, 567)
    # At u=0 the finite-mass vertex uses k=1/2 and |M_plus|²=2λ².
    transverse_wave = delta / (2 * energy)
    assert transverse_wave == F(1, 2)
    assert transverse_wave**4 * momentum**4 / 8 == 2
    print(f"Canonical TT fixture: pi * Gamma / lambda^2 = {rate_times_pi}.")
    print(f"Conditioned graviton energy: mean {mean}, variance {variance}.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run this replay with Python assertions enabled.")
    main()
