"""Replay the signed resolvent and the compact-source cancellation condition."""

from cmath import exp, log as complex_log
from hashlib import sha256
from math import exp as real_exp, log, pi, sin, sqrt
from pathlib import Path
import sys


def bisect_positive_root(mu, coupling):
    low, high = mu, 2 * mu
    while high**2 * log(high / mu) < coupling:
        high *= 2
    for _ in range(60):
        middle = (low + high) / 2
        if middle**2 * log(middle / mu) < coupling:
            low = middle
        else:
            high = middle
    return (low + high) / 2


def simpson(function, left, right, panels):
    step = (right - left) / panels
    total = function(left) + function(right)
    total += 4 * sum(function(left + j * step) for j in range(1, panels, 2))
    total += 2 * sum(function(left + j * step) for j in range(2, panels, 2))
    return total * step / 3


def verify_resolvent(mu, coupling, mass):
    mass_squared = mass**2
    residue = 2 / (1 + log(mass_squared / mu**2))

    def response(z):
        return 1 / (z * complex_log(z / mu**2) / 2 - coupling)

    def density(s):
        real_part = coupling + s * log(s / mu**2) / 2
        return (s / 2) / (real_part**2 + (pi * s / 2)**2)

    for s in (0.13, 1.0, 4.0, 19.0):
        upper_bank = response(complex(-s, 0.0))
        assert abs(upper_bank.imag - pi * density(s)) < 2e-15
    gap = 1e-6
    assert abs(gap * response(mass_squared + gap) - residue) < 1e-5

    # Integrate in log(s) to resolve the region near the end of the cut.
    for z in (0.8, 5.0, 2 + 3j, -1.7 + 2.3j):
        continuum = simpson(
            lambda y: density(real_exp(y)) * real_exp(y) / (z + real_exp(y)),
            -28,
            28,
            2800,
        )
        reconstructed = residue / (z - mass_squared) - continuum
        assert abs(reconstructed - response(z)) < 2e-10


def verify_mode_transform_and_moments(mass):
    for momentum in (mass / 3, mass, 1.2 * mass):
        squared_frequency = momentum**2 - mass**2
        laplace_variable = 2.5 * mass + 0.4j
        if squared_frequency > 1e-12:
            omega = sqrt(squared_frequency)
            wave = lambda t: sin(omega * t) / omega
        elif squared_frequency < -1e-12:
            growth = sqrt(-squared_frequency)
            wave = lambda t: (real_exp(growth * t) - real_exp(-growth * t)) / (2 * growth)
        else:
            wave = lambda t: t
        transformed = simpson(lambda t: exp(-laplace_variable * t) * wave(t), 0, 12, 6000)
        assert abs(transformed - 1 / (laplace_variable**2 + squared_frequency)) < 2e-9

    def bump(t):
        return t**4 * (1 - t)**4

    def bump_second(t):
        return 12 * t**2 * (1-t)**4 - 32 * t**3 * (1-t)**3 + 12 * t**4 * (1-t)**2

    # The compact fixture has vanishing boundary data and hence verifies the
    # integration by parts that cancels the unstable shell of the source.
    for momentum in (0.0, mass / 3, 0.8 * mass):
        growth = sqrt(mass**2 - momentum**2)
        compatible = simpson(
            lambda t: real_exp(-growth * t) * (bump_second(t) - growth**2 * bump(t)),
            0, 1, 1024,
        )
        spatial_derivative = simpson(
            lambda t: momentum * real_exp(-growth * t) * bump(t), 0, 1, 1024
        )
        assert abs(compatible) < 2e-11
        if momentum == 0:
            assert spatial_derivative == 0
        else:
            assert spatial_derivative > 1e-5


def main():
    root = Path(__file__).resolve().parent.parent
    source = Path(sys.argv[1]) if len(sys.argv) > 1 else root / "radiation-retarded-symbol" / "README.md"
    assert sha256(source.read_bytes()).hexdigest() == "ae5a8fa35ca25b00c56212fdaea61930b70169a81416f04a331d4f9d8df7e899"
    for mu, coupling in ((1.0, 2.0), (0.8, 3.0)):
        mass = bisect_positive_root(mu, coupling)
        verify_resolvent(mu, coupling, mass)
        verify_mode_transform_and_moments(mass)
    print("Signed Klein–Gordon spectral inverse and compact-source cancellation passed")


if __name__ == "__main__":
    main()
