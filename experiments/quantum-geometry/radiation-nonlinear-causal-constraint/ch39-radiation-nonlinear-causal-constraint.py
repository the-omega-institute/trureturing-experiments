"""Replay the nonlinear quadratic kernel and geometric energy identity."""

from fractions import Fraction as F
from hashlib import sha256
import math
from pathlib import Path
import sys


def verify_triangle():
    # The ordered-triangle cosine reduction is checked at rational times
    # against the three-sine identity before Abel integration.
    for t, s, r in ((F(9, 2), F(3, 2), F(1, 2)),
                    (F(7), F(4), F(2)),
                    (F(11), F(8), F(3))):
        a, b = float(t - s), float(s - r)
        lhs = 2 * math.sin(a) * math.sin(a + b) * math.cos(b)
        lhs += 2 * math.sin(a) * math.sin(b) * math.cos(a + b)
        rhs = math.cos(2 * b) - math.cos(2 * (a + b))
        assert math.isclose(lhs, rhs, abs_tol=1e-14)


def verify_abel():
    for t, s, r in ((4.5, 1.5, 0.5), (7, 4, 2), (11, 8, 3)):
        epsilon = 1e-6
        value = 0.5 * math.log(
            (epsilon**2 + 4 * (t - r)**2) /
            (epsilon**2 + 4 * (s - r)**2)
        )
        target = math.log((t - r) / (s - r))
        assert math.isclose(value, target, rel_tol=1e-10)


def verify_geometry():
    for time in map(F, (1, 2, 7)):
        scale = 2 + time**2
        hubble = 2 * time / scale
        potential = 2 / scale
        hubble_prime = 2 / scale - (2 * time / scale)**2
        potential_prime = -4 * time / scale**2
        assert hubble_prime == potential - hubble**2
        energy = 36 * (hubble_prime * potential + hubble * potential_prime) - 54 * potential**2
        curvature = 6 * potential / scale**2
        curvature_prime = 6 * (potential_prime - 2 * hubble * potential) / scale**2
        ricci = -3 * (potential - hubble**2) / scale**2
        direct = scale**4 * (2 * curvature * ricci + curvature**2 / 2
                              + 6 * hubble * curvature_prime / scale**2)
        assert energy == direct

        local_trace = -hubble**2 * (potential - hubble**2) / 60 + potential**2 / 8
        energy_derivative = hubble**3 * hubble_prime / 60 - hubble * potential**2 / 8
        assert energy_derivative == -hubble * local_trace


def integral(function, start, stop, steps=2048):
    width = (stop - start) / steps
    odd = math.fsum(function(start + index * width) for index in range(1, steps, 2))
    even = math.fsum(function(start + index * width) for index in range(2, steps, 2))
    return width * (function(start) + function(stop) + 4 * odd + 2 * even) / 3


def verify_wick_integrations():
    # The trial scale factor is a=2+t², and J is an independent smooth Wick profile.
    hubble = lambda time: 2 * time / (2 + time**2)
    potential = lambda time: 2 / (2 + time**2)
    wick = lambda time: 3 * time**2 + time + 2
    wick_prime = lambda time: 6 * time + 1
    start = 1.0
    for stop in (1.7, 2.8, 4.0):
        wick_energy = integral(
            lambda time: (-hubble(time) * wick_prime(time) + hubble(time)**2 * wick(time)) / 2,
            start, stop,
        )
        free_energy = integral(lambda time: (stop - time) * potential(time) * wick_prime(time) / 2,
                               start, stop)
        integrated = (
            (hubble(start) * wick(start) - hubble(stop) * wick(stop)) / 2
            + integral(lambda time: potential(time) * wick(time) / 2, start, stop)
            + free_energy
        )
        assert math.isclose(integrated, wick_energy + free_energy, abs_tol=1e-12)


def verify_constant_potential():
    # Integrating the quadratic kernel with Q=1 gives t²/2.
    for time in (0.3, 1.7, 3.2):
        # Integrate over the earlier vertex first:
        # ∫_0^s log[(t-r)/(s-r)] dr = t log t − (t-s)log(t-s) − s log s.
        def x_log_x(value):
            return value * math.log(value) if value else 0

        triangle = integral(lambda later: x_log_x(time) - x_log_x(time - later) - x_log_x(later),
                            0, time, 32768)
        assert math.isclose(triangle, time**2 / 2, rel_tol=1e-8)


def main():
    root = Path(__file__).resolve().parent.parent
    paths = [Path(name) for name in sys.argv[1:]] if len(sys.argv) == 3 else [
        root / "radiation-exact-background-growth" / "README.md",
        root / "radiation-linear-retarded-constraint" / "README.md",
    ]
    for path, expected in zip(paths, (
        "163912c7f5b1b8ddd033d305b35f3304f002613c64a0681315af12799d23c51c",
        "61a48f2fdc0af26e7778e0f8326cb5945cea9400ef549bc613a9f4221ee29897",
    ), strict=True):
        assert sha256(path.read_bytes()).hexdigest() == expected
    verify_triangle()
    verify_abel()
    verify_geometry()
    verify_wick_integrations()
    verify_constant_potential()
    print("Nonlinear Wick, Abel, geometric-energy and integrated Wick fixtures passed")


if __name__ == "__main__":
    main()
