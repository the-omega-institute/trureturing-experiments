#!/usr/bin/env python3
"""Verify the fixed 19-site Gibbs comparisons at six numbered zeta zeros."""

from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import combinations, product
from math import isqrt
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx

HERE = Path(__file__).resolve().parent
CLOCK_REPLAY = (
    "ch39-native-clock-interference-stationarity.py",
    "bd5c4ac6d27869ad1fec45a76bceebbdc4a57990596fa81e2cd0fa5c0894d1af",
)
PRIME_REPLAY = (
    "ch39-two-clocks-prime-phases.py",
    "b9dc323da87b5e42e637e058197c735c73375d09d027bfd5f2a638010a5380ab",
)
M = 2 * 10**16  # GeV
CURVATURE_LOWER = "4.2566196"
CURVATURE_UPPER = "33.888472"
ENERGY_FLOOR = "5.10e48"  # GeV**4
MIRROR_EXCLUSIONS = {17407131733, 8533062591, 9246927185}
SURVIVOR = 11261467729


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def checked_source(name, digest):
    path = HERE / name
    require(sha256(path.read_bytes()).hexdigest() == digest, f"source digest: {name}")
    return run_path(str(path))


def shell_multiplicities():
    """Enumerate the integer octant shell and act by cyclic coordinate shift."""
    norm_squared = 3 * 17**2
    coordinates = range(isqrt(norm_squared) + 1)
    points = {
        (a, b, c) for a, b, c in product(coordinates, repeat=3)
        if a*a + b*b + c*c == norm_squared
    }
    lengths = Counter()
    while points:
        start = min(points)
        a, b, c = start
        orbit = {start, (b, c, a), (c, a, b)}
        require(orbit <= points, "cyclic action preserves the shell")
        lengths[len(orbit)] += 1
        points.difference_update(orbit)
    require(lengths == {1: 1, 3: 6}, "one fixed point and six cycles of length three")
    return (lengths[1] + lengths[3], lengths[3], lengths[3])


def partition(phase, angle, weights, pi, coupling):
    """Return the normalized trace and its angle derivative divided by the trace."""
    terms, derivative_terms = [], []
    amplitude = 2 * (pi * angle).sin() / coupling
    for j, multiplicity in enumerate(weights):
        argument = phase + 2*pi*j/3
        exponent = -amplitude * (argument + pi*angle).sin()
        term = multiplicity * exponent.exp()
        derivative = -2*pi/coupling * (argument + 2*pi*angle).sin()
        terms.append(term)
        derivative_terms.append(term * derivative)
    total = sum(terms)
    require(total > 0, "positive trace")
    return total / sum(weights), sum(derivative_terms) / total


def spectral_partition(phase, angle, weights, pi, coupling):
    """Evaluate the original complex expression as a check on the sine formula."""
    factor = (1 - acb(0, 2*pi*angle).exp()) / coupling
    eigenvalues = (acb(0, phase + 2*pi*j/3).exp() for j in range(3))
    return sum(weight * (-(z * factor).real).exp()
               for weight, z in zip(weights, eigenvalues, strict=True)) / sum(weights)


def witness_gauge_inputs(prime):
    outer, inner = (prime["load_source"](*source) for source in prime["SOURCES"])
    inputs = {n: (stop, cap) for _, stop, n, _, _, _, cap in inner["WITNESSES"]}
    inputs.update({n: (outer["STOP"], caps[-1]) for n, caps in outer["CERTIFIED_CAPS"].items()})
    require(len(inputs) == 6 and outer["KK"] == M, "six fixed gauge inputs and KK units")
    return outer["M0"], inputs


def main():
    ctx.prec, ctx.threads = 192, 1
    clock = checked_source(*CLOCK_REPLAY)
    prime = checked_source(*PRIME_REPLAY)
    m0, gauge_inputs = witness_gauge_inputs(prime)
    pi = arb.pi()
    coupling = arb(10**9) / M
    tau = coupling**2
    require(Fraction(10**9, M) == Fraction("5e-8"), "fixed coupling")
    weights = shell_multiplicities()
    require(weights == (7, 6, 6), "three permutation eigenvalue multiplicities")
    print(f"S_17 cyclic multiplicities={weights}, normalized trace divisor={sum(weights)}")

    theta244, theta724, theta804 = ((1 - arb(s)/1734).acos() for s in (244, 724, 804))
    first_speed = (theta724 - theta244) / (2*pi)
    difference_speed = (theta804 - theta724) / (2*pi)
    show = clock["strict_interval"]
    minimum_gap = None
    minimum_ordinal = None
    mirror_exclusions, angular_exclusions, survivors = set(), set(), set()
    for branch, n, k, gamma, u, d in clock["clock_inputs"](prime, first_speed, difference_speed):
        require(abs(d) < arb("9.35e-8"), f"interior of the gauge heat-tail window at {n}")
        phase = gamma * arb(2).log()
        actual, log_slope = partition(phase, d, weights, pi, coupling)
        reflected, _ = partition(phase, -d, weights, pi, coupling)
        require(actual.overlaps(spectral_partition(phase, d, weights, pi, coupling)),
                f"direct complex trace at {n}")
        require(reflected.overlaps(spectral_partition(phase, -d, weights, pi, coupling)),
                f"direct complex reflected trace at {n}")

        mirror = tau * (reflected/actual).log()
        required_curvature = tau * log_slope / d
        require(mirror > 0 or mirror < 0, f"strict mirror sign at {n}")
        if mirror > 0:
            mirror_exclusions.add(n)
        elif branch == "outer":
            require(required_curvature < arb("3.27") < arb(CURVATURE_LOWER),
                    f"fixed-phase angular stationarity exclusion at {n}")
            angular_exclusions.add(n)
        else:
            require(arb("20.114") < required_curvature < arb("20.116"),
                    f"surviving required averaged curvature at {n}")
            require(arb(CURVATURE_LOWER) < required_curvature < arb(CURVATURE_UPPER),
                    f"surviving required curvature lies inside the uniform bounds at {n}")
            survivors.add(n)

        s = 2 * abs((pi*d).sin()) / coupling
        optimum = (weights[0]*s.exp() + (weights[1]+weights[2])*(-s/2).exp()) / sum(weights)
        optimal_phase = (-pi/2 if d > 0 else pi/2) - pi*d
        require(optimum.overlaps(spectral_partition(optimal_phase, d, weights, pi, coupling)),
                f"direct complex optimal-phase trace at {n}")
        gap = tau * (optimum/actual).log() * M**4
        require(gap > arb(ENERGY_FLOOR), f"strict phase energy saving at {n}")
        if minimum_gap is None or gap < minimum_gap:
            minimum_gap, minimum_ordinal = gap, n
        else:
            require(gap > minimum_gap, f"strict ranking above current minimum at {n}")

        stop, cap = gauge_inputs[n]
        margin = Fraction("0.001") - Fraction(cap) - Fraction("4e-8")
        require(margin >= Fraction("0.000211516"), f"uniform gauge allowance at {n}")
        mu = m0 * arb(stop).exp()
        print(f"{branch} {n}: k={k}, u={show(u, 12)}, 1e9*d={show(10**9*d, 9)}")
        print(f"  1e15*[H(d)-H(-d)]={show(10**15*mirror, 8)} "
              f"required_F_prime_over_d={show(required_curvature, 6)}")
        print(f"  1e-48*phase_saving/GeV^4={show(gap/10**48, 6)} "
              f"t={stop}, mu/GeV={show(mu, 3)}, full-top Delta<{cap}")

    require(mirror_exclusions == MIRROR_EXCLUSIONS, "three strict mirror exclusions")
    require(angular_exclusions == {1665780304, 2852211511}, "two fixed-phase outer exclusions")
    require(survivors == {SURVIVOR}, "one candidate survives these necessary angular tests")
    require(minimum_ordinal == SURVIVOR and minimum_gap > arb(ENERGY_FLOOR),
            "strict common energy floor and minimizing ordinal")
    print(f"Minimum phase saving at {minimum_ordinal}: "
          f"1e-48*gap/GeV^4={show(minimum_gap/10**48, 6)}")


if __name__ == "__main__":
    main()
