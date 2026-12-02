"""Replay the clock bounds, cubic B-spline tail and finite dyadic zero boxes."""

from fractions import Fraction
from hashlib import sha256
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx


HERE = Path(__file__).resolve().parent
CROSSING = "ch39-adjacent-pair-fixed-scale-actual-zero-unification-test.py"
SOURCES = {
    CROSSING: "57206dc38c2cb87320a221101c19550680a1054c374e827ef1b48709434d4957",
    "ch39-adjacent-pair-fixed-scale-actual-zero-unification-test.md":
        "91be241919249cb0875d6c6a1aff46f6f418ce56c9a73d23ee3543311ebf39ff",
    "ch39-actual-zero-native-gauge-threshold-resonance-density.md":
        "ad397a0a0b8b2a3b679e1422fd3d63c9f601c2f388fc84d91c5c124aece4ead2",
    "ch39-rh-uniform-smooth-clock-geometry.md":
        "0a41b47cbbf6e4c4ec263444a88e0f326f40ab64ce29da218611895636ce8f46",
}
FINITE_HITS = {
    16: (1, 4, ([], [])),
    32: (4, 14, ([8, 9, 13, 14], [9, 10])),
    64: (14, 42, ([], [15, 16])),
    128: (42, 111, ([55, 61, 62, 63, 64, 70, 71], [56, 57, 64, 65, 71])),
}


def check_norm_bounds(velocities):
    checked = 0
    for first, second in velocities:
        assert abs(first) + abs(second) < 2 * arb.pi()
        for k1 in range(-12, 13):
            for k2 in range(-12, 13):
                size = max(abs(k1), abs(k2))
                if size == 0:
                    continue
                # Each coordinate convention has the same bound on the
                # total absolute exponent of the three algebraic factors.
                assert abs(k1) + abs(k2) + abs(k1 + k2) <= 4 * size
                bound = arb(1) / (128 * 1734**(32 * size))
                assert bound < abs(k1 * first + k2 * second) < 2 * arb.pi() * size
                checked += 1
    print(f"clock norm: {checked} nonzero characters across both coordinate systems")


def check_fourier_tail():
    for radius, cutoff in ((Fraction(1, 2), 32), (Fraction(1, 4), 128),
                           (Fraction(1, 8), 512)):
        delta = arb(radius.numerator) / radius.denominator
        first_term = (delta / (4 * arb.pi()))**2
        partial = arb(1)
        for k in range(1, cutoff + 1):
            argument = delta * k / 4
            partial += 2 * (argument.sin() / argument)**4
        # Four uniforms have central density 4/3 before halving.
        actual_tail = arb(4) / 9 - first_term * partial**2
        one_dimensional_sum = 1 + 32 / (3 * delta)
        one_dimensional_tail = 512 / (3 * delta**4 * cutoff**3)
        majorant = 2 * first_term * one_dimensional_sum * one_dimensional_tail
        assert 0 < actual_tail < majorant < arb(4) / 9
        print(f"Fourier tail: delta={radius}, K={cutoff}, 0 < tail < majorant < 4/9")


def guarded_count(height):
    epsilon = arb(1) / 2**40
    below = (arb(height) - epsilon).zeta_nzeros().unique_fmpz()
    above = (arb(height) + epsilon).zeta_nzeros().unique_fmpz()
    assert below is not None and below == above
    return int(below)


def angular_distance(angle, period):
    turn = ((angle + period / 2) / period).floor().unique_fmpz()
    assert turn is not None
    return abs(angle - int(turn) * period)


def check_zero_boxes(velocity):
    pi = arb.pi()
    centers = ((arb(0), pi), (pi / 2, pi))
    counts = {height: guarded_count(height) for height in (*FINITE_HITS, 256)}
    for height, (expected_start, expected_end, expected_hits) in FINITE_HITS.items():
        start, end = counts[height], counts[2 * height]
        assert (start, end) == (expected_start, expected_end)
        radius = 2 / arb(height).log().sqrt()
        hits = ([], [])
        previous = arb(height)
        for index in range(start + 1, end + 1):
            zero = acb.zeta_zero(index)
            assert zero.real == arb(1) / 2
            ordinate = zero.imag
            assert previous < ordinate < 2 * height
            previous = ordinate
            for center, inside in zip(centers, hits, strict=True):
                distances = [angular_distance(ordinate * speed - coordinate, 2 * pi)
                             for speed, coordinate in zip(velocity, center, strict=True)]
                assert all(distance < radius or radius < distance for distance in distances)
                if all(distance < radius for distance in distances):
                    inside.append(index)
        assert hits == expected_hits
        print(f"({height},{2 * height}]: N={end - start}, hits={hits}")


def main():
    if not __debug__:
        raise SystemExit("Replay requires Python assertions")
    for name, digest in SOURCES.items():
        assert sha256((HERE / name).read_bytes()).hexdigest() == digest, name
    ctx.prec = 192
    ctx.threads = 1
    run_path(str(HERE / CROSSING))["check_clock_frequencies"]()
    theta0, theta1, theta2 = ((1 - arb(chord) / 1734).acos() for chord in (244, 724, 804))
    original = (theta1 - theta0, theta2 - theta0)
    adjacent = (theta1 - theta0, theta1 - theta2)
    check_norm_bounds((original, adjacent))
    check_fourier_tail()
    check_zero_boxes(adjacent)


if __name__ == "__main__":
    main()
