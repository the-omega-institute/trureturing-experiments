"""Finite replay for reciprocal-logarithmic RH dyadic phase boxes."""

from fractions import Fraction
from hashlib import sha256
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx


HERE = Path(__file__).resolve().parent
DYADIC = "ch39-rh-dyadic-zero-box-logarithmic-gauge-accuracy"
CROSSING = "ch39-adjacent-pair-fixed-scale-actual-zero-unification-test"
SOURCES = {
    DYADIC + ".md":
        "73341a86d5125ba81821e77313bd117936af9cb1792bf72147c5e98217ebad03",
    DYADIC + ".py":
        "ff82b3520306a19e61f82f6c69b404e6c6fce1db248051be4d475e0b3b3c4123",
    CROSSING + ".py":
        "57206dc38c2cb87320a221101c19550680a1054c374e827ef1b48709434d4957",
    CROSSING + ".md":
        "91be241919249cb0875d6c6a1aff46f6f418ce56c9a73d23ee3543311ebf39ff",
    "ch39-landau-ordinate-density-correction.md":
        "274efa3ad61feb9694599b56a16c42e2847e44594d241e657f875d20144d5823",
}


def ball(value):
    return arb(value.numerator) / value.denominator


def fejer_error(argument, cutoff):
    """F_K(t)/(2(K+1)), with F_K the Fejer kernel of mean one."""
    if argument % 1 == 0:
        return arb(1) / 2
    t = arb.pi() * ball(argument)
    size = cutoff + 1
    return ((size * t).sin() / (size * t.sin()))**2 / 2


def interval_polynomials(cutoff):
    """Centered arc of normalized length 4/K, positive Fourier indices."""
    length = arb(4) / cutoff
    size = cutoff + 1
    majorant = [length + arb(1) / size]
    minorant = [length - arb(1) / size]
    for h in range(1, size):
        fraction = arb(h) / size
        angle = arb.pi() * fraction
        taper = angle * (1 - fraction) * angle.cos() / angle.sin() + fraction
        assert 0 < taper < 1
        edge = arb.pi() * h * length
        approximation = taper * edge.sin() / (arb.pi() * h)
        error = (1 - fraction) * edge.cos() / size
        majorant.append(approximation + error)
        minorant.append(approximation - error)
    return majorant, minorant


def evaluate(coefficients, argument):
    angle = 2 * arb.pi() * ball(argument)
    return coefficients[0] + 2 * sum(
        coefficient * (h * angle).cos()
        for h, coefficient in enumerate(coefficients[1:], 1)
    )


def centered_distance(argument):
    return abs((argument + Fraction(1, 2)) % 1 - Fraction(1, 2))


def interval_samples(cutoff, center, majorant, minorant):
    radius = Fraction(2, cutoff)
    target = 2 * radius
    # Include inner endpoints, strict target endpoints and the periodic join.
    points = [Fraction(i, 43) for i in range(43)]
    points += [center - radius, center + radius, center - target, center + target]
    samples = []
    for point in points:
        argument = point - center
        distance = centered_distance(argument)
        indicator = (Fraction(1) if distance < radius else
                     Fraction(1, 2) if distance == radius else Fraction(0))
        upper = evaluate(majorant, argument)
        lower = evaluate(minorant, argument)
        error = fejer_error(argument - radius, cutoff) + fejer_error(
            argument + radius, cutoff)
        assert (upper - lower).overlaps(2 * error)
        assert lower < ball(indicator) < upper
        assert 0 < upper
        samples.append((upper, lower, distance < target))
    return samples


def check_minorant():
    for cutoff in (12, 24, 48):
        majorant, minorant = interval_polynomials(cutoff)
        difference = [upper - lower for upper, lower in zip(majorant, minorant)]
        mean = majorant[0]**2 - 2 * majorant[0] * difference[0]
        assert arb(5) / cutoff**2 < mean
        for h in range(cutoff + 1):
            assert h == 0 or abs(majorant[h]) < majorant[0]
            assert h == 0 or abs(difference[h]) < difference[0]
            for j in range(cutoff + 1):
                coefficient = (majorant[h] * majorant[j]
                               - difference[h] * majorant[j]
                               - majorant[h] * difference[j])
                assert abs(coefficient) < arb(45) / cutoff**2
        first = interval_samples(cutoff, Fraction(0), majorant, minorant)
        second = interval_samples(cutoff, Fraction(15, 16), majorant, minorant)
        for upper1, lower1, inside1 in first:
            for upper2, lower2, inside2 in second:
                polynomial = lower1 * upper2 + upper1 * lower2 - upper1 * upper2
                assert polynomial < int(inside1 and inside2)
        print(f"Vaaler box K={cutoff}: K^2 mean > 5, all coefficients < 45/K^2, "
              f"{len(first) * len(second)} sampled inequalities")


def strip_bound(first):
    return 8 / arb(1).exp() / (1 - (-first / 4).exp())


def check_strips(velocities):
    for name, (first, second) in zip(("x,y", "u,d"), velocities):
        assert first > 0
        bound = strip_bound(first)
        assert bound < 64
        for cutoff in (12, 24, 48):
            total = arb(0)
            for k2 in range(-cutoff, cutoff + 1):
                row = arb(0)
                for k1 in range(-cutoff, cutoff + 1):
                    frequency = abs(k1 * first + k2 * second)
                    row += frequency * (-frequency / 2).exp()
                assert row < bound
                total += row
            assert total < (2 * cutoff + 1) * bound
            print(f"strip {name}, K={cutoff}: all {2 * cutoff + 1} rows bounded")


def check_cutoffs():
    maximum_kappa = 1 / (128 * arb(1734).log())
    assert 2 * arb.pi() * maximum_kappa < arb(1) / 4
    for logarithm in (4096, 16384, 65536):
        cutoff = int((maximum_kappa * logarithm).floor().unique_fmpz())
        assert 32 * cutoff * arb(1734).log() < arb(logarithm) / 4
        assert 2 * arb.pi() * cutoff < arb(logarithm) / 4
        # The two normalized remainder rates before their big-O constants.
        remainder = logarithm * (-arb(7) * logarithm / 8).exp()
        remainder += (-arb(3) * logarithm / 4).exp()
        assert remainder < 1 / arb(logarithm)**3
        print(f"frequency cutoff L={logarithm}, K={cutoff}: both T^1/4 bounds")
    assert Fraction(135, 108) == Fraction(5, 4)
    assert 5 - 2 * Fraction(5, 4) == Fraction(5, 2)


def check_finite_zeros(velocities, previous_replay):
    """Small windows at an illustrative radius 2/log T, in radians."""
    count = previous_replay["guarded_count"]
    distance = previous_replay["angular_distance"]
    pi = arb.pi()
    centers = ((arb(0), pi), (pi / 2, pi))
    heights = (16, 32, 64, 128, 256)
    counts = [count(height) for height in heights]
    for lower, upper, start, end in zip(heights, heights[1:], counts, counts[1:]):
        radius = 2 / arb(lower).log()
        hits = [[[], []], [[], []]]
        previous = arb(lower)
        for index in range(start + 1, end + 1):
            zero = acb.zeta_zero(index)
            assert zero.real == arb(1) / 2
            assert previous < zero.imag < upper
            previous = zero.imag
            for axis_hits, velocity in zip(hits, velocities):
                for indices, center in zip(axis_hits, centers):
                    distances = [distance(zero.imag * speed - coord, 2 * pi)
                                 for speed, coord in zip(velocity, center)]
                    assert all(d < radius or radius < d for d in distances)
                    if all(d < radius for d in distances):
                        indices.append(index)
        print(f"({lower},{upper}]: N={end-start}, (x,y)={hits[0]}, (u,d)={hits[1]}")


def main():
    if not __debug__:
        raise SystemExit("Replay requires Python assertions")
    for name, digest in SOURCES.items():
        assert sha256((HERE / name).read_bytes()).hexdigest() == digest, name
    ctx.prec = 192
    ctx.threads = 1
    previous_replay = run_path(str(HERE / (DYADIC + ".py")))
    run_path(str(HERE / (CROSSING + ".py")))["check_clock_frequencies"]()
    theta0, theta1, theta2 = (
        (1 - arb(chord) / 1734).acos() for chord in (244, 724, 804)
    )
    velocities = ((theta1 - theta0, theta2 - theta0),
                  (theta1 - theta0, theta1 - theta2))
    previous_replay["check_norm_bounds"](velocities)
    check_minorant()
    check_strips(velocities)
    check_cutoffs()
    check_finite_zeros(velocities, previous_replay)


if __name__ == "__main__":
    main()
