#!/usr/bin/env python3
"""Replay the arithmetic for shrinking boxes of the native two-clock flow."""

import json
from fractions import Fraction
from hashlib import sha256
from math import gcd, isqrt, prod
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx


HERE = Path(__file__).resolve().parent
ORDINAL = "ch39-actual-resonance-ordinal-bound"
CROSSING = "ch39-adjacent-pair-fixed-scale-actual-zero-unification-test"
SOURCES = {
    f"{CROSSING}.md": "91be241919249cb0875d6c6a1aff46f6f418ce56c9a73d23ee3543311ebf39ff",
    f"{CROSSING}.py": "57206dc38c2cb87320a221101c19550680a1054c374e827ef1b48709434d4957",
    f"{ORDINAL}.md": "c2c1b5369b18a422e60276a7698ebf65db80a0dcb774df467f8f10a227c56132",
    f"{ORDINAL}.py": "15e3fc71c76bf3e27ec06b6877bf3b6ec125cfcfeb2c06bc9e2a4fb1f69e9f59",
    "ch39-rh-uniform-smooth-clock-geometry.md":
        "0a41b47cbbf6e4c4ec263444a88e0f326f40ab64ce29da218611895636ce8f46",
    "ch39-actual-zero-native-gauge-threshold-resonance-density.md":
        "ad397a0a0b8b2a3b679e1422fd3d63c9f601c2f388fc84d91c5c124aece4ead2",
    "ch39-actual-zero-heat-spectrum-collision-law.md":
        "0b1f72f106bb30c8b346d68f545d2466ae84397747dbdcec71fcdfd046807a1f",
    "ch39-actual-ordinal-cover-of-unknown-fixed-scale-phase.md":
        "90c4b6298690ec037ad9e2c1d62095525972503e83607afe883f635a9c139706",
}
DENOMINATOR = 867
NORM_EXPONENT = 230
COVER_EXPONENT = 6 * NORM_EXPONENT + 1
HEIGHT_THRESHOLD_LOG = 32
ZERO_WINDOW_CONSTANT = 16


def rational_ball(value):
    value = Fraction(value)
    return arb(value.numerator) / value.denominator


def integer_floor(value):
    return int(value.floor().unique_fmpz())


def check_clocks(chords):
    numerators = tuple(DENOMINATOR - chord // 2 for chord in chords)
    assert numerators == (745, 505, 465)
    assert all(chord % 2 == 0 for chord in chords)
    roots_squared = tuple(a*a - DENOMINATOR**2 for a in numerators)
    assert roots_squared == (-196664, -496664, -535464)
    basis_squared = tuple(prod(value for i, value in enumerate(roots_squared)
                               if mask & (1 << i)) for mask in range(8))
    assert all(a < 0 or isqrt(a)**2 != a for a in basis_squared[1:])
    assert all(Fraction(2*a, DENOMINATOR).denominator != 1 for a in numerators)
    angles = [rational_ball(Fraction(a, DENOMINATOR)).acos() for a in numerators]
    two_pi = 2 * arb.pi()
    s1, s2 = [(angle - angles[0]) / two_pi for angle in angles[1:]]
    for speed in (s1, s2):
        assert rational_ball(Fraction(1, 20)) < speed < rational_ball(Fraction(3, 40))
    ratio = s2 / s1
    assert 1 < ratio < 2
    assert 0 < angles[1] - angles[0] < 1
    assert 32 * arb(DENOMINATOR).log() + 7 * arb(2).log() < NORM_EXPONENT
    return numerators, basis_squared, s1, s2, ratio


def convergents(ratio, q_limit):
    p_prev, q_prev, p, q = 0, 1, 1, 0
    tail = ratio
    while True:
        digit = integer_floor(tail)
        tail = 1 / (tail - digit)
        p_prev, p = p, digit*p + p_prev
        q_prev, q = q, digit*q + q_prev
        assert abs(p*q_prev - p_prev*q) == 1
        assert q <= p <= 2*q
        assert 0 < abs(q*ratio - p) < rational_ball(Fraction(1, q))
        yield p, q
        if q > q_limit:
            return


def check_sample_norm(numerators, basis_squared, ratio, s1, samples):
    # Basis indexed by subsets of the three integral quadratic radicals.
    def multiply(left, right):
        result = [0] * 8
        for i, a in enumerate(left):
            for j, b in enumerate(right):
                result[i ^ j] += a * b * basis_squared[i & j]
        return result

    one = [1] + [0] * 7
    radicals = [acb(0, arb(-basis_squared[1 << i]).sqrt()) for i in range(3)]
    embeddings = [
        prod((root for i, root in enumerate(radicals) if mask & (1 << i)), start=acb(1))
        for mask in range(8)
    ]
    checked_norms = []
    for p, q in samples:
        powers = (q - p, p, -q)
        denominator = DENOMINATOR ** sum(map(abs, powers))
        numerator = one
        for i, (a, exponent) in enumerate(zip(numerators, powers, strict=True)):
            factor = one.copy()
            factor[0] = a
            factor[1 << i] = 1 if exponent >= 0 else -1
            for _ in range(abs(exponent)):
                numerator = multiply(numerator, factor)
        difference = [-a for a in numerator]
        difference[0] += denominator

        norm = difference
        for i in range(3):
            conjugate = [-a if mask & (1 << i) else a for mask, a in enumerate(norm)]
            norm = multiply(norm, conjugate)
        assert norm[0] > 0 and norm[1:] == [0] * 7
        assert norm[0] <= (2 * denominator)**8

        modulus = abs(sum((a * v for a, v in zip(difference, embeddings, strict=True)),
                          acb(0))) / denominator
        angle_error = 2 * arb.pi() * s1 * abs(q*ratio - p)
        assert modulus.overlaps(2 * (angle_error / 2).sin())
        assert rational_ball(Fraction(1, 2**7 * denominator**8)) < modulus
        assert modulus < angle_error < abs(q*ratio - p)
        checked_norms.append([p, q, norm[0].bit_length()])
    return checked_norms


def circle_distance(value):
    return abs(value - integer_floor(value + rational_ball(Fraction(1, 2))))


def check_boxes(s1, s2, ratio, fractions, radii):
    tests = (
        ((Fraction(1, 4), Fraction(1, 5)), (Fraction(1, 3), Fraction(1, 2))),
        ((Fraction(7, 8), Fraction(11, 13)), (Fraction(1, 300), Fraction(1, 2))),
        ((Fraction(1, 1000), Fraction(2, 5)), (Fraction(999, 1000), Fraction(1, 400))),
    )
    results = []
    for delta in radii:
        limit = 6 / delta
        index = next(i for i, (_, q) in enumerate(fractions) if q > limit)
        p, q = fractions[index]
        prev_p, prev_q = fractions[index - 1]
        assert prev_q <= limit < q and gcd(p, q) == gcd(q - p, q) == 1
        previous_error = abs(prev_q * ratio - prev_p)
        assert (-arb(NORM_EXPONENT) * prev_q).exp() < previous_error
        assert previous_error < rational_ball(Fraction(1, q))
        assert Fraction(3, 2*q) < delta / 4
        assert Fraction(3, 40) * 4 * delta == 3 * delta / 10
        assert arb(20*q + 2).log() < rational_ball(COVER_EXPONENT / delta)
        for velocity, numerator in ((s2, p), (s1 - s2, q - p)):
            inverse = pow(numerator, -1, q)
            assert numerator * inverse % q == 1
            for start, center in tests:
                u0, v0 = map(rational_ball, start)
                u, v = map(rational_ball, center)
                half_h = rational_ball(4 * delta)
                aligned_start = u - (u0 + s1 * 2*half_h)
                first = 2*half_h + (aligned_start - integer_floor(aligned_start)) / s1
                displacement = q * (v - v0 - velocity * first)
                nearest = integer_floor(displacement + rational_ball(Fraction(1, 2)))
                index = (nearest * inverse) % q
                hit = first + index / s1
                assert half_h < hit < 2*half_h + q / s1
                # The first axis is exactly centered at the section time.
                assert (u0 + s1 * hit - u).contains_integer()
                assert circle_distance(v0 + velocity * hit - v) < rational_ball(delta / 4)
                for t in (hit - half_h, hit + half_h):
                    assert 0 < t < 20*q + 2
                    assert circle_distance(u0 + s1*t - u) < rational_ball(delta)
                    assert circle_distance(v0 + velocity*t - v) < rational_ball(delta)
        results.append({"delta": str(delta), "p": p, "q": q, "previous_q": prev_q})
    return results


def check_zero_count_constants(s_constant):
    two_pi = 2 * arb.pi()
    assert two_pi < 7 and two_pi.log() < 2
    assert arb(2).log() < 1
    x = HEIGHT_THRESHOLD_LOG
    assert arb(x).log() > 0
    assert s_constant * (2 + Fraction(1, x)) + Fraction(1, 100) < 2
    assert Fraction(1, 75*2) < Fraction(1, 100)
    main = Fraction(x - 2, 7*x) * ZERO_WINDOW_CONSTANT
    assert main - 2 == Fraction(1, 7)


def main():
    if not __debug__:
        raise RuntimeError("Replay requires active assertions")
    ctx.prec, ctx.threads = 256, 1
    for name, digest in SOURCES.items():
        assert sha256((HERE / name).read_bytes()).hexdigest() == digest, name
    old = run_path(str(HERE / f"{ORDINAL}.py"))
    nums, basis_squared, s1, s2, ratio = check_clocks(old["CHORDS"])
    radii = tuple(Fraction(1, n) for n in (8, 100, 1000, 10**6))
    fractions = list(convergents(ratio, 6 / min(radii)))
    assert fractions[:5] == [(1, 1), (8, 7), (17, 15), (42, 37), (899, 792)]
    norms = check_sample_norm(nums, basis_squared, ratio, s1, fractions[:6])
    boxes = check_boxes(s1, s2, ratio, fractions, radii)
    check_zero_count_constants(old["S_CONSTANT"])
    print(json.dumps({
        "box_checks": boxes,
        "centers_and_initial_phases_per_radius_and_coordinates": 3,
        "coordinate_systems": ["x,y", "u,d"],
        "clock_speeds_turns": [s1.str(16), s2.str(16)],
        "compositum_degree": len(basis_squared),
        "norm_checks_p_q_numerator_bits": norms,
        "norm_exponent": NORM_EXPONENT,
        "cover_exponent": COVER_EXPONENT,
        "rh_zero_window_constant": ZERO_WINDOW_CONSTANT,
        "rh_zero_count_coefficient_margin": "1/7",
    }, sort_keys=True))


if __name__ == "__main__":
    main()
