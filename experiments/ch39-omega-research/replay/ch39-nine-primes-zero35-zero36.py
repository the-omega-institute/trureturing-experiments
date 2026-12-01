"""Certify zeros 35 and 36 with nine prime phases and Euler–Maclaurin."""

from argparse import ArgumentParser
from fractions import Fraction
from hashlib import sha256
from itertools import islice
import json
from math import comb, factorial
from pathlib import Path

from flint import acb, arb, ctx


CUTOFF = 26
PRIMES = (2, 3, 5, 7, 11, 13, 17, 19, 23)
SCALE = 2**36
CRITICAL = Fraction(1, 2)
COARSE = (
    (Fraction(223, 2), 40, 34),
    (Fraction(112), 40, 35),
    (Fraction(457, 4), 43, 35),
    (Fraction(229, 2), 43, 36),
)
CELLS = (
    (35, 7687968038661, 40, (-1, 1)),
    (36, 7856025761653, 43, (1, -1)),
)
GAUGE_BOXES = {
    35: (65536, ((22133, 22136), (21566, 21569))),
    36: (262144, ((130586, 130589), (133998, 134001))),
}
AXES = ("Re+", "Im+", "Re-", "Im-")
MAGNETIC_WITNESSES = (
    "8dae223e552259d5af9f3cc095f56845ca07f787c816ca1c07c8bc878f462c1d",
    "889417fd9b79780efb0d3029362ef4c5f7a8a5d60a7aba37b7902a889dae9db2",
    "624552534c331f2672dcd4884cc6b9ec09f6e895645e03055156fe0c9c6fc772",
    "93833fe4a0c5e733710f29f0eb46f13282acfc79244d34fde1e6115edf008d7b",
)


def ball(value):
    return arb(value.numerator) / value.denominator


def enclosure(value):
    return [list(map(int, end.man_exp())) for end in (value.lower(), value.upper())]


def dyadic(pair):
    mantissa, exponent = pair
    return arb(mantissa) * arb(2)**exponent


def bernoulli_numbers(degree):
    numbers = [Fraction(1)]
    for n in range(1, degree + 1):
        numbers.append(-sum(comb(n + 1, k) * x for k, x in enumerate(numbers)) / (n + 1))
    return numbers


def horizontal_evaluator(t, order, bernoulli):
    """Enclose ζ on a point or closed interval of real parts at exact t."""
    log_prime = {p: arb(p).log() for p in PRIMES}
    phase_prime = {p: acb(0, -t * log_prime[p]).exp() for p in PRIMES}
    logs = [arb(0), arb(0)]
    phases = [acb(0), acb(1)]
    for n in range(2, CUTOFF + 1):
        p = next(p for p in PRIMES if n % p == 0)
        logs.append(log_prime[p] + logs[n // p])
        phases.append(phase_prime[p] * phases[n // p])
    coeffs = [ball(bernoulli[j] / factorial(j)) for j in range(2, 2 * order + 1, 2)]

    def evaluate(left, right):
        sigma = ball(left).union(ball(right))
        s = acb(sigma, t)
        scaled = s / CUTOFF
        rising = scaled
        tail = CUTOFF / (s - 1) + arb(1) / 2 + coeffs[0] * rising
        for k, coeff in enumerate(coeffs[1:], 1):
            rising *= scaled + ball(Fraction(2*k - 1, CUTOFF))
            rising *= scaled + ball(Fraction(2*k, CUTOFF))
            tail += coeff * rising
        terms = [phase * (-sigma * log).exp()
                 for phase, log in zip(phases[1:], logs[1:], strict=True)]
        finite = sum(terms[:-1]) + terms[-1] * tail

        # |periodic B_(2M)| <= |B_(2M)| by its cosine Fourier series.
        right_s = acb(ball(right), t)
        product = arb(1)
        for j in range(2 * order):
            product *= abs((right_s + j) / CUTOFF)
        exponent = 2 * order - 1 + left
        error = abs(coeffs[-1]) * product * (ball(1 - left) * logs[-1]).exp()
        error /= ball(exponent)
        return finite, error.upper()

    return evaluate


def theta(t, bernoulli, pi):
    """Imaginary part of the analytic Stirling expansion in Re(z) > 0."""
    z = acb(arb(1) / 4, t / 2)
    order = 12
    expansion = (z - arb(1) / 2) * z.log() - z
    for k in range(1, order + 1):
        j = 2 * k
        expansion += ball(bernoulli[j] / (j * (j - 1))) / z**(j - 1)
    # |x+z| >= (x+Im(z))/sqrt(2) bounds the Stirling remainder integral.
    error = ball(abs(bernoulli[2 * order]) / ((2 * order) * (2 * order - 1)))
    error *= 2**order * z.imag**(1 - 2 * order)
    return expansion.imag - t * pi.log() / 2 + arb(0, error.upper())


def zeta_box(evaluate, left, right):
    finite, error = evaluate(left, right)
    square = arb(0, error)
    return finite + acb(square, square)


def horizontal_cover(evaluate, left, right, depth=0):
    """Yield right-to-left segments whose images lie in open half-planes."""
    value = zeta_box(evaluate, left, right)
    parts = value.real, value.imag, -value.real, -value.imag
    axis = max(range(4), key=lambda j: parts[j].lower())
    if parts[axis] > 0:
        yield left, right, AXES[axis], parts[axis].lower()
        return
    if depth == 48:
        raise ArithmeticError(f"Cannot enclose horizontal segment [{left}, {right}]")
    middle = (left + right) / 2
    yield from horizontal_cover(evaluate, middle, right, depth + 1)
    yield from horizontal_cover(evaluate, left, middle, depth + 1)


def count_at(height, order, expected, bernoulli, pi):
    t = ball(height)
    evaluate = horizontal_evaluator(t, order, bernoulli)
    start = Fraction(2)
    previous = zeta_box(evaluate, start, start)
    assert previous.real > 0
    arg = previous.arg()
    segments = []
    for left, right, axis, margin in horizontal_cover(evaluate, CRITICAL, start):
        assert right == start
        current = zeta_box(evaluate, left, left)
        ratio = current / previous
        assert ratio.real > 0 or ratio.imag > 0 or ratio.imag < 0
        arg += ratio.arg()
        segments.append([str(right), str(left), axis, enclosure(margin)])
        previous, start = current, left
    assert start == CRITICAL
    angle = theta(t, bernoulli, pi)
    count = 1 + (angle + arg) / pi
    assert count.unique_fmpz() == expected, (height, count)
    assert ball(Fraction(expected) - CRITICAL) < count < ball(Fraction(expected) + CRITICAL)
    return {"T": str(height), "order": order, "count": int(count.unique_fmpz()),
            "count_ball": enclosure(count), "theta": enclosure(angle),
            "arg": enclosure(arg), "segments": segments}


def hardy_at(height, order, bernoulli, pi):
    t = ball(height)
    evaluate = horizontal_evaluator(t, order, bernoulli)
    finite, error = evaluate(CRITICAL, CRITICAL)
    rotated = acb(0, theta(t, bernoulli, pi)).exp() * finite
    # The rotation preserves the analytic remainder's disk, so use it once.
    assert (rotated.imag + arb(0, error)).contains(0)
    return rotated.real + arb(0, error), error


def wrapped(turns):
    integer = turns.floor().unique_fmpz()
    assert integer is not None
    result = turns - integer
    assert 0 < result < 1
    return result


def bridge_magnetic(path, target, pi):
    # The four published Arb congruences precede the separate prefix search.
    with path.open("rb") as source:
        witnesses = list(islice(source, 4, 8))
    assert tuple(sha256(row).hexdigest() for row in witnesses) == MAGNETIC_WITNESSES
    records = []
    for k, (row, index) in enumerate(zip(witnesses, (3, 3, 0, 1), strict=True), 1):
        record = json.loads(row)
        assert (record["h"], record["k"], record["I"], record["status"]) == (
            75, k, index, "invertible")
        turns = [wrapped(75 * k * phase) for phase in target]
        certified = [dyadic(lo).union(dyadic(hi)) for lo, hi in record["turns_dyadic"]]
        radius = max(abs(new - old).upper() for new, old in zip(turns, certified, strict=True))
        variation = (36 * pi * radius).upper()
        gap = arb(record["schur_ticks"]) / 10**12 - variation
        assert gap > 0
        full_gap = 1 / (10 + 100 * (20 + 400 / gap))
        records.append({"h": 75, "k": k, "index": index, "turns": list(map(enclosure, turns)),
                        "radius_upper": enclosure(radius), "variation_upper": enclosure(variation),
                        "schur_gap_lower": enclosure(gap.lower()),
                        "wilson_gap_lower": enclosure(full_gap.lower())})
    return records


def main():
    if not __debug__:
        raise SystemExit("Replay requires Python assertions.")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--magnetic-certificate", type=Path,
                        help="Existing zero36-minimum-independent-arb-prefix.jsonl")
    args = parser.parse_args()
    ctx.prec, ctx.threads = 160, 1
    pi = arb.pi()
    bernoulli = bernoulli_numbers(2 * max(order for _, order, _ in COARSE))
    counts = [count_at(t, order, expected, bernoulli, pi) for t, order, expected in COARSE]
    base = (1 - arb(244) / 1734).acos()
    slopes = [((1 - arb(d) / 1734).acos() - base) / (2 * pi) for d in (724, 804)]
    cells = []
    for j, (number, left, order, signs) in enumerate(CELLS):
        lo, hi = Fraction(left, SCALE), Fraction(left + 1, SCALE)
        assert COARSE[2*j][0] < lo < hi < COARSE[2*j + 1][0]
        assert (counts[2*j]["count"], counts[2*j + 1]["count"]) == (number - 1, number)
        values, errors = zip(*(hardy_at(t, order, bernoulli, pi) for t in (lo, hi)), strict=True)
        assert all(sign * value > 0 for sign, value in zip(signs, values, strict=True)), values

        height = ball(lo).union(ball(hi))
        turns = [wrapped(height * slope) for slope in slopes]
        denominator, box = GAUGE_BOXES[number]
        assert all(arb(a)/denominator < turn < arb(b)/denominator
                   for turn, (a, b) in zip(turns, box, strict=True))
        cells.append({"zero": number, "multiplicity": 1, "height_cell": [left, left + 1, SCALE],
                      "order": order, "hardy_signs": signs, "hardy": list(map(enclosure, values)),
                      "remainder_upper": list(map(enclosure, errors)),
                      "turns": list(map(enclosure, turns)), "gauge_box": GAUGE_BOXES[number]})
    result = {"cutoff": CUTOFF, "primes": PRIMES, "counts": counts, "cells": cells}
    if args.magnetic_certificate:
        result["magnetic"] = bridge_magnetic(args.magnetic_certificate, turns, pi)
    print(json.dumps(result, sort_keys=True, allow_nan=False))


if __name__ == "__main__":
    main()
