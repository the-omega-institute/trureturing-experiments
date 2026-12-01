"""Blind Hardy scan, one Riemann–von Mangoldt count, and two spectral readouts."""

from argparse import ArgumentParser
from fractions import Fraction
from hashlib import sha256
from math import comb, factorial
from pathlib import Path
import json

from flint import acb, arb, ctx


T = 116
PRIMES = (2, 3, 5, 7, 11, 13, 17, 19, 23)
SCALE = 2**36
HALF = Fraction(1, 2)
HARDY_EM = (28, 46)
COUNT_EM = (26, 43)
STIRLING_SHIFT, STIRLING_ORDER = 16, 16
BASELINE = "fcb5c88f840f89138ca3ed7ab9a12858fc331fbd"
CERTIFICATE_ROWS = {
    2: "36933c04cfc6d05b5f385944b33665afe9267f50924c94ccd4f8bd7396afec6c",
    5: "8dae223e552259d5af9f3cc095f56845ca07f787c816ca1c07c8bc878f462c1d",
    6: "889417fd9b79780efb0d3029362ef4c5f7a8a5d60a7aba37b7902a889dae9db2",
    7: "624552534c331f2672dcd4884cc6b9ec09f6e895645e03055156fe0c9c6fc772",
    8: "93833fe4a0c5e733710f29f0eb46f13282acfc79244d34fde1e6115edf008d7b",
}


def ball(value):
    value = Fraction(value)
    return arb(value.numerator) / value.denominator


def encode_dyadic(point):
    assert point.is_exact()
    return list(map(int, point.man_exp()))


def bounds(value):
    return [encode_dyadic(value.lower()), encode_dyadic(value.upper())]


def decode_dyadic(pair):
    mantissa, exponent = pair
    return arb(mantissa) * arb(2)**exponent


def bernoulli_numbers(degree):
    numbers = [Fraction(1)]
    for n in range(1, degree + 1):
        numbers.append(-sum(comb(n + 1, k) * b for k, b in enumerate(numbers)) / (n + 1))
    return numbers


class EulerMaclaurin:
    def __init__(self, cutoff, order, bernoulli):
        self.cutoff = cutoff
        self.order = order
        self.prime_logs = {p: arb(p).log() for p in PRIMES}
        self.factors = [None, None]
        self.logs = [arb(0), arb(0)]
        for n in range(2, cutoff + 1):
            p = next(p for p in PRIMES if n % p == 0)
            self.factors.append(p)
            self.logs.append(self.prime_logs[p] + self.logs[n // p])
        self.coeffs = [ball(bernoulli[j] / factorial(j)) for j in range(2, 2 * order + 1, 2)]
        self.shifts = [ball(Fraction(j, cutoff)) for j in range(2 * order)]

    def at_height(self, t):
        """Reuse prime phases across closed real-part intervals at this height."""
        prime_phases = {p: acb(0, -t * log).exp() for p, log in self.prime_logs.items()}
        phases = [acb(0), acb(1)]
        for n, p in enumerate(self.factors[2:], 2):
            phases.append(prime_phases[p] * phases[n // p])

        def evaluate(left, right):
            sigma = ball(left) if left == right else ball(left).union(ball(right))
            s = acb(sigma, t)
            scaled = s / self.cutoff
            rising = scaled
            tail = self.cutoff / (s - 1) + arb(1) / 2 + self.coeffs[0] * rising
            for k, coeff in enumerate(self.coeffs[1:], 1):
                rising *= (scaled + self.shifts[2*k - 1]) * (scaled + self.shifts[2*k])
                tail += coeff * rising
            terms = [phase * (-sigma * log).exp()
                     for phase, log in zip(phases[1:], self.logs[1:], strict=True)]
            finite = sum(terms[:-1]) + terms[-1] * tail

            if left == right:
                product = rising * (scaled + self.shifts[-1])
            else:
                # Each |s+j| is largest at the right endpoint for sigma > 0.
                scaled_right = acb(ball(right), t) / self.cutoff
                product = acb(1)
                for shift in self.shifts:
                    product *= scaled_right + shift
            # The periodic Bernoulli polynomial is bounded by |B_(2M)|.
            decay = (ball(1 - left) * self.logs[-1]).exp()
            error = abs(self.coeffs[-1] * product) * decay / ball(left + 2*self.order - 1)
            return finite, error.upper()

        return evaluate


def theta(t, bernoulli, pi):
    """Continue log Gamma from the positive real axis with shifted Stirling."""
    z = acb(arb(1) / 4, t / 2)
    shifted = z + STIRLING_SHIFT
    expansion = (shifted - arb(1) / 2) * shifted.log() - shifted
    for j in range(2, 2 * STIRLING_ORDER + 1, 2):
        expansion += ball(bernoulli[j] / (j * (j - 1))) / shifted**(j - 1)
    # Integrate the bound |shifted+x| >= Re(shifted)+x on the remainder.
    j = 2 * STIRLING_ORDER
    error = ball(abs(bernoulli[j]) / (j * (j - 1))) / shifted.real**(j - 1)
    shift_arg = sum((z + k).arg() for k in range(STIRLING_SHIFT))
    return expansion.imag - shift_arg - t*pi.log()/2 + arb(0, error.upper())


def critical_sign(tick, hardy_em, bernoulli, pi):
    t = arb(tick) / SCALE
    finite, error = hardy_em.at_height(t)(HALF, HALF)
    rotated = acb(0, theta(t, bernoulli, pi)).exp() * finite
    remainder = arb(0, error)
    assert (rotated.imag + remainder).contains(0)
    real = rotated.real + remainder
    if real > 0:
        return 1, real
    if real < 0:
        return -1, real
    raise ArithmeticError(f"Hardy sign unresolved at tick {tick}/{SCALE}")


def count_at_top(em, bernoulli, pi):
    """Follow the argument from 2 to 2+iT to 1/2+iT."""
    t = arb(T)
    evaluate = em.at_height(t)
    axes = (("Re+", acb(1)), ("Im+", acb(0, -1)), ("Re-", acb(-1)), ("Im-", acb(0, 1)))

    def rectangle(left, right):
        finite, error = evaluate(left, right)
        remainder = arb(0, error)
        return finite + acb(remainder, remainder)

    def cover(left, right, depth):
        value = rectangle(left, right)
        for name, rotate in axes:
            margin = (rotate * value).real
            if margin > 0:
                yield left, right, name, rotate, margin
                return
        if depth == 48:
            raise ArithmeticError(f"Horizontal argument unresolved on [{left}, {right}]")
        middle = (left + right) / 2
        yield from cover(middle, right, depth + 1)
        yield from cover(left, middle, depth + 1)

    start = Fraction(2)
    previous = rectangle(start, start)
    # At 2+it the absolutely convergent tail has modulus <= pi²/6-1.
    assert 2 - pi**2 / 6 > 0 and previous.real > 0
    argument = previous.arg()
    segments = []
    for left, right, axis, rotate, margin in cover(HALF, start, 0):
        assert right == start
        current = rectangle(left, left)
        rotated_start, rotated_end = rotate * previous, rotate * current
        assert rotated_start.real > 0 and rotated_end.real > 0
        increment = rotated_end.arg() - rotated_start.arg()
        argument += increment
        segments.append({"from": str(right), "to": str(left), "half_plane": axis,
                         "margin_lower": encode_dyadic(margin.lower()),
                         "argument_change": bounds(increment)})
        previous, start = current, left
    assert start == HALF
    angle = theta(t, bernoulli, pi)
    count = 1 + (angle + argument) / pi
    integer = count.unique_fmpz()
    assert integer is not None and abs(count - integer) < arb(1) / 2
    return {"T": T, "count": int(integer), "count_ball": bounds(count), "theta": bounds(angle),
            "argument": bounds(argument), "segments": segments}


def scan_and_refine(hardy_em, bernoulli, pi):
    def point(tick):
        sign, value = critical_sign(tick, hardy_em, bernoulli, pi)
        return tick, sign, value

    quarter = SCALE // 4
    scan = [point(k * quarter) for k in range(4, 4*T + 1)]
    changes = [(left, right) for left, right in zip(scan, scan[1:]) if left[1] != right[1]]
    fine = []
    evaluations = 0
    for left, right in changes:
        while right[0] - left[0] > 1:
            middle = point((left[0] + right[0]) // 2)
            evaluations += 1
            if middle[1] == left[1]:
                left = middle
            else:
                right = middle
        assert right[0] == left[0] + 1 and left[1] == -right[1]
        fine.append((left, right))
    assert all(end[0] <= start[0] for (_, end), (start, _) in zip(fine, fine[1:]))
    return scan, changes, fine, evaluations


def wrapped(turn):
    period = turn.floor().unique_fmpz()
    assert period is not None
    result = turn - period
    assert 0 < result < 1
    return result


def clock_turns(cell, pi):
    left, right = cell
    # The hull of the entire certified height cell is the only height input.
    height = (arb(left[0]) / SCALE).union(arb(right[0]) / SCALE)
    a, b, c = [(1 - arb(d) / 1734).acos() for d in (244, 724, 804)]
    return [wrapped(height * (angle - a) / (2*pi)) for angle in (b, c)]


def read_certificate(path):
    records = {}
    with path.open("rb") as stream:
        for line in range(1, max(CERTIFICATE_ROWS) + 1):
            raw = stream.readline()
            if line in CERTIFICATE_ROWS:
                assert sha256(raw).hexdigest() == CERTIFICATE_ROWS[line], (path, line)
                records[line] = json.loads(raw)
    return records


def gauge_bridge(record, reference, target, count):
    assert record["kind"] == "gauge" and record["root_count_lower"] == 1
    assert record["strength"] == [0, 1] and record["target_index"] == 0
    assert record["charges"] == [1, -4, 6, 2, -3]
    output = {"tower_multiplicity": {"reference": 1, "target": 12}}
    for label, turns, number in (("reference", reference, count-1), ("target", target, count)):
        tile = record[label]
        assert tile["zero"] == number
        margins = []
        denominator = tile["denominator"]
        for turn, (lo, hi) in zip(turns, tile["endpoints"], strict=True):
            lower_room = turn - ball(Fraction(lo, denominator))
            upper_room = ball(Fraction(hi, denominator)) - turn
            assert lower_room > 0 and upper_room > 0
            margins.append([encode_dyadic(lower_room.lower()), encode_dyadic(upper_room.lower())])
        output[label] = {"zero": number, "turns": list(map(bounds, turns)),
                         "phase_box": tile["endpoints"], "denominator": denominator,
                         "strict_phase_margins_lower": margins}

    box = (("-0.435", "-0.427"), ("28.51", "28.76"))
    image = record["root_parameter_image_e12"]
    for (lo, hi), (a, b) in zip(box, image, strict=True):
        assert Fraction(lo) < Fraction(a, 10**12) <= Fraction(b, 10**12) < Fraction(hi)
    assert all(m > 0 for row in record["strict_inward_margins_e12"] for m in row)
    tile = output["target"]
    for (lo, hi), cell in zip(tile["phase_box"], record["target_magnetic_cell_512"], strict=True):
        assert Fraction(cell, 512) <= Fraction(lo, tile["denominator"])
        assert Fraction(hi, tile["denominator"]) <= Fraction(cell+1, 512)
    output.update({key: record[key] for key in (
        "root_count_lower", "strength", "strict_inward_margins_e12", "scale_gev",
        "root_parameter_image_e12", "target_magnetic_cell_512", "target_index",
        "published_replay_output_sha256", "source_list_sha256",
    )})
    output["w_L_box"] = box
    return output


def magnetic_bridge(records, target, pi):
    witnesses = []
    for line, k in zip((5, 6, 7, 8), range(1, 5), strict=True):
        row = records[line]
        assert (row["kind"], row["method"], row["status"]) == ("witness", "arb_congruence", "invertible")
        assert (row["h"], row["k"]) == (75, k)
        assert row["negative"] + row["positive"] == 1036 and row["negative"] - 518 == row["I"]
        turns = [wrapped(75*k*value) for value in target]
        old_turns = [decode_dyadic(lo).union(decode_dyadic(hi)) for lo, hi in row["turns_dyadic"]]
        assert all(0 < turn < 1 for turn in old_turns)
        radius = max(abs(new - old).upper() for new, old in zip(turns, old_turns, strict=True))
        # The original modified-edge address table has incident weight <= 18.
        variation = (36*pi*radius).upper()
        gap = arb(row["schur_ticks"]) / 10**12 - variation
        assert gap > 0
        wilson_gap = 1 / (10 + 100 * (20 + 400 / gap))
        assert wilson_gap > 0
        witnesses.append({"h": 75, "k": k, "index": row["I"], "turns": list(map(bounds, turns)),
                          "certificate_line": line,
                          "schur_inertia_negative_positive": [row["negative"], row["positive"]],
                          "source_schur_gap_e12": row["schur_ticks"],
                          "source_wilson_gap_e12": row["wilson_ticks"],
                          "turn_distance_upper": encode_dyadic(radius),
                          "variation_upper": encode_dyadic(variation),
                          "schur_gap_lower": encode_dyadic(gap.lower()),
                          "wilson_gap_lower": encode_dyadic(wilson_gap.lower())})
    assert [row["index"] for row in witnesses] == [3, 3, 0, 1]
    return witnesses


def main():
    if not __debug__:
        raise SystemExit("Replay requires Python assertions.")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("certificate", type=Path, help="Fixed zero36-minimum-independent-arb-prefix.jsonl")
    args = parser.parse_args()
    ctx.prec, ctx.threads = 160, 1
    pi = arb.pi()
    bernoulli = bernoulli_numbers(2 * max(HARDY_EM[1], COUNT_EM[1], STIRLING_ORDER))
    scan, changes, fine, bisections = scan_and_refine(EulerMaclaurin(*HARDY_EM, bernoulli), bernoulli, pi)
    total = count_at_top(EulerMaclaurin(*COUNT_EM, bernoulli), bernoulli, pi)
    # Opposite signs give distinct zeros. Equality with the complete strip
    # count forces multiplicity one and rules out all additional strip zeros.
    assert len(fine) == total["count"] == 36

    def evidence(point):
        tick, sign, value = point
        return {"tick": tick, "sign": sign, "hardy": bounds(value)}

    cells = [{"zero": number, "multiplicity": 1,
              "coarse_ticks": [point[0] for point in coarse],
              "endpoints": [evidence(point) for point in cell]}
             for number, (coarse, cell) in enumerate(zip(changes, fine, strict=True), 1)]
    reference, target = (clock_turns(cell, pi) for cell in fine[-2:])
    records = read_certificate(args.certificate)
    result = {
        "primes": PRIMES, "height_denominator": SCALE, "hardy_N_M": HARDY_EM, "count_N_M": COUNT_EM,
        "stirling_shift_order": [STIRLING_SHIFT, STIRLING_ORDER],
        "coarse_scan": [evidence(point) for point in scan], "bisection_evaluations": bisections,
        "strip_count": total, "cells": cells,
        "source": {"public_commit": BASELINE, "certificate_row_sha256": CERTIFICATE_ROWS},
        "gauge": gauge_bridge(records[2], reference, target, total["count"]),
        "magnetic": magnetic_bridge(records, target, pi),
    }
    print(json.dumps(result, sort_keys=True, separators=(",", ":"), allow_nan=False))


if __name__ == "__main__":
    main()
