"""Verify dyadic mixtures of n, 64*n and 4096*n with rational arithmetic.

Run from this directory:
  python3 robin-three-frame-certificate.py verify 5042 --a 0 2 78/4096 --b 0 1 145/4096
  python3 robin-three-frame-certificate.py propose 5042
  python3 robin-three-frame-certificate.py calibration --bits 32

Each edge gives its left index, right index and probability of the right index.
The three printed intervals enclose L_B-L_A, (D_B-D_A)-(L_B-L_A) and
D_A*L_B-D_B*L_A. Their signs give certified (all positive), false
(at least one nonpositive) or inconclusive at the given precision.
The calibration uses the excluded boundary n=5040.
The proposal command constructs at most one pair and checks it at fixed precision.
"""

import argparse
from fractions import Fraction
from math import ceil, floor
from pathlib import Path
from runpy import run_path


moments = run_path(str(Path(__file__).with_name("robin-endpoint-moments.py")))
log_bounds = moments["log_bounds"]
gamma_at_precision = moments["gamma_at_precision"]


def edge_weights(left, right, weight):
    if type(left) is not int or type(right) is not int or not 0 <= left < right <= 2:
        raise ValueError("expected frame indices 0 <= left < right <= 2")
    if type(weight) not in (int, Fraction) or not 0 <= weight <= 1:
        raise ValueError("the right weight must be an exact probability in [0, 1]")
    if weight.denominator & (weight.denominator - 1):
        raise ValueError("the right weight must have a power-of-two denominator")
    weights = [0, 0, 0]
    weights[left], weights[right] = 1 - weight, weight
    return weights


def divisor_ratios(n):
    """Factor the odd part once and evaluate sigma(n*64**j)/(n*64**j)."""
    two_power = n & -n
    odd = n // two_power
    ratio = Fraction(1)
    prime = 3
    while prime * prime <= odd:
        power = 1
        while odd % prime == 0:
            odd //= prime
            power *= prime
        if power > 1:
            ratio *= Fraction(prime * power - 1, (prime - 1) * power)
        prime += 2
    if odd > 1:
        ratio *= Fraction(odd + 1, odd)
    return [ratio * (2 - Fraction(1, two_power * 64**j)) for j in range(3)]


def dyadic_enclosure(lower, upper, bits):
    scale = 1 << bits
    return Fraction(floor(lower * scale), scale), Fraction(ceil(upper * scale), scale)


def robin_constant(bits):
    """Enclose exp(gamma) using a positive Taylor sum and a geometric tail."""
    low, high = dyadic_enclosure(*gamma_at_precision(bits), bits)
    assert 0 <= low <= high <= 1
    term_lo = term_hi = total_lo = total_hi = Fraction(1)
    for k in range(1, bits + 1):
        term_lo *= low / k
        term_hi *= high / k
        total_lo += term_lo
        total_hi += term_hi
    # After the first omitted term every successive ratio is at most 1/2.
    return dyadic_enclosure(total_lo, total_hi + 2 * term_hi * high / (bits + 1), bits)


def linear_bounds(coefficients, intervals):
    lower = upper = 0
    for coefficient, (lo, hi) in zip(coefficients, intervals):
        if coefficient < 0:
            lo, hi = hi, lo
        lower += coefficient * lo
        upper += coefficient * hi
    return lower, upper


def ruler_bounds(n, precision):
    c_lo, c_hi = robin_constant(precision)
    rulers = []
    for j in range(3):
        lo, hi = log_bounds(Fraction(n * 64**j), precision)
        rulers.append((c_lo * log_bounds(lo, precision)[0], c_hi * log_bounds(hi, precision)[1]))
    return rulers


def check_comparisons(ratios, rulers, weights_a, weights_b, bits):
    d_a = sum(w * d for w, d in zip(weights_a, ratios))
    d_b = sum(w * d for w, d in zip(weights_b, ratios))

    # Combine shared frame coefficients exactly before enclosing each linear form.
    delta = [b - a for a, b in zip(weights_a, weights_b)]
    det = [d_a * b - d_b * a for a, b in zip(weights_a, weights_b)]
    low, high = linear_bounds(delta, rulers)
    bounds = [
        dyadic_enclosure(low, high, bits),
        dyadic_enclosure(d_b - d_a - high, d_b - d_a - low, bits),
        dyadic_enclosure(*linear_bounds(det, rulers), bits),
    ]
    if all(lo > 0 for lo, hi in bounds):
        return "certified", bounds
    if any(hi <= 0 for lo, hi in bounds):
        return "false", bounds
    return "inconclusive", bounds


def _compare(n, edge_a, edge_b, bits):
    if type(bits) is not int or bits < 1:
        raise ValueError("expected a positive integer precision in bits")
    weights_a, weights_b = edge_weights(*edge_a), edge_weights(*edge_b)
    return check_comparisons(
        divisor_ratios(n), ruler_bounds(n, bits + 8), weights_a, weights_b, bits
    )


def require_legal_base(n):
    if type(n) is not int or n <= 5040:
        raise ValueError("the base integer n must exceed 5040")


def verify(n, edge_a, edge_b, bits=32):
    """Classify a proposed certificate for a legal integer n > 5040."""
    require_legal_base(n)
    return _compare(n, edge_a, edge_b, bits)


def chord_edges(ratios, midpoints, slope, grid):
    """Intersect the triangle with the mid-level line D - slope*L = level."""
    offsets = [d - slope * x for d, x in zip(ratios, midpoints)]
    bottom, other, top = sorted(range(3), key=offsets.__getitem__)
    if offsets[bottom] == offsets[top]:
        return None
    level = (offsets[bottom] + offsets[top]) / 2
    left, right = (bottom, other) if offsets[other] >= level else (other, top)
    # Order the second edge by index before computing its right-hand weight.
    left, right = sorted((left, right))
    weight = (level - offsets[left]) / (offsets[right] - offsets[left])
    first_x = (midpoints[bottom] + midpoints[top]) / 2
    rounded_weight = Fraction(round(grid * weight), grid)
    second_x = midpoints[left] + rounded_weight * (midpoints[right] - midpoints[left])
    if first_x == second_x:
        return None
    midpoint_edge = (*sorted((bottom, top)), Fraction(1, 2))
    rounded_edge = (left, right, rounded_weight)
    if first_x < second_x:
        return midpoint_edge, rounded_edge
    return rounded_edge, midpoint_edge


def propose(n):
    """Return at most one pair of dyadic edges and its directed comparison."""
    require_legal_base(n)
    t = n.bit_length().bit_length()
    grid = 1 << ((t + 1) // 2)
    slope = 1 + Fraction(t * t, grid)
    bits = 2 * t + 64
    precision = bits + 8
    tolerance = Fraction(1, 1 << bits)
    rulers = ruler_bounds(n, precision)
    while any(hi - lo > tolerance for lo, hi in rulers):
        precision *= 2
        rulers = ruler_bounds(n, precision)
    ratios = divisor_ratios(n)
    midpoints = [(lo + hi) / 2 for lo, hi in rulers]
    edges = chord_edges(ratios, midpoints, slope, grid)
    if edges is None:
        return None, "uncertified", []
    weights_a, weights_b = (edge_weights(*edge) for edge in edges)
    status, bounds = check_comparisons(ratios, rulers, weights_a, weights_b, bits)
    return edges, status, bounds


def main():
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    modes = parser.add_subparsers(dest="mode", required=True)
    reader = modes.add_parser("verify", help="check a legal base integer and two dyadic edges")
    reader.add_argument("n", type=int)
    for option in ("--a", "--b"):
        reader.add_argument(option, nargs=3, required=True, metavar=("LEFT", "RIGHT", "WEIGHT"))
    proposal = modes.add_parser("propose", help="construct and verify one pair of dyadic edges")
    proposal.add_argument("n", type=int)
    calibration = modes.add_parser("calibration", help="replay the fixed boundary example at n=5040")
    for mode in (reader, calibration):
        mode.add_argument(
            "--bits", type=int, default=32, help="dyadic output grid precision (default 32)"
        )
    args = parser.parse_args()
    try:
        if args.mode == "calibration":
            edge_a = (0, 2, Fraction(78, 4096))
            edge_b = (0, 1, Fraction(145, 4096))
            status, bounds = _compare(5040, edge_a, edge_b, args.bits)
            print("Out-of-domain calibration at n=5040")
        elif args.mode == "propose":
            edges, status, bounds = propose(args.n)
            if edges is None:
                print("uncertified (degenerate chord)")
                return
            for label, (left, right, weight) in zip(("a", "b"), edges):
                print(f"--{label} {left} {right} {weight}")
            if status != "certified":
                status = f"uncertified (candidate {status})"
        else:
            edges = [(int(left), int(right), Fraction(w)) for left, right, w in (args.a, args.b)]
            status, bounds = verify(args.n, *edges, args.bits)
    except (ValueError, ZeroDivisionError) as error:
        parser.error(str(error))
    print(status)
    for name, (lo, hi) in zip(("delta_L", "delta_D - delta_L", "D_A L_B - D_B L_A"), bounds):
        print(f"{name} in [{lo}, {hi}]")


if __name__ == "__main__":
    main()
