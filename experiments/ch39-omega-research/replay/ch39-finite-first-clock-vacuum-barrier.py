#!/usr/bin/env python3
"""Certify the bins and wall distances of the first 256 first-clock turns."""

from bisect import bisect_right
from hashlib import sha256
from json import dumps

from flint import acb, arb, ctx


ZERO_COUNT = 3375
DENOMINATOR = 2**64
EXPECTED_BINS = (5, 411, 2535, 421, 3)
NEAR_INTEGER = (1065, 1199, 1266, 1473, 1529, 2044, 2368, 3050)


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def dyadic_endpoints(ball):
    scaled = ball * DENOMINATOR
    lower = scaled.lower().floor().unique_fmpz()
    upper = scaled.upper().ceil().unique_fmpz()
    require(lower is not None and upper is not None and lower < upper,
            "outward dyadic enclosure")
    left, right = arb(lower) / DENOMINATOR, arb(upper) / DENOMINATOR
    require(left.is_exact() and right.is_exact(), "exact dyadic endpoints")
    return left, right


def hardy_sign(height):
    theta = acb(arb(1)/4, height/2).lgamma().imag - height*arb.pi().log()/2
    value = (acb(0, theta).exp() * acb(arb(1)/2, height).zeta()).real
    require(value > 0 or value < 0, f"Hardy sign at {height}")
    return 1 if value > 0 else -1


def count(height):
    n = height.zeta_nzeros()
    integer = n.unique_fmpz()
    require(n.is_exact() and integer is not None, f"critical-strip count at {height}")
    return int(integer)


def verify_cutoff(alpha):
    cutoff = 256 / alpha
    left, right = dyadic_endpoints(cutoff)
    # Pad by one dyadic unit so that the cutoff is strictly inside the bracket.
    unit = arb(1) / DENOMINATOR
    left -= unit
    right += unit
    require(left.is_exact() and right.is_exact() and 0 < left < cutoff < right,
            "strict cutoff bracket")
    # The outer guards also exclude zeros of any real part at the inner endpoints.
    counts = tuple(count(edge) for edge in (left-unit, left, right, right+unit))
    require(counts == (ZERO_COUNT,) * 4, "cutoff and guard counts")
    print(f"alpha={alpha.str(27)}, cutoff={cutoff.str(27)}")
    print("cutoff dyadic numerators:", *(int((edge*DENOMINATOR).unique_fmpz()) for edge in (left, right)))
    print(f"N at both cutoff endpoints and both guards: {counts}")
    return left


def rank_distances(entries):
    ordered = sorted(entries, key=lambda item: item[1].mid())
    require(all(first[1] < second[1] for first, second in zip(ordered, ordered[1:])),
            "strict distance order")
    return ordered


def main():
    ctx.prec, ctx.threads = 192, 1
    theta244, theta724 = ((1 - arb(shell)/1734).acos() for shell in (244, 724))
    alpha = (theta724 - theta244) / (2*arb.pi())
    cutoff_left = verify_cutoff(alpha)
    half = arb(1) / 2
    boundaries = (arb(0), arb(1)/1024, arb(1)/8, 7*arb(1)/8, 1023*arb(1)/1024, arb(1))
    bins = [[] for _ in EXPECTED_BINS]
    near = []
    middle_half_distances = []
    dyadic_rows = []
    previous_right = arb(0)
    reference_phase = None

    candidates = acb.zeta_zeros(1, ZERO_COUNT)
    require(len(candidates) == ZERO_COUNT, "candidate count")
    for n, candidate in enumerate(candidates, 1):
        left, right = dyadic_endpoints(candidate.imag)
        require(previous_right < left < right < cutoff_left, f"isolating bracket {n}")
        require(hardy_sign(left) != hardy_sign(right), f"Hardy sign change at {n}")
        previous_right = right

        phase = alpha * left.union(right)
        whole_turns = phase.floor().unique_fmpz()
        require(whole_turns is not None, f"integer lift at {n}")
        u = phase - whole_turns
        bin_number = bisect_right(boundaries, u.mid()) - 1
        require(0 <= bin_number < len(bins) and boundaries[bin_number] < u < boundaries[bin_number+1],
                f"strict bin membership at {n}")
        require(u < half or u > half, f"half-integer wall at {n}")
        bins[bin_number].append(n)
        if bin_number in (0, 4):
            distance = u if bin_number == 0 else 1-u
            nearest_turn = int(whole_turns) + (bin_number == 4)
            near.append((n, distance, nearest_turn))
        if bin_number == 2:
            middle_half_distances.append((n, abs(u-half)))
        if n == 2:
            require(bin_number == 2, "finite reference in middle bin")
            reference_phase = u
        dyadic_rows.append([int((edge*DENOMINATOR).unique_fmpz()) for edge in (left, right)])

    counts = tuple(map(len, bins))
    require(counts == EXPECTED_BINS, "expected bin counts")
    require(tuple(n for n, _, _ in near) == NEAR_INTEGER, "expected near-integer ordinals")
    ranked = rank_distances(near)
    n, distance, turn = ranked[0]
    require((n, turn) == (2368, 190), "closest integer ordinal and turn")
    require(arb("0.00004871611617996") < distance < arb("0.00004871611618000"),
            "stated closest integer enclosure")
    half_n, half_distance = min(middle_half_distances, key=lambda item: item[1].mid())
    require(0 < half_distance < arb(3)/8, "closest half-integer in middle bin")
    require(all(half_distance < d for n, d in middle_half_distances if n != half_n),
            "strict minimum half-integer distance")
    require(half_n == 2316 and arb("0.00041169598279230") < half_distance < arb("0.00041169598279233"),
            "stated closest half-integer enclosure")

    print(f"Hardy sign changes in disjoint positive brackets: {len(dyadic_rows)}")
    print(f"SHA-256 of dyadic numerator pairs: {sha256(dumps(dyadic_rows, separators=(',', ':')).encode()).hexdigest()}")
    print(f"strict first-clock bin counts: {counts}")
    print(f"first and last bins: {bins[0]}, {bins[-1]}")
    print("distance to nearest integer in strictly increasing order:")
    for n, distance, turn in ranked:
        print(f"  n={n}, turn={turn}, distance={distance.str(16)}")
    print(f"minimum half-integer distance: n={half_n}, distance={half_distance.str(16)}")
    print(f"stable finite reference: n=2, u={reference_phase.str(16)}")


if __name__ == "__main__":
    main()
