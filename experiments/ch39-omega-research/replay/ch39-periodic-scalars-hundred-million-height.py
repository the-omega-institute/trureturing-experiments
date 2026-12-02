"""Certify the original periodic Wilson windows with directed Arb bounds."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
import json

from flint import __FLINT_VERSION__, __version__, acb, arb, ctx


PRECISION = 160
DYADIC_BITS = 72
MODULUS_DENOMINATOR = 10**18
BLOCK_SIZE = 4096
PILOT_HEIGHT = 10**7
FINAL_HEIGHT = 10**8


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def encoded(value):
    return json.dumps(value, sort_keys=True, separators=(",", ":")).encode("ascii") + b"\n"


def integer(value):
    candidate = value.unique_fmpz()
    require(value.is_exact() and candidate is not None, f"expected exact integer, got {value}")
    return int(candidate)


def frequency():
    theta_724 = (1 - arb(724) / 1734).acos()
    theta_804 = (1 - arb(804) / 1734).acos()
    return (theta_804 - theta_724) / (2 * arb.pi())


def radius():
    return arb(16) / 10**15


def outer_dyadics(left, right, bits=DYADIC_BITS):
    step = arb(2) ** -bits
    a = integer((left.lower() / step).lower().floor()) - 1
    b = integer((right.upper() / step).upper().ceil()) + 1
    require(a * step < left and right < b * step, "failed to enclose height strictly")
    return a, b


def zero_count(height):
    require(height.is_exact(), "zero-count height must be exact")
    return integer(height.zeta_nzeros())


def modulus_bound(left, right, depth=0):
    value = acb(arb(1) / 2, left.union(right)).zeta()
    if not value.contains(0):
        lower = value.abs_lower()
        require(lower > 0, "nonzero complex ball has no positive modulus bound")
        return lower
    if depth == 0:
        return None
    middle = (left + right) / 2
    left_bound = modulus_bound(left, middle, depth - 1)
    if left_bound is None:
        return None
    right_bound = modulus_bound(middle, right, depth - 1)
    if right_bound is None:
        return None
    return min(left_bound, right_bound)


def count_window(left, right):
    a, b = outer_dyadics(left, right)
    step = arb(2) ** -DYADIC_BITS
    n_left, n_right = zero_count(a * step), zero_count(b * step)
    require(n_left <= n_right, "inconsistent counts")
    hits = []
    for n in range(n_left + 1, n_right + 1):
        # The total count certifies the ordinal even if a height is repeated.
        height = acb.zeta_zero(n).imag
        require(a * step < height and height < b * step, f"unresolved count boundary at {n}")
        if height < left or right < height:
            continue
        require(left < height and height < right, f"unresolved Wilson boundary at {n}")
        lo, hi = outer_dyadics(height, height)
        require(left < lo * step and hi * step < right, f"ordinal enclosure crosses Wilson boundary at {n}")
        hits.append({"ordinal": n, "height_numerators": [lo, hi]})
    return [a, b, n_left, n_right, hits]


def scan_block(bounds):
    ctx.prec = PRECISION
    first, stop = bounds
    v = frequency()
    half_width = radius() / v
    digest = sha256()
    direct = subdivided = counted = 0
    minimum = None
    fallback = []
    for k in range(first, stop):
        center = arb(k) / v
        left, right = center - half_width, center + half_width
        bound = modulus_bound(left, right)
        method = "direct"
        if bound is None:
            bound = modulus_bound(left, right, depth=4)
            method = "subdivision"
        if bound is None:
            outer = count_window(left, right)
            fallback.append([k, outer])
            digest.update(encoded([k, "count", outer]))
            counted += 1
            continue
        if method == "direct":
            direct += 1
        else:
            subdivided += 1
        numerator = integer((bound * MODULUS_DENOMINATOR).lower().floor())
        record = (numerator, k)
        minimum = record if minimum is None else min(minimum, record)
        digest.update(encoded([k, method, numerator]))
    return {
        "counted": counted, "direct": direct, "fallback": fallback,
        "first": first, "minimum": minimum, "sha256": digest.hexdigest(),
        "stop": stop, "subdivided": subdivided,
    }


def endpoint(height):
    ctx.prec = PRECISION
    v = frequency()
    delta = radius()
    step = arb(2) ** -DYADIC_BITS
    require(0 < v and 0 < delta and delta < arb(1) / 2, "invalid Wilson window geometry")
    last = integer((v * height + delta).floor())
    require((-1 + delta) / v < 0 and -delta / v < 0 < delta / v,
            "incorrect initial window coverage")
    require((last + delta) / v < height < (last + 1 - delta) / v,
            "cutoff is not strictly between consecutive windows")
    a, b = outer_dyadics(arb(height), arb(height))
    n_a, n_t, n_b = (zero_count(t) for t in (a * step, arb(height), b * step))
    require(n_a == n_t == n_b, "cutoff has an unresolved zero")
    require(zero_count(arb(0)) == 0, "unexpected count at zero")
    return {
        "N": n_t, "T": height, "T_guard_numerators": [a, b],
        "T_guard_counts": [n_a, n_b], "last_k": last,
        "v_numerators": outer_dyadics(v, v),
        "half_width_numerators": outer_dyadics(delta / v, delta / v),
        "last_right_numerators": outer_dyadics((last + delta) / v, (last + delta) / v),
        "next_left_numerators": outer_dyadics((last + 1 - delta) / v, (last + 1 - delta) / v),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--height", type=int, choices=(PILOT_HEIGHT, FINAL_HEIGHT), default=FINAL_HEIGHT)
    parser.add_argument("--jobs", type=int, default=1)
    args = parser.parse_args()
    if args.jobs < 1:
        parser.error("--jobs must be positive")

    pilot = endpoint(PILOT_HEIGHT)
    cutoffs = [pilot] if args.height == PILOT_HEIGHT else [pilot, endpoint(args.height)]
    partitions = [0] + [cutoff["last_k"] + 1 for cutoff in cutoffs]
    blocks = [
        (first, min(first + BLOCK_SIZE, end))
        for start, end in zip(partitions, partitions[1:])
        for first in range(start, end, BLOCK_SIZE)
    ]
    if args.jobs == 1:
        results = list(map(scan_block, blocks))
    else:
        with ProcessPoolExecutor(max_workers=args.jobs) as pool:
            results = list(pool.map(scan_block, blocks))
    require([(row["first"], row["stop"]) for row in results] == blocks, "block coverage mismatch")

    digest = sha256()
    tally = dict.fromkeys(("direct", "subdivided", "counted"), 0)
    minimum = None
    fallback = []
    cutoff_index = 0
    for row in results:
        ordinal_stop = row["stop"]
        for key in tally:
            tally[key] += row[key]
        if row["minimum"] is not None:
            minimum = row["minimum"] if minimum is None else min(minimum, row["minimum"])
        fallback.extend(row["fallback"])
        digest.update(encoded(row))
        if ordinal_stop == partitions[cutoff_index + 1]:
            require(sum(tally.values()) == ordinal_stop, "incomplete event tally")
            cutoffs[cutoff_index].update(
                tally, events=ordinal_stop, block_sha256=digest.hexdigest(),
                modulus_lower_numerator=(minimum[0] if minimum is not None and not fallback else None),
                minimum_bound_k=(minimum[1] if minimum is not None and not fallback else None),
                count_fallbacks=fallback.copy(),
            )
            cutoff_index += 1
    require(cutoff_index == len(cutoffs), "missing cutoff result")
    output = {
        "flint": __FLINT_VERSION__, "python_flint": __version__, "arb_bits": PRECISION,
        "dyadic_bits": DYADIC_BITS, "modulus_denominator": MODULUS_DENOMINATOR,
        "block_size": BLOCK_SIZE, "cutoffs": cutoffs,
    }
    print(encoded(output).decode("ascii"), end="")


if __name__ == "__main__":
    main()
