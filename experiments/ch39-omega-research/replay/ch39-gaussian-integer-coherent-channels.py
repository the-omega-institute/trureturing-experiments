"""Replay the finite Gaussian-integer channel certificate with integer arithmetic."""
from hashlib import sha256
from itertools import combinations_with_replacement, product
import json
from math import isqrt
from pathlib import Path


SOURCE_NAME = "ch39-natural-integer-coherent-kernel.json"
SOURCE_SHA256 = "a5c3edbb01c5f8d95437aefb3293f87119a844c2c462ebe1878382cae537324e"
SOURCE_COMMIT = "9e1ba9669437ea0ed628ef220e1b6e9b4ac83bf3"
WITNESSES = (
    (
        9246927185, (29, 443), (8, -6, -29, 192), 659, 7,
        (((1, 0), (1, 1), (2, 1)), ((7, 7), (-5, 2), (-7, 4))),
        5,
    ),
    (
        17407131733, (31, 389), (22, -51, -67, 530), 4570, 15,
        (((3, 0), (2, 3)), ((3, 14), (-15, -10))),
        2,
    ),
)


def norm_sq(value):
    real, imag = value
    return real * real + imag * imag


def row_norm_sq(row):
    return sum(map(norm_sq, row))


def inner(left, right):
    """Return left times the conjugate of right, as an integer pair."""
    real = imag = 0
    for (x, y), (u, v) in zip(left, right, strict=True):
        real += x*u + y*v
        imag += y*u - x*v
    return real, imag


def component_bound(*rows):
    return max(abs(part) for row in rows for entry in row for part in entry)


def bounded_factors(kernel, channels, limit):
    a, b, c, d = kernel
    # Simultaneous column rotations bring first-row entries to x > 0, y >= 0.
    # Sorting the columns by those entries fixes a first-row order.
    width = min(limit, isqrt(a))
    entries = [(0, 0)] + [
        (x, y) for x in range(1, width + 1) for y in range(width + 1)
        if x*x + y*y <= a
    ]
    second_width = min(limit, isqrt(d))
    second_entries = [
        (x, y) for x, y in product(range(-second_width, second_width + 1), repeat=2)
        if x*x + y*y <= d
    ]
    for first in combinations_with_replacement(entries, channels):
        if row_norm_sq(first) != a:
            continue
        head, (x, y) = first[:-1], first[-1]
        divisor = x*x + y*y
        for second_head in product(second_entries, repeat=channels - 1):
            head_norm = row_norm_sq(second_head)
            if head_norm > d:
                continue
            known_real, known_imag = inner(head, second_head)
            real, imag = b - known_real, c - known_imag
            # Recover v from (x + iy) conj(v) = real + i imag.
            u, real_remainder = divmod(x*real + y*imag, divisor)
            v, imag_remainder = divmod(y*real - x*imag, divisor)
            if real_remainder or imag_remainder or max(abs(u), abs(v)) > limit:
                continue
            if head_norm + u*u + v*v == d:
                yield first, (*second_head, (u, v))


def shell_checks(kernel):
    a, b, c, d = kernel
    if b >= 0 or c >= 0:
        raise ValueError("The following side tests are specialized to b, c < 0")
    intensity_product = a*d
    # The sloping sides require sqrt(3)*|c| <= |b| + sqrt(a*d).
    gap = 3*c*c - b*b - intensity_product
    in_c3 = 4*b*b <= intensity_product and (
        gap <= 0 or gap*gap <= 4*b*b*intensity_product
    )
    return {
        "in_C3_role_triangle": in_c3,
        "in_C4_role_diamond": (abs(b) + abs(c))**2 <= intensity_product,
        "equal_constant_modulus_19_state_remainder": (19**2 * (b*b + c*c)) % intensity_product,
    }


def certify(entry, rows, witness):
    ordinal, primes, kernel, det, limit, factor, expected_count = witness
    a, b, c, d = kernel
    search = entry["search"]
    (published,) = search["minimum_witnesses"]
    if (
        entry["ordinal"] != ordinal or tuple(entry["primes"]) != primes
        or tuple(published["a_b_c_d"]) != kernel or published["det_K"] != det
        or search["minimum_H"] != a + d or det != a*d - b*b - c*c or det <= 0
        or entry["zero"]["counts"] != [ordinal-1, ordinal]
    ):
        raise ValueError(f"Source witness mismatch at zero {ordinal}")

    first, second = factor
    channels = len(first)
    if (
        len(second) != channels or row_norm_sq(first) != a or row_norm_sq(second) != d
        or inner(first, second) != (b, c) or component_bound(first, second) != limit
    ):
        raise ValueError(f"Invalid Gaussian-integer factor at zero {ordinal}")

    # Rank two excludes a single column. A 3 mod 4 prime with odd valuation
    # excludes two columns, since det(U U*) is a Gaussian norm when U is square.
    two_columns_obstruction = det % 4 == 3 and all(det % n for n in range(2, isqrt(det) + 1))
    if channels != 2 + two_columns_obstruction:
        raise ValueError(f"Missing lower bound on channel count at zero {ordinal}")
    counts = {str(limit-1): 0, str(limit): 0}
    for candidate in bounded_factors(kernel, channels, limit):
        counts[str(limit)] += 1
        counts[str(limit-1)] += component_bound(*candidate) < limit
    if counts != {str(limit-1): 0, str(limit): expected_count}:
        raise ValueError(f"Unexpected bounded counts at zero {ordinal}: {counts}")

    return {
        "ordinal": ordinal,
        "primes": primes,
        "character_exponents_u_c_t": rows,
        "kernel_a_b_c_d": kernel,
        "determinant": det,
        "minimum_channels": channels,
        "minimum_component_bound_at_minimum_channels": limit,
        "gaussian_factor_real_imag_pairs": factor,
        "bounded_solution_counts_after_first_row_normalization": counts,
        "determinant_prime_obstruction_at_every_positive_integer_scale": two_columns_obstruction,
        "role_constraints": shell_checks(kernel),
        "published_zero_count_at_outer_endpoints": entry["zero"]["counts"],
        "published_height_dyadic_endpoints": entry["zero"]["height"],
        "published_readouts_times_denominator": {**published["readouts"], "J": published["J"]},
    }


def main():
    source = Path(__file__).with_name(SOURCE_NAME).read_bytes()
    if sha256(source).hexdigest() != SOURCE_SHA256:
        raise ValueError("Published minimum-trace source certificate has changed")
    data = json.loads(source)
    if data["character_rows"] != [2, 1, 0]:
        raise ValueError("Unexpected natural-source character order")
    result = {
        "source_commit": SOURCE_COMMIT,
        "source_certificate_sha256": SOURCE_SHA256,
        "source_readout_enclosure_denominator": data["rational_enclosure_denominator"],
        "kernels": [
            certify(entry, data["character_rows"], witness)
            for entry, witness in zip(data["ordinals"], WITNESSES, strict=True)
        ],
    }
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
