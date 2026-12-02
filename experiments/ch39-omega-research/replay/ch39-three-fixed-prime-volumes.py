#!/usr/bin/env python3
"""Replay the determinant constraint for three fixed natural prime sources."""

from argparse import ArgumentParser
from contextlib import redirect_stdout
from fractions import Fraction
from hashlib import sha256
from itertools import combinations
import json
from math import prod
from pathlib import Path
from runpy import run_path
import sys

from flint import acb, arb, ctx

HERE = Path(__file__).resolve().parent
PHASES = ("ch39-two-clocks-prime-phases.py",
          "b9dc323da87b5e42e637e058197c735c73375d09d027bfd5f2a638010a5380ab")
STIFFNESS = ("ch39-actual-phase-609-stiffness.json",
             "2a005678dc14869808d05c9f40ee6880ac80b779ec0ef101882af328c3731829")
TWO_PRIMES = ("ch39-natural-coherent-two-prime-five-zeros.py",
              "7c4ae58a80ea48fe793a88141cab61993d6f6d5102fce2e79036f0674c81022d")
PRIMES = (2, 3, 5)
ORDINALS = (8533062591, 9246927185, 11261467729, 17407131733)
ANGLES = ("0.22704", "0.04275", "0.00377", "1.139")
# Antusch, Hinze and Saad, Table 2, the 1 TeV column, in Yukawa units.
YUKAWA = (("0.0000135", "0.0000002"),
          ("0.000268", "0.000003"),
          ("0.01401", "0.00009"))
TICKS = 10**24


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def checked_path(source):
    name, digest = source
    path = HERE / name
    require(sha256(path.read_bytes()).hexdigest() == digest, f"input digest: {name}")
    return path


def real(value):
    f = Fraction(value)
    return arb(f.numerator) / f.denominator


def outward(value):
    scaled = value * TICKS
    return [int(scaled.lower().floor().unique_fmpz()),
            int(scaled.upper().ceil().unique_fmpz())]


def native_volume(height):
    nodes = [(acb(-arb(1) / 2, -height) * arb(p).log()).exp() for p in PRIMES]
    squared_volume = prod(abs(q - p)**2 for p, q in combinations(nodes, 2))
    require(squared_volume > 0, "Vandermonde volume")
    return squared_volume


def certified_volumes():
    phases = run_path(str(checked_path(PHASES)))
    original, pairs = (phases["load_source"](*source) for source in phases["SOURCES"])
    outer_den = pairs["DYADIC_DENOMINATOR"]
    outer_rows = {row[2]: row[4] for row in pairs["WITNESSES"]}
    stiffness = json.loads(checked_path(STIFFNESS).read_text())
    inner_rows = {row["ordinal"]: row for row in stiffness["witnesses"]}
    require(set(outer_rows) == set(inner_rows) == set(ORDINALS), "four original gauge candidates")
    results = {}
    for ordinal in ORDINALS:
        outer_ticks = outer_rows[ordinal]
        inner_ticks = inner_rows[ordinal]["height_dyadic_ticks"]
        inner_den = inner_rows[ordinal]["height_dyadic_denominator"]
        outer = tuple(arb(t) / outer_den for t in outer_ticks)
        inner = tuple(arb(t) / inner_den for t in inner_ticks)
        # The original verifier checks dyadic nesting, full-band counts, and inner Hardy signs.
        height = phases["zero_height"](ordinal, outer, inner, original["hardy_sign"])
        volume = native_volume(height)
        results[ordinal] = (volume, {
            "ordinal": ordinal,
            "outer_height_dyadic": [outer_ticks, outer_den],
            "full_strip_counts": [ordinal - 1, ordinal],
            "inner_height_dyadic": [inner_ticks, inner_den],
            "inner_hardy_signs": [original["hardy_sign"](t) for t in inner],
            "squared_volume_ticks": outward(volume),
        })
    return results


def box_ratio(b, low, high):
    return prod((upper - b) / (lower - b) for lower, upper in zip(low, high, strict=True))


def baseline_crossing(ratio_ticks, low, high):
    """Bracket the unique common baseline where the Table 2 box reaches the ratio."""
    def adjacent_ticks(target):
        left, right = 0, int(low[0] * TICKS)
        require(Fraction(right, TICKS) == low[0], "light lower edge on the baseline grid")
        while right - left > 1:
            middle = (left + right) // 2
            if box_ratio(Fraction(middle, TICKS), low, high) < target:
                left = middle
            else:
                right = middle
        return left, right

    lower, upper = (Fraction(v, TICKS) for v in ratio_ticks)
    if upper <= box_ratio(0, low, high):
        return None
    require(lower > box_ratio(0, low, high), "strict decision at the zero baseline")
    return [adjacent_ticks(lower)[0], adjacent_ticks(upper)[1]]


def certificate():
    ctx.prec, ctx.threads = 256, 1
    two_prime = run_path(str(checked_path(TWO_PRIMES)))
    light = two_prime["light_squared"](tuple(map(real, ANGLES)))
    central_ratios = []
    for i, j in combinations(range(3), 2):
        require(light[i] > light[j] > 0, "strict central light-column component order")
        ratio = light[i] / light[j]
        integer_below = ratio.floor().unique_fmpz()
        require(integer_below is not None and integer_below < ratio < integer_below + 1,
                "central endpoint ratio strictly between integers")
        central_ratios.append({"pdg_rows": ["uct"[i], "uct"[j]], "ratio_ticks": outward(ratio)})

    mass = [(Fraction(y), Fraction(error)) for y, error in YUKAWA]
    low = [(y - err)**2 for y, err in mass]
    high = [(y + err)**2 for y, err in mass]
    require(0 < low[0] < high[0] < low[1] < high[1] < low[2] < high[2], "ordered mass box")
    data = certified_volumes()
    volumes = {n: volume for n, (volume, _) in data.items()}
    allowed_at_zero = box_ratio(0, low, high)
    pair_rows = []
    for n, m in combinations(ORDINALS, 2):
        require(volumes[n] > volumes[m] or volumes[m] > volumes[n], "strict volume separation")
        ratio = volumes[n] / volumes[m]
        r = ratio if volumes[n] > volumes[m] else 1 / ratio
        require(r > 1, "strict pair ratio")
        scale = (r.log() / 6).exp()
        crossing = baseline_crossing(outward(r), low, high)
        pair_rows.append({
            "n": n, "m": m,
            "volume_n_over_m_ticks": outward(ratio),
            "larger_over_smaller_volume_ticks": outward(r),
            "zero_baseline_table2_excluded": crossing is not None,
            "min_common_relative_yukawa_tolerance_b0_ticks": outward((scale - 1) / (scale + 1)),
            "compensating_mass_scale_n_over_m_ticks": outward((-ratio.log() / 6).exp()),
            "baseline_crossing_ticks": crossing,
        })

    minimum = min(volumes, key=lambda n: volumes[n].mid())
    maximum = max(volumes, key=lambda n: volumes[n].mid())
    require(all(volumes[minimum] < volumes[n] for n in volumes if n != minimum)
            and all(volumes[n] < volumes[maximum] for n in volumes if n != maximum),
            "unique extreme volumes")
    return {
        "arb_bits": ctx.prec,
        "readout_denominator": TICKS,
        "primes": PRIMES,
        "frozen_height_input": "0ad0dd21ab943162186ff0a8b0839c41c4b59f37",
        "central_ckm_angles_rad": ANGLES,
        "central_light_component_ratios": central_ratios,
        "table2_url": "https://arxiv.org/html/2510.01312v2#Sx1.T2",
        "table2_scale_TeV": 1,
        "table2_down_yukawa_centers_and_marginal_errors": YUKAWA,
        "table2_down_squared_yukawa_box": [[str(lo), str(hi)] for lo, hi in zip(low, high)],
        "zero_baseline_determinant_box_exact": [str(prod(low)), str(prod(high))],
        "zero_baseline_max_table2_ratio_ticks": outward(real(allowed_at_zero)),
        "light_lower_and_upper_square_ticks": [int(low[0] * TICKS), int(high[0] * TICKS)],
        "volumes": [record for _, record in data.values()],
        "pairs": pair_rows,
        "all_four_limiting_volume_pair": sorted((minimum, maximum)),
    }


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--compare", type=Path, help="compare with the published JSON")
    args = parser.parse_args()
    # The reused zero verifier reports its diagnostics on stdout.
    with redirect_stdout(sys.stderr):
        result = json.dumps(certificate(), indent=2) + "\n"
    if args.compare:
        require(args.compare.read_text() == result, "published JSON differs")
        print(f"Verified {args.compare.name}")
    else:
        sys.stdout.write(result)


if __name__ == "__main__":
    main()
