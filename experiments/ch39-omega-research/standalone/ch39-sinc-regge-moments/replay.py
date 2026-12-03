"""Enclose both finite neutral means and certify the Fourier band transitions."""

from argparse import ArgumentParser
from hashlib import sha256
import json
from math import isqrt
from pathlib import Path
from struct import Struct

from flint import acb, arb, ctx


CENTER = 1024
SCALE = 128
CUTS = {2048: 1561, 8192: 8049}
HEIGHT_BITS = 48
HEIGHT_SHA256 = "0fd7547e4476c8091581f315f4b3b96a5a68fc2b92048ffeea060e8ecab243b0"
RECORD = Struct(">QQ")
OUTPUT_SCALE = 10**15


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def ticks(value):
    scaled = value * OUTPUT_SCALE
    return [int(scaled.lower().floor().unique_fmpz()),
            int(scaled.upper().ceil().unique_fmpz())]


def prime_power_base(n):
    for divisor in range(2, isqrt(n) + 1):
        if n % divisor == 0:
            while n % divisor == 0:
                n //= divisor
            return divisor if n == 1 else None
    return n


def band_certificate(carrier):
    bands = {}
    for m in range(1, 14):
        width = arb(2 * m) / SCALE
        lower, upper = 19 * (-width).exp(), 19 * width.exp()
        first = int(lower.ceil().unique_fmpz())
        last = int(upper.floor().unique_fmpz())
        require(first - 1 < lower < first and last < upper < last + 1, f"band {m}")
        integers = list(range(first, last + 1))
        powers = {n: p for n in integers if (p := prime_power_base(n)) is not None}
        require((list(powers) == [19]) == (m <= 7), f"prime powers at m={m}")
        bands[m] = {"integers": integers, "prime_powers_and_bases": powers}

    require(17 in bands[8]["prime_powers_and_bases"], "prime 17 enters at m=8")
    require(23 in bands[13]["prime_powers_and_bases"], "prime 23 enters at m=13")
    require(44 < 64 * arb(2).log() < 45, "first unmodulated prime")
    require(188 < 64 * carrier < 189, "first overlap of the two packets")
    require(12 < 64 * carrier, "no overlap for m=8 through 12")
    phases_23 = [((arb(23).log() + sign * carrier) * CENTER).cos() for sign in (-1, 1)]
    require(all(value > 0 for value in phases_23), "both cosine factors for prime 23")
    return {
        "bands": bands,
        "prime_23_cosine_ticks": [ticks(value) for value in phases_23],
        "first_unmodulated_prime_m": 45,
        "first_packet_overlap_m": 189,
    }


def actual_boxes(path):
    data = path.read_bytes()
    require(sha256(data).hexdigest() == HEIGHT_SHA256, "pinned height table digest")
    count = max(CUTS.values())
    require(len(data) == count * RECORD.size, "height table size")
    zeros = acb.zeta_zeros(1, count + 1)
    require(len(zeros) == count + 1, "FLINT returned zero count")
    require(all(z.real == arb(1) / 2 and z.imag.is_finite() for z in zeros),
            "critical-line isolate")
    require(all(a.imag < b.imag for a, b in zip(zeros, zeros[1:])),
            "distinct ordered isolates")
    for cutoff, prefix in CUTS.items():
        require(zeros[prefix - 1].imag < cutoff < zeros[prefix].imag, f"boundary {cutoff}")
        require(arb(cutoff).zeta_nzeros() == prefix, f"total strip count at {cutoff}")

    boxes = []
    for (entry, _), zero in zip(RECORD.iter_unpack(data), zeros[:-1], strict=True):
        lower = arb(entry) / 2**HEIGHT_BITS
        upper = arb(entry + 1) / 2**HEIGHT_BITS
        require(lower < zero.imag < upper, f"pinned ordinate box {len(boxes) + 1}")
        boxes.append(lower.union(upper))
    return boxes


def finite_means(heights, carrier):
    windows = {m: arb(0) for m in (2, 3)}
    harmonics = {m: arb(0) for m in windows}
    cutoff_at = {count: height for height, count in CUTS.items()}
    rows = {}

    for n, height in enumerate(heights, 1):
        cosine = (height * carrier).cos()
        terms = [((height + shift) / SCALE).sinc() for shift in (-CENTER, CENTER)]
        for m in windows:
            weight = sum(term**(2 * m) for term in terms)
            windows[m] += weight
            harmonics[m] += weight * cosine
        if n in cutoff_at:
            require(all(weight > 0 for weight in windows.values()), "positive normalizers")
            means = {m: (145 + 17 * harmonics[m] / windows[m]) / 162 for m in windows}
            delta = means[3] - means[2]
            require(delta > 0, f"strict increase at {cutoff_at[n]}")
            rows[cutoff_at[n]] = {
                "positive_zeros": n,
                "means_ticks": {m: ticks(mean) for m, mean in means.items()},
                "m3_minus_m2_ticks": ticks(delta),
                "positive_window_sums_ticks": {m: ticks(weight) for m, weight in windows.items()},
            }

    require(rows.keys() == CUTS.keys(), "all finite cutoffs")
    return rows


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("heights", type=Path, help="immutable heights.u64be from the pinned source")
    args = parser.parse_args()
    ctx.prec = 192
    ctx.threads = 1
    carrier = arb(19).log()
    bands = band_certificate(carrier)
    heights = actual_boxes(args.heights)
    print(json.dumps({
        "interval_tick": "1e-15",
        "height_table_sha256": HEIGHT_SHA256,
        "height_table_dyadic_bits": HEIGHT_BITS,
        "fourier": bands,
        "cutoffs": finite_means(heights, carrier),
    }, indent=2))


if __name__ == "__main__":
    main()
