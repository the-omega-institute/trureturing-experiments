"""Check the 19:1 sign bit on the two fixed zeta-zero height brackets."""

from argparse import ArgumentParser
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path

SOURCE_COMMIT = "ff96ff0f69548b4e759fb0ce6e395c471e931b14"
CENSUS_SHA256 = "84b1ac1e71c9ef23f7c9660b78392ae3acd81a6136af8c2de6929a02e2b20ee3"
PREFIX_SHA256 = "eccc659b233277047e0b0f2dc09338b0de87f0160615094dc6a7149ed3ed6254"
PREFIX_END, HEIGHT_LIMIT = 1_100_000_000, 300_000_000_000
HEIGHT_BITS = 52
TOLERANCE = Fraction(1, 100_000)
OUTPUT_SCALE = 10**12
LOG_SCALE = 1 << 192
FIXED_SCALE = 1 << 325
TERMS = 56
DOUBLINGS = 100

REFERENCE = 2_852_211_511
ALIAS = 766_838_725_799
HEIGHT_TICKS = {
    REFERENCE: (4512085085374660267600152, 4512085085374660267600153),
    ALIAS: (934484258580389246494100978, 934484258580389246494100979),
}
EXPECTED_COSINE = {
    REFERENCE: (-882453126130, -882453126129),
    ALIAS: (826326457424, 826326457425),
}


def require(condition, message):
    if not condition:
        raise ValueError(message)


def floor(value):
    return value.numerator // value.denominator


def outward_ticks(lo, hi, scale):
    return floor(lo * scale), -floor(-hi * scale)


def log_bounds(z):
    """Bound log((1+z)/(1-z)) by integrating a finite geometric series."""
    partial = 2 * sum(z**(2*j + 1) / (2*j + 1) for j in range(TERMS))
    remainder = 2 * z**(2*TERMS + 1) / ((2*TERMS + 1) * (1 - z*z))
    return partial, partial + remainder


def log19_ticks():
    lo2, hi2 = log_bounds(Fraction(1, 3))
    lo_ratio, hi_ratio = log_bounds(Fraction(3, 35))
    return outward_ticks(4*lo2 + lo_ratio, 4*hi2 + hi_ratio, LOG_SCALE)


def cosine_bounds(lo, hi):
    """Apply the Taylor and double-angle bounds proved in README.md."""
    midpoint = (lo + hi) / 2
    radius = (hi - lo) / 2
    y = midpoint / (1 << DOUBLINGS)

    def clamp(ticks):
        return max(-FIXED_SCALE, min(FIXED_SCALE, ticks))

    ticks = clamp(floor(FIXED_SCALE * (1 - y*y / 2)))
    for _ in range(DOUBLINGS):
        ticks = clamp((2*ticks*ticks) // FIXED_SCALE - FIXED_SCALE)

    amplify = 4**DOUBLINGS
    rounding = Fraction((4*amplify - 1) // 3, FIXED_SCALE)
    error = radius + amplify * y**4 / 24 + rounding
    center = Fraction(ticks, FIXED_SCALE)
    return center - error, center + error


def read_pinned_json(path, expected_sha256):
    data = path.read_bytes()
    require(sha256(data).hexdigest() == expected_sha256, f"{path}: SHA-256 differs from pin")
    return json.loads(data, parse_float=Fraction)


def decimal_ball(text):
    # Parse the two specific source balls as exact decimal rationals.
    center, radius = text.removeprefix("[").removesuffix("]").split(" +/- ")
    center, radius = Fraction(center), Fraction(radius)
    return center - radius, center + radius


def check_sources(census_path, prefix_path):
    census = read_pinned_json(census_path, CENSUS_SHA256)
    prefix = read_pinned_json(prefix_path, PREFIX_SHA256)
    prefix_lo, _ = decimal_ball(prefix["critical_error_lower"])
    require(prefix["ordinal"] == REFERENCE and prefix["height_upper"] == PREFIX_END
            and prefix["native_five_sites"] == [0, 6, 9, 11, 14]
            and prefix_lo > TOLERANCE, "lower-height threshold differs")

    assembly = census["assembly"]
    require(assembly["height"] == [PREFIX_END, HEIGHT_LIMIT], "census domain differs")
    parts = assembly["parts"]
    width = 250_000_000
    part_count = (HEIGHT_LIMIT - PREFIX_END + width - 1) // width
    require(len(parts) == part_count == assembly["strip_count"],
            "strip count differs")
    for index, part in enumerate(parts):
        start = PREFIX_END + width * index
        stop = min(start + width, HEIGHT_LIMIT)
        require(part["part"] == index and part["height"] == [start, stop],
                f"strip {index}: index or bounds differ")
    hits = census["independently_replayed_hit_witnesses"]
    require([hit["ordinal"] for hit in hits] == [ALIAS]
            and hits == assembly["hits"] == [hit for part in parts for hit in part["hits"]],
            "census hit list differs")
    for ordinal, witness in zip((REFERENCE, ALIAS), (census["reference_self_match"], hits[0])):
        require(witness["ordinal"] == ordinal
                and witness["dyadic_height"] == [*HEIGHT_TICKS[ordinal], -HEIGHT_BITS]
                and witness["height_endpoint_counts"] == [ordinal - 1, ordinal],
                f"ordinal {ordinal}: height bracket or counts differ")
    _, alias_hi = decimal_ball(hits[0]["direct_19x19"]["sup_distance"])
    require(alias_hi < 2*TOLERANCE, "alias overlap at the original tolerance differs")


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--sources", nargs=2, type=Path, metavar=("CENSUS", "PREFIX"))
    args = parser.parse_args()

    log_ticks = log19_ticks()
    log_lo, log_hi = (Fraction(tick, LOG_SCALE) for tick in log_ticks)
    require(0 < log_lo < log_hi < 3, "log(19) bounds differ")

    cosine = {}
    observed = {}
    bits = {}
    noise_ticks = -floor(-TOLERANCE * OUTPUT_SCALE)
    for ordinal, (lo_tick, hi_tick) in HEIGHT_TICKS.items():
        require(0 < lo_tick < hi_tick <= HEIGHT_LIMIT << HEIGHT_BITS, "height bounds differ")
        lo = Fraction(lo_tick, 1 << HEIGHT_BITS) * log_lo
        hi = Fraction(hi_tick, 1 << HEIGHT_BITS) * log_hi
        cos_lo, cos_hi = cosine_bounds(lo, hi)
        cosine[ordinal] = outward_ticks(cos_lo, cos_hi, OUTPUT_SCALE)
        require(cosine[ordinal] == EXPECTED_COSINE[ordinal], f"ordinal {ordinal}: cosine bounds differ")

        cos_lo_tick, cos_hi_tick = cosine[ordinal]
        observed[ordinal] = (cos_lo_tick - noise_ticks, cos_hi_tick + noise_ticks)
        require(observed[ordinal][1] < 0 or observed[ordinal][0] > 0, "sign is unresolved")
        bits[ordinal] = int(observed[ordinal][0] > 0)
    require(bits == {REFERENCE: 0, ALIAS: 1}, "the reference bit does not exclude the alias")

    if args.sources:
        check_sources(*args.sources)
    print(json.dumps({
        "source_commit": SOURCE_COMMIT,
        "source_files_checked": args.sources is not None,
        "log19_numerators_over_2_pow_192": log_ticks,
        "cosine_ticks_1e_minus_12": cosine,
        "cosine_after_additive_error_ticks_1e_minus_12": observed,
        "sign_bits": bits,
    }, sort_keys=True))


if __name__ == "__main__":
    main()
