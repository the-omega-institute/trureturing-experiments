"""Replay the 89-strip receipt and optionally recompute its independently sampled strip."""

from argparse import ArgumentParser
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

import flint
from flint import acb, arb, ctx


HERE = Path(__file__).resolve().parent
STEM = "ch39-shell-zero-alias-prefix-000-088"
LEGACY = run_path(str(HERE / "ch39-shell-zero-alias-prefix.py"))
SCANNER = LEGACY["SCANNER"]
SOURCE = LEGACY["SOURCE"]
load_json = LEGACY["load_json"]
require = LEGACY["require"]
integer = SCANNER["integer"]
GRID = LEGACY["GRID"]
PRECISIONS = (112, 192)
SAMPLE_PART = 40
SAMPLE_COUNT_PRECISION = 112
GEOMETRY_PRECISION = 160
FIRST_HEIGHT = 1_100_000_000
FINAL_HEIGHT = 23_350_000_000
STRIP_COUNT = 89
FINAL_COUNT = 78_175_359_051

SOURCE_PIN = "e96b1c4299e8f3daeb816586f973f72a20150140"
SOURCE_SHA256 = {
    "ch39-actual-zero-clock-neighbor.py": "cc69be2d5a0a3855624f1b8a9964c91bb8d34ab0ff328b4a1a230d9e4e732239",
    "ch39-shell-clock-holonomy.py": "47747b46cdfcc7ea4af120042b2fd9a99de3b5bbd317c71cd944bff5c9daab84",
    "ch39-shell-clock-transfer-map.py": "e2736f45ce7d220bcc43fdf770791ac601570376481b792aecce6a9e964329a9",
    "ch39-raw-moment-zero-id.py": "ba2461958af3f699de4d5e298c47c3cb3dfc2e10afffbbaa06ea7189322299f5",
    "ch39-raw-moment-zero-id.json": "eccc659b233277047e0b0f2dc09338b0de87f0160615094dc6a7149ed3ed6254",
    "ch39-raw-moment-zero-id.md": "187954367c97f8f7e7c9fa04166c11dfefdf7478b1beed3993994275998b89ae",
    "ch39-outer-actual-zero-exact-gauge.json": "d50f9b739ce9639d077b33c7df8a29b3417e14b66af232e894e89e9dbe940616",
    "ch39-shell-zero-alias-census.py": "fba1db7afa0121691fb6f266d29beb27ff3b0aede12898f946679b428ed895d3",
    "ch39-shell-zero-alias-first-strip.json": "3249aa306e8918c6487f0edde4dc2a810f10fc1a0ffe75ac9ff765af5880600c",
    "ch39-shell-zero-alias-prefix.py": "d5cf482bd161d633bf4e6dc1561ebaa49f1a69e31f07824f42f82f336b9af658",
}


def verify_sources():
    for filename, digest in SOURCE_SHA256.items():
        require(sha256((HERE / filename).read_bytes()).hexdigest() == digest,
                f"source differs from {SOURCE_PIN}: {filename}")


def zero_count(tick, precision):
    ctx.prec, ctx.threads = precision, 1
    return integer((arb(tick) / GRID).zeta_nzeros())


def endpoints():
    result = []
    for height, expected in ((FIRST_HEIGHT, 3_147_888_831), (FINAL_HEIGHT, FINAL_COUNT)):
        ticks = [height * GRID + offset for offset in (-1, 0, 1)]
        counts = {str(precision): [zero_count(tick, precision) for tick in ticks]
                  for precision in PRECISIONS}
        require(all(row == [expected] * len(ticks) for row in counts.values()),
                f"zero counts disagree near {height}: {counts}")
        neighbors = LEGACY["endpoint_certificate"](height)
        require(neighbors["counts_with_multiplicity"] == [expected, expected],
                f"legacy endpoint count disagrees near {height}")
        result.append({
            "height": height,
            "count_dyadic_ticks": [*ticks, -52],
            "counts_with_multiplicity_by_precision_bits": counts,
            "neighboring_zero_heights": neighbors["neighboring_zero_heights"],
        })
    return result


def direct_windings(first, last, ratio, offset, radius):
    """Enclose every compatible second-clock integer for each first-clock integer."""
    scale = 2**64
    half_width = (1 + abs(ratio)) * radius
    require(first >= 0 and radius > 0, "unsupported phase lift range")
    lower_step = integer((ratio * scale).lower().floor())
    upper_step = integer((ratio * scale).upper().ceil())
    lower = first * lower_step + integer(((offset - half_width) * scale).lower().floor())
    upper = first * upper_step + integer(((offset + half_width) * scale).upper().ceil())
    for first_turn in range(first, last + 1):
        for second_turn in range(-((-lower) // scale), upper // scale + 1):
            yield first_turn, second_turn
        lower += lower_step
        upper += upper_step


def sample_strip():
    """Independently enumerate all lifts and recompute every retained window in part 40."""
    verify_sources()
    left = FIRST_HEIGHT + SAMPLE_PART * SCANNER["width"]
    right = left + SCANNER["width"]
    ctx.prec, ctx.threads = GEOMETRY_PRECISION, 1
    radius = arb(1) / 20_000
    threshold = arb(2) / 100_000
    record = load_json(SOURCE)["actual_zeros"]["2852211511"]["arithmetic"]
    bounds = [arb(str(m)) * arb(2)**e for m, e in record["height_dyadics"]]
    reference = bounds[0].union(bounds[1])
    circular = SCANNER["clock"]["circular"]
    full_turn = 2 * arb.pi()

    def angle(n):
        return (1 - arb(n) / 1734).acos()

    def phasor(x):
        return acb(0, full_turn * x).exp()

    a = (angle(724) - angle(244)) / full_turn
    b = (angle(724) - angle(804)) / full_turn
    require(a > 0 and b < 0, "unexpected clock frequency signs")
    phase_1, phase_2 = circular(a * reference), circular(b * reference)
    coefficients = SCANNER["native"]["coefficients"](arb(0), arb(0))
    base_1, base_2 = phasor(phase_1), phasor(phase_2)
    rotated = [(c1 * base_1, c12 * base_1 * base_2.conjugate(), c2 * base_2)
               for c1, c12, c2 in coefficients.values()]

    def station_differences(height):
        du, dd = circular(a * height - phase_1), circular(b * height - phase_2)
        z1, z12, z2 = (phasor(turns) - 1 for turns in (du, du - dd, dd))
        return [2 * abs((c1 * z1 + c12 * z12 + c2 * z2).real)
                for c1, c12, c2 in rotated]

    ratio = b / a
    first = integer((a * left - phase_1 - radius).lower().floor())
    last = integer((a * right - phase_1 + radius).upper().ceil())
    windows = []
    # b*h = (b/a)*(k + phase_1 + error_1) = j + phase_2 + error_2.
    offset = ratio * phase_1 - phase_2
    for k, j in direct_windings(first, last, ratio, offset, radius):
        lower = max(((k + phase_1 - radius) / a).lower(),
                    ((j + phase_2 + radius) / b).lower(), arb(left))
        upper = min(((k + phase_1 + radius) / a).upper(),
                    ((j + phase_2 - radius) / b).upper(), arb(right))
        if upper < lower:
            continue
        x = integer((lower * GRID).floor()) - 1
        y = integer((upper * GRID).ceil()) + 1
        window = (arb(x) / GRID).union(arb(y) / GRID)
        if not any(delta > threshold for delta in station_differences(window)):
            windows.append((x, y))
    windows.sort()
    require(all(end < start for (_, end), (start, _) in zip(windows, windows[1:])),
            "sample windows overlap")

    require(len(windows) == 1748, f"expected 1748 sample windows, enumerated {len(windows)}")
    trace = sha256()
    checked_ordinals = 0
    for x, y in windows:
        n1 = zero_count(x, SAMPLE_COUNT_PRECISION)
        n2 = zero_count(y, SAMPLE_COUNT_PRECISION)
        require(n1 <= n2, "zero count decreases within a window")
        trace.update(f"{x} {y} {n1} {n2}\n".encode("ascii"))
        for ordinal in range(n1 + 1, n2 + 1):
            checked_ordinals += 1
            lo, hi = x, y
            while hi - lo > 1:
                mid = (lo + hi) // 2
                if zero_count(mid, SAMPLE_COUNT_PRECISION) < ordinal:
                    lo = mid
                else:
                    hi = mid
            ctx.prec = GEOMETRY_PRECISION
            gamma = (arb(lo) / GRID).union(arb(hi) / GRID)
            if gamma < left or gamma > right:
                continue
            require(left < gamma < right, f"sample ordinal {ordinal} overlaps a strip edge")
            require(any(delta > threshold for delta in station_differences(gamma)),
                    f"sample ordinal {ordinal} could not be excluded")
    return {
        "receipt": {"part": SAMPLE_PART, "height": [left, right],
                    "counted_height_windows": len(windows), "trace": trace.hexdigest(), "hits": []},
        "first_clock_integer_lifts": last - first + 1,
        "zero_ordinals_checked_in_sample_windows": checked_ordinals,
        "precisions_bits": {"geometry": GEOMETRY_PRECISION, "zero_count": SAMPLE_COUNT_PRECISION},
    }


def strip_rows_sha256(strips):
    return sha256((json.dumps(strips, sort_keys=True, separators=(",", ":")) + "\n").encode()).hexdigest()


def certificate(recompute_sample=False):
    verify_sources()
    manifest = load_json(HERE / f"{STEM}.json")
    require(manifest["source_pin"] == SOURCE_PIN and manifest["source_sha256"] == SOURCE_SHA256,
            "source pin mismatch")
    strips = manifest["strips"]
    summary = LEGACY["summarize"](strips, SOURCE)
    require(summary == manifest["summary"] == {
        "strip_count": STRIP_COUNT, "highest_contiguous_height": FINAL_HEIGHT,
        "counted_height_windows": 155_337, "hits": [],
    }, "invalid 89-strip summary")
    require(strips[0] == load_json(HERE / "ch39-shell-zero-alias-first-strip.json"),
            "the first strip differs from the published first-strip record")
    require(manifest["strip_rows_sha256"] == strip_rows_sha256(strips), "receipt row digest mismatch")
    require(manifest["endpoints"] == endpoints(), "endpoint computations differ from the receipt")

    prior = manifest["prior_public_prefix"]
    current_legacy = HERE / "ch39-shell-zero-alias-prefix.json"
    current_strips = load_json(current_legacy)["strips"]
    overlap = min(len(current_strips), len(strips))
    require(overlap >= 16 and current_strips[:overlap] == strips[:overlap],
            "the archive's legacy manifest disagrees on the shared range")
    size = prior["strip_count"]
    require(16 <= size < STRIP_COUNT and prior["highest_contiguous_height"] == strips[size - 1]["height"][1]
            and prior["strip_rows_sha256"] == strip_rows_sha256(strips[:size]),
            "invalid commitment to the prior public prefix")
    if current_legacy.name == Path(prior["path"]).name and len(current_strips) == size:
        require(sha256(current_legacy.read_bytes()).hexdigest() == prior["sha256"],
                "the archived prior prefix differs from the public commitment")

    sample = manifest["independent_sample"]
    require(sample["receipt"] == strips[SAMPLE_PART] and sample["precisions_bits"] == {
        "geometry": GEOMETRY_PRECISION, "zero_count": SAMPLE_COUNT_PRECISION,
    }, "invalid sampled strip receipt")
    if recompute_sample:
        require(sample_strip() == sample, "independent full strip differs from the recorded sample")
    return {"summary": summary, "endpoints": manifest["endpoints"],
            "independent_full_strip_recomputed": SAMPLE_PART if recompute_sample else None,
            "independent_full_strip_recorded": SAMPLE_PART}


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--sample", action="store_true", help="recompute every window in full strip 40")
    args = parser.parse_args()
    if not __debug__:
        parser.error("run without Python -O so the pinned numerical checks stay enabled")
    print(json.dumps(certificate(args.sample), indent=2))
