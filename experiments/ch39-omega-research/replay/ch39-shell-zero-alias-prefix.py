"""Verify the continuous height certificate, or rerun one selected strip."""

from argparse import ArgumentParser
from hashlib import sha256
import json
from pathlib import Path
import re
from runpy import run_path

from flint import acb, arb, ctx

HERE = Path(__file__).resolve().parent
SCANNER = run_path(str(HERE / "ch39-shell-zero-alias-census.py"))
SOURCE = HERE / "ch39-outer-actual-zero-exact-gauge.json"
STEM = "ch39-shell-zero-alias"
GRID = 2**52


def require(condition, message):
    if not condition:
        raise ValueError(message)


def load_json(path):
    def unique_keys(pairs):
        result = dict(pairs)
        require(len(result) == len(pairs), f"{path}: duplicate JSON keys")
        return result

    def reject_constant(value):
        raise ValueError(f"{path}: invalid JSON constant {value}")

    return json.loads(path.read_bytes(), object_pairs_hook=unique_keys, parse_constant=reject_constant)


def validate_strip(row, part):
    label = f"part {part}"
    require(isinstance(row, dict) and row.keys() == {
        "part", "height", "counted_height_windows", "trace", "hits"
    }, f"{label}: invalid strip fields")
    require(type(row["part"]) is int and row["part"] == part, f"{label}: mismatched number")
    left = SCANNER["limit_start"] + part * SCANNER["width"]
    right = min(SCANNER["limit_end"], left + SCANNER["width"])
    require(isinstance(row["height"], list) and all(type(x) is int for x in row["height"])
            and row["height"] == [left, right], f"{label}: mismatched endpoints")
    windows = row["counted_height_windows"]
    require(type(windows) is int and windows > 0, f"{label}: invalid count")
    require(isinstance(row["trace"], str) and re.fullmatch(r"[0-9a-f]{64}", row["trace"]),
            f"{label}: missing or invalid SHA-256 trace")
    require(isinstance(row["hits"], list), f"{label}: invalid hit list")
    previous = 0
    ctx.prec, ctx.threads = 160, 1
    for hit in row["hits"]:
        require(isinstance(hit, dict) and hit.keys() == {
            "ordinal", "dyadic_height", "raw_distance", "difference_nanoturns", "prime_two_turns"
        }, f"{label}: invalid hit fields")
        ordinal = hit["ordinal"]
        require(type(ordinal) is int and ordinal > previous, f"{label}: invalid hit ordinal")
        previous = ordinal
        ticks = hit["dyadic_height"]
        require(isinstance(ticks, list) and len(ticks) == 3 and all(type(x) is int for x in ticks),
                f"{label}: invalid dyadic height")
        lo, hi, exponent = ticks
        require(exponent == -52 and hi == lo + 1 and left * GRID < lo < hi < right * GRID,
                f"{label}: invalid hit endpoints")
        for key in ("raw_distance", "difference_nanoturns", "prime_two_turns"):
            require(isinstance(hit[key], str) and arb(hit[key]).is_finite(),
                    f"{label}: invalid {key} ball")


def summarize(strips, source):
    require(isinstance(strips, list) and 10 <= len(strips) <= SCANNER["parts"],
            "the snapshot must contain at least parts 0–9")
    total = 0
    hits = []
    for part, row in enumerate(strips):
        validate_strip(row, part)
        total += row["counted_height_windows"]
        for hit in row["hits"]:
            lo, hi, _ = hit["dyadic_height"]
            left, right = row["height"]
            # Reuse the scanner on an integer neighborhood of the reported zero.
            window = SCANNER["scan_range"](
                part, source, max(left, lo // GRID - 1), min(right, hi // GRID + 2)
            )
            require(hit in window["hits"], f"part {part}: hit did not replay: {hit['ordinal']}")
            require(not hits or hit["ordinal"] > hits[-1]["ordinal"], "hits out of global order")
            hits.append(hit)
    return {
        "strip_count": len(strips),
        "highest_contiguous_height": strips[-1]["height"][1],
        "counted_height_windows": total,
        "hits": hits,
    }


def endpoint_certificate(height):
    ctx.prec, ctx.threads = 160, 1
    ticks = [height * GRID - 1, height * GRID + 1]
    counts = [SCANNER["integer"]((arb(tick) / GRID).zeta_nzeros()) for tick in ticks]
    require(counts[0] == counts[1], f"zero in the endpoint neighborhood at {height}")
    ordinal = counts[0]
    neighbors = []
    scale = 10**12
    for n in (ordinal, ordinal + 1):
        gamma = acb.zeta_zero(n).imag
        lower = arb(gamma.lower() * scale).floor().unique_fmpz()
        upper = arb(gamma.upper() * scale).ceil().unique_fmpz()
        require(lower is not None and upper is not None, f"could not enclose zero {n}")
        neighbors.append({"ordinal": n, "height_decimal_ticks": [int(lower), int(upper), -12]})
    require(neighbors[0]["height_decimal_ticks"][1] < height * scale
            < neighbors[1]["height_decimal_ticks"][0], "neighbor enclosures do not separate endpoint")
    return {"height": height, "count_dyadic_ticks": [*ticks, -52],
            "counts_with_multiplicity": counts, "neighboring_zero_heights": neighbors}


def certificate(part=None, source=SOURCE):
    manifest = load_json(HERE / f"{STEM}-prefix.json")
    strips = manifest["strips"]
    require(sha256(source.read_bytes()).hexdigest() == manifest["reference_source_sha256"],
            "reference zero source does not match the manifest")
    summary = summarize(strips, source)
    require(strips[0] == load_json(HERE / f"{STEM}-first-strip.json"),
            "part 0 differs from the published first strip")
    require(manifest["summary"] == summary, "summary mismatch")
    missing = None if len(strips) == SCANNER["parts"] else len(strips)
    require(manifest["first_unavailable_part"] == missing, "prefix does not end at reported gap")
    expected = endpoint_certificate(summary["highest_contiguous_height"])
    require(manifest["endpoint"] == expected, "endpoint count or zero enclosures do not replay")
    if part is not None:
        require(0 <= part < len(strips), "part is outside the published prefix")
        require(SCANNER["scan"](part, source) == strips[part], f"part {part}: full scan mismatch")
    return summary


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--part", type=int)
    parser.add_argument("--source", type=Path, default=SOURCE)
    options = parser.parse_args()
    if not __debug__:
        parser.error("run without Python -O so the scan's mathematical checks stay enabled")
    print(json.dumps(certificate(options.part, options.source), indent=2))
