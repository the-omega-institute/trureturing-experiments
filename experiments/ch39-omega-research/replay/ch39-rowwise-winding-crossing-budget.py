"""Replay a Wilson crossing budget on the first 36 counted zeta zeros."""

from argparse import ArgumentParser
from collections import defaultdict
from fractions import Fraction
from hashlib import sha256
from importlib import import_module
import json
import os
from pathlib import Path
import runpy
import sys

for variable in ("BLIS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS",
                 "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[variable] = "1"
sys.dont_write_bytecode = True

from flint import arb, ctx


ROOT = Path(__file__).resolve().parent
POWERS = (1, 2, 3, 4)
ETA = Fraction(1, 32)
SOURCES = {
    "ch39-prime-clock-average-height-transport":
        "edcbf7f45464c855eaabb320e4474c88bd4c6f8d71e454e77ca1afbc66fb35fd",
    "ch39-first36-nine-primes-to-wilson":
        "6af8f36dea7c24827c9380cc4b9c5f40b603aae0a83f1e784832a570db15e15d",
    "ch39-rh-smoothing-wilson-density":
        "ebfa2b7fdf58d4eb0ec1d2f91caed3538b64ac81b080ce2c5e09b0f1b190af68",
    "ch39-free-torus-magnetic-cover":
        "87e1eff9afe6c818519f0bec0bd58eb7bad1029a529b3e3eefb48404a68c44b5",
    "ch39-free-reference-real-zero-candidates":
        "4ec4bc044d4617e66412498c8dea3b44b04304764ae1656ef3b3114891319d34",
    "ch39-free-reference-candidate-magnetic-index":
        "1445cec6836c1adf2080edeba32ee6f5a06746ec8375b7b50640783c9ccb8328",
}


def ball(value):
    return arb(value.numerator) / value.denominator


def load_sources():
    for name, expected in SOURCES.items():
        path = ROOT / f"{name}.py"
        assert sha256(path.read_bytes()).hexdigest() == expected, path
    return (
        import_module("ch39-prime-clock-average-height-transport"),
        import_module("ch39-rh-smoothing-wilson-density"),
        runpy.run_path(str(ROOT / "ch39-free-torus-magnetic-cover.py")),
        import_module("ch39-free-reference-real-zero-candidates"),
        import_module("ch39-free-reference-candidate-magnetic-index"),
    )


def products(cutoff):
    return sorted({h * k for h in range(1, cutoff + 1) for k in POWERS})


def displacement(actual, smooth):
    left, right = actual[0] - smooth[1], actual[1] - smooth[0]
    lower = 0 if left <= 0 <= right else min(abs(left), abs(right))
    return lower, max(abs(left), abs(right))


def kernel_bounds(links, omega):
    by_site = defaultdict(list)
    for left, right, _, p, q in links:
        for site in (left, right):
            by_site[site].append((p, q))
    p_max, q_max, speed_max = 0, 0, arb(0)
    for row in by_site.values():
        p_max += max(abs(p) for p, _ in row)
        q_max += max(abs(q) for _, q in row)
        speed_max = max(speed_max, sum(abs(p * omega[0] + q * omega[1])
                                       for p, q in row).upper())
    p_max *= 4
    q_max *= 4
    band = p_max * abs(omega[0]) + q_max * abs(omega[1])
    frequency = max(1, int(band.upper().ceil().unique_fmpz()))
    speed = int(speed_max.ceil().unique_fmpz())
    assert band < frequency and speed_max < speed
    return {
        "support_halfwidth": [p_max, q_max],
        "frequency_upper": frequency,
        "roots_per_short_interval": (2 * p_max + 1) * (2 * q_max + 1) - 1,
        "schur_height_lipschitz_upper": speed,
    }


def endpoint_comparison(certifier, data, omega, multiple, actual, smooth):
    records = []
    for left, right in (actual, smooth):
        height = ball(left).union(ball(right))
        record = certifier.certify(data, tuple(multiple * slope * height for slope in omega))
        assert record["status"] == "invertible", (multiple, record)
        records.append(record)
    assert records[0]["I"] == records[1]["I"], (multiple, records)
    return {"multiple": multiple, "index": records[0]["I"],
            "endpoint_schur_gaps_lower_e12": [r["schur_ticks"] for r in records]}


def main():
    if not __debug__:
        raise SystemExit("Replay requires Python assertions.")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("magnetic_certificate", type=Path,
                        help="Existing last-seven-smooth-nine-dec1-smooth.out")
    args = parser.parse_args()

    transport, prior, cover, clock, certifier = load_sources()
    height_data = transport.replay()
    scale, count = height_data["height_cell_denominator"], height_data["strip_count"]
    actual, smooth = (
        [tuple(Fraction(tick, scale) for tick in row) for row in height_data[key]]
        for key in ("actual_cells", "smooth_cells")
    )
    assert len(actual) == len(smooth) == count == 36
    displacements = list(map(displacement, actual, smooth))
    squared_lower = sum(lower**2 for lower, _ in displacements)
    squared_upper = sum(upper**2 for _, upper in displacements)
    long_rows = [n for n, (lower, _) in enumerate(displacements, 1) if lower > ETA]
    short_rows = [n for n, (_, upper) in enumerate(displacements, 1) if upper <= ETA]
    assert short_rows == [29] and len(long_rows) == 35

    ctx.prec, ctx.threads = 128, 1
    omega = tuple(2 * arb.pi() * slope for slope in clock.arb_slopes())
    base, hops, links, _ = cover["prepare"](cover["load_magnetic"]())
    assert base.nrows() == 1036 and len(links) == 425
    bounds = kernel_bounds(links, omega)
    data = base, ball(cover["INVERSE_ERROR"]), hops, links
    safe = [endpoint_comparison(certifier, data, omega, multiple, actual[28], smooth[28])
            for multiple in products(1)]

    witness = prior.witness(args.magnetic_certificate)
    rows = [json.loads(line) for line in args.magnetic_certificate.read_bytes().splitlines()]
    assert witness["powers"] == list(POWERS)
    for key, cell in (("prime_height", actual[-1]), ("smooth_height", smooth[-1])):
        endpoint = next(row for row in rows if row["kind"] == key and row["index"] == count)
        bracket = [Fraction(mantissa) * Fraction(2)**exponent
                   for mantissa, exponent in endpoint["dyadic_bounds"]]
        assert cell[0] <= bracket[0] < bracket[1] <= cell[1]
    indices = [witness["endpoints"][key]["indices"] for key in ("prime36", "smooth36")]
    different = [k for k, a, b in zip(POWERS, *indices, strict=True) if a != b]
    assert different == [2, 3, 4]
    assert displacements[-1][1] <= Fraction(1, 8)
    cutoff = witness["winding"]
    dilations = products(cutoff)
    assert all(cutoff * k in dilations for k in different)
    print(json.dumps({
        "count": count, "height_cell_denominator": scale, "kernel_bounds": bounds,
        "address_sha256": cover["EDGE_SHA"],
        "mean_square_enclosure": [str(squared_lower / count), str(squared_upper / count)],
        "M1": {"eta": str(ETA), "long_rows": long_rows, "clear_row": 29,
               "short_row_endpoint_certificates": safe,
               "union_upper": str(Fraction(len(long_rows), count))},
        "M75": {"eta": "1/8", "distinct_nonzero_absolute_dilations": len(dilations),
                "dilation_sum": sum(dilations), "witness_row": count, "windings": [-cutoff, cutoff],
                "different_powers": different, "endpoint_indices": indices,
                "union_lower": str(Fraction(1, count)),
                "certificate_sha256": witness["certificate_sha256"]},
    }, allow_nan=False, sort_keys=True))


if __name__ == "__main__":
    main()
