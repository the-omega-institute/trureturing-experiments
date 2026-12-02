#!/usr/bin/env python3
"""Certify the p=2,3,5 phases at the six published gauge witnesses."""

from decimal import Decimal
from hashlib import sha256
from pathlib import Path
from runpy import run_path

from flint import arb, ctx

ROOT = Path(__file__).resolve().parent
SOURCES = (
    ("ch39-two-fixed-mass-actual-zeros.py",
     "674c5728b57fd65c313c098069693a6f127e72a6e6bf361a91399182f95868e6"),
    ("ch39-three-scale-reflected-zero-pairs.py",
     "9b2a8ed01d3855e841b8c79a0f9aa55bb5cef98a2ab6a3b333d6f5dc39171473"),
)
PRIMES = (2, 3, 5)
DECIMAL_PLACES = 6


def require(condition, message):
    if not condition:
        raise RuntimeError(message)


def load_source(name, digest):
    path = ROOT / name
    require(sha256(path.read_bytes()).hexdigest() == digest, f"source digest: {name}")
    return run_path(str(path))


def zero_height(n, count_box, phase_box, hardy_sign):
    left, right = count_box
    lo, hi = phase_box
    require(all(t.is_exact() for t in (left, right, lo, hi)), f"dyadic endpoints for {n}")
    require(left <= lo < hi <= right, f"nested height boxes for {n}")
    counts = (left.zeta_nzeros(), right.zeta_nzeros())
    require(all(count.is_exact() for count in counts) and counts == (n - 1, n),
            f"full-strip counts for {n}: {counts}")
    signs = (hardy_sign(lo), hardy_sign(hi))
    require(signs[0] == -signs[1], f"Hardy signs for {n}: {signs}")
    print(f"{n}: N=({n - 1}, {n}), inner Hardy Z signs={signs}", flush=True)
    return lo.union(hi)


def outer_phase_box(k, bounds):
    # Invert the published narrow d enclosure and round outward to a dyadic box.
    theta724, theta804 = ((1 - arb(s) / 1734).acos() for s in (724, 804))
    speed = (theta804 - theta724) / (2 * arb.pi())
    scale = 2**70
    lo = ((k - arb(bounds[1])) / speed * scale).lower().floor().unique_fmpz()
    hi = ((k - arb(bounds[0])) / speed * scale).upper().ceil().unique_fmpz()
    require(lo is not None and hi is not None, "integer endpoints for outer phase box")
    return arb(lo) / scale, arb(hi) / scale


def display_coordinate(value):
    scale = 10**DECIMAL_PLACES
    center = (value.mid() * scale + arb(1) / 2).floor().unique_fmpz()
    require(center is not None, "decimal coordinate center")
    radius = arb(1) / scale
    require(abs(value - arb(center) / scale) < radius, "strict coordinate radius")
    return format(Decimal(int(center)).scaleb(-DECIMAL_PLACES), "f")


def report(n, branch, count_box, phase_box, hardy_sign):
    height = zero_height(n, count_box, phase_box, hardy_sign)
    coordinates = [(height * arb(prime).log()).sin_cos() for prime in PRIMES]
    # The fixed gate is Re(z_2) > 0, evaluated before formatting the table.
    gate_readout = coordinates[0][1]
    require(gate_readout > 0 or gate_readout < 0, f"strict gate sign for {n}")
    gate = "pass" if gate_readout > 0 else "fail"
    columns = [branch, str(n)]
    for sine, cosine in coordinates:
        columns.append(f"({display_coordinate(cosine)}, {display_coordinate(sine)})")
    print("| " + " | ".join([*columns, gate]) + " |", flush=True)


def main():
    ctx.prec, ctx.threads = 192, 1
    outer, inner = (load_source(*record) for record in SOURCES)
    hardy_sign = outer["hardy_sign"]
    for branch, _, n, _, numerators, _, _ in inner["WITNESSES"]:
        box = tuple(arb(v) / inner["DYADIC_DENOMINATOR"] for v in numerators)
        report(n, branch, box, box, hardy_sign)
    for n, k, endpoints, _, bounds, _ in outer["ZEROS"]:
        report(n, "outer", tuple(map(arb, endpoints)), outer_phase_box(k, bounds), hardy_sign)


if __name__ == "__main__":
    main()
