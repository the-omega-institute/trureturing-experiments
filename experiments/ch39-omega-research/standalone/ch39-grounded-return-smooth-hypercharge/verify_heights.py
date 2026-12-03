"""Verify the origin of the fixed actual-zero and smooth-height enclosures."""

import argparse
import hashlib
import json
from pathlib import Path

from flint import acb, arb, ctx

from replay import CUTS, HEIGHT_BITS, RECORD, TABLE, read_heights, require


def theta(t):
    return acb(arb(1) / 4, t / 2).lgamma().imag - t * arb.pi().log() / 2


def theta_derivative(t):
    return (acb(arb(1) / 4, t / 2).digamma().real - arb.pi().log()) / 2


def grid(t):
    return arb(t) / 2**HEIGHT_BITS


def propose(t):
    lower = int((t.mid() * 2**HEIGHT_BITS).floor().unique_fmpz())
    return lower, lower + 1


def smooth_proposal(n):
    if n == 1:
        t = arb(29) / 2
    else:
        y = arb(n) - arb(11) / 8
        t = 2 * arb.pi() * y / (y / arb(1).exp()).lambertw()
    target = (arb(n) - arb(3) / 2) * arb.pi()
    for _ in range(8 if n == 1 else 4):
        t = (t - (theta(t) - target) / theta_derivative(t)).mid()
    return propose(t)[0]


def verify(generate):
    ctx.prec = 192
    ctx.threads = 1
    count = max(CUTS.values())
    zeros = acb.zeta_zeros(1, count + 1)
    require(len(zeros) == count + 1, "FLINT zero count")
    require(all(z.real == arb(1) / 2 and z.imag.is_finite() for z in zeros),
            "FLINT critical-line boxes")
    require(all(a.imag < b.imag for a, b in zip(zeros, zeros[1:])),
            "distinct ordered FLINT boxes")
    for height, prefix in CUTS.items():
        require(zeros[prefix-1].imag < height < zeros[prefix].imag, f"cutoff {height}")
        require(arb(height).zeta_nzeros() == prefix, f"total count at {height}")

    if generate:
        rows = [(propose(z.imag)[0], smooth_proposal(n)) for n, z in enumerate(zeros[:-1], 1)]
    else:
        rows = read_heights()
    require(len(rows) == count, "table length")
    require(theta_derivative(arb(14)) > 0 and theta(14) < -arb.pi() / 2, "rising branch")
    for n, ((g, s), z) in enumerate(zip(rows, zeros[:-1], strict=True), 1):
        require(grid(g) < z.imag < grid(g + 1), f"zero dyadic box {n}")
        target = (arb(n) - arb(3) / 2) * arb.pi()
        require(14 < grid(s) and theta(grid(s)) < target < theta(grid(s + 1)),
                f"smooth dyadic box {n}")
    if generate:
        TABLE.write_bytes(b"".join(RECORD.pack(*row) for row in rows))
    return {"verified_rows": len(rows), "total_counts": CUTS, "dyadic_bits": HEIGHT_BITS,
            "sha256": hashlib.sha256(TABLE.read_bytes()).hexdigest()}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--generate", action="store_true", help="regenerate the fixed table")
    print(json.dumps(verify(parser.parse_args().generate), indent=2))
