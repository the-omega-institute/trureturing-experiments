"""Finite paired-zero calibration of all 64 closed-loop count labels at depth 63."""

from fractions import Fraction
from pathlib import Path
from hashlib import sha256
from flint import arb, ctx
import sys

ctx.prec = 128
data = Path(sys.argv[1]).read_bytes()
assert (
    sha256(data).hexdigest()
    == "3436c916a7878261ac183fd7b9448c9a4736b8bbccf1356874a6ce1788541632"
)
ys = [arb(line.decode().strip() + " +/- 3e-9") for line in data.splitlines()]
assert len(ys) == 100000
Y = ys[-1]
m = int(sys.argv[2]) if len(sys.argv) > 2 else 63
assert (m + 1) & m == 0
log5 = arb(5).log()
delta = (arb(2) / 3).log()
K = {}
for k in range(-m, m + 1):
    nu = log5 + k * delta
    K[k] = -sum((g * nu).cos() for g in ys) / Y
L = arb(5).log() / (2 * arb.pi() * arb(5).sqrt())


def sign(j, r):
    return 1 - 2 * ((r >> j) & 1)


entries = [
    (sign(j, a) * sum(sign(j, r) * K[a - r] for r in range(m + 1)), a, j)
    for a in range(m + 1)
    for j in range(m.bit_length())
]
lo = min(v.lower() for v, a, j in entries)
hi = max(v.upper() for v, a, j in entries)
est = min(entries, key=lambda q: float(q[0].mid()))
print(
    "depth",
    m,
    "n",
    len(ys),
    "K0",
    K[0],
    "limit",
    L,
    "signed_min_lower",
    lo,
    "signed_max_upper",
    hi,
    "min_location",
    est,
    "fail",
    [(a, j) for v, a, j in entries if not v > 0],
    flush=True,
)
