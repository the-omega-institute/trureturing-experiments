"""Cost of querying the two-prime count bank via one bounded quadrature per shot."""

from pathlib import Path
from flint import arb, ctx
from hashlib import sha256
import sys

ctx.prec = 128
table = Path(sys.argv[1]).read_bytes()
assert (
    sha256(table).hexdigest()
    == "3436c916a7878261ac183fd7b9448c9a4736b8bbccf1356874a6ce1788541632"
)
ys = [arb(line.decode().strip() + " +/- 3e-9") for line in table.splitlines()]
N = len(ys)
Y = ys[-1]
log5 = arb(5).log()
delta = (arb(2) / 3).log()
K = {k: -sum((g * (log5 + k * delta)).cos() for g in ys) / Y for k in range(-63, 64)}


def sign(j, a):
    return 1 - 2 * ((a >> j) & 1)


S = [arb(0) for j in range(6)]
for g in ys:
    s, c = zip(*[(g * (-delta) * (1 << j) / 2).sin_cos() for j in range(6)])
    for j in range(6):
        f = arb(64) * abs(s[j])
        for k in range(6):
            if j != k:
                f *= abs(c[k])
        S[j] += f
alloc = []
for j in range(6):
    d = min(
        (sign(j, a) * sum(sign(j, r) * K[a - r] for r in range(64))).lower()
        for a in range(64)
    )
    mu = (d * Y / S[j]).lower()
    raw = (d * Y / (64 * N)).lower()
    n = int((2 * arb(600).log() / mu**2).ceil().unique_fmpz())
    cheap = arb(n) * mu**2 / 2
    assert (-cheap).exp() < arb(1) / 600
    alloc.append(n)
    print(
        "imp",
        j,
        "weight",
        S[j] / N,
        "response",
        mu,
        "naive",
        raw,
        "sufficient",
        n,
        flush=True,
    )
print("total", sum(alloc), flush=True)
