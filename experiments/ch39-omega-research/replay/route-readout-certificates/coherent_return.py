"""Finite coherent return at rational prime-power and composite reference bases."""

from flint import arb, ctx
from math import comb
from hashlib import sha256
from pathlib import Path
import sys

ctx.prec = 128
tab = Path(sys.argv[1]).read_bytes()
assert (
    sha256(tab).hexdigest()
    == "3436c916a7878261ac183fd7b9448c9a4736b8bbccf1356874a6ce1788541632"
)
ys = [arb(row.decode().strip() + " +/- 3e-9") for row in tab.splitlines()]
assert len(ys) == 100000
Y = ys[-1]
m = 8
c0 = arb(comb(2 * m, m)) / (4**m)
for n, d, p in ((2, 1, 2), (4, 1, 2), (3, 2, 0), (6, 1, 0)):
    x = arb(n) / d
    lx = x.log()
    s = sum((g * lx / 2).cos() ** (2 * m) - c0 for g in ys)
    L = arb(0)
    if p:
        L = (
            arb(p).log()
            / arb.pi()
            * sum(
                arb(comb(2 * m, m - k)) / 4**m / x.sqrt() ** k for k in range(1, m + 1)
            )
        )
    print(
        "coherent",
        n,
        d,
        "finite",
        -s / Y,
        "asymptotic",
        L,
        "average",
        s / len(ys) + c0,
        flush=True,
    )
