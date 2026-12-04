"""Quadrature rescue at a log detuning of pi over the table height."""

from flint import arb, ctx
from hashlib import sha256
from pathlib import Path
import sys

ctx.prec = 128
table = Path(sys.argv[1]).read_bytes()
assert (
    sha256(table).hexdigest()
    == "3436c916a7878261ac183fd7b9448c9a4736b8bbccf1356874a6ce1788541632"
)
ys = [arb(line.decode().strip() + " +/- 3e-9") for line in table.splitlines()]
Y = ys[-1]
delta = (arb(2) / 3).log()
log5 = arb(5).log()


def sign(j, r):
    return 1 - 2 * ((r >> j) & 1)


for detune in (1,):
    K = {}
    for k in range(-63, 64):
        nu = log5 + k * delta + arb.pi() * detune / Y
        a = arb(0)
        b = arb(0)
        for g in ys:
            s, c = (g * nu).sin_cos()
            a -= c
            b -= s
        K[k] = (a / Y, b / Y)
    for component in (0, 1):
        reports = [
            sign(j, a) * sum(sign(j, r) * K[a - r][component] for r in range(64))
            for a in range(64)
            for j in range(6)
        ]
        print(
            "detuning",
            detune,
            component,
            "K0",
            K[0][component],
            "sign range",
            min(z.lower() for z in reports),
            max(z.upper() for z in reports),
            "positive",
            sum(z > 0 for z in reports),
            "negative",
            sum(z < 0 for z in reports),
            "includingzero",
            sum(z.contains(0) for z in reports),
            flush=True,
        )
