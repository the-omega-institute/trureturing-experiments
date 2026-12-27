"""Address frequencies of the first 2048 zeta zeros, for route-address-bits.md.

Needs python-flint (tested with 0.9.0).  Run:
    python3 experiments/quantum-geometry/ch38-s18-notes/route-address-zero-window.py
Interval arithmetic with 96 bits; every sign and every order relation is decided by the intervals.
"""

import ast
from pathlib import Path

from flint import acb, arb, ctx

from notes_common import check, finish

ctx.prec = 96
roots = acb.zeta_zeros(1, 2048)
g = [z.imag for z in roots]
check("2048 separated ordinates in increasing order", len(g) == 2048 and all(a.upper() < b.lower() for a, b in zip(g, g[1:])))
check("real parts 1/2", all(z.real == arb(1)/2 for z in roots))
check("N(14) = 0 and N(2566) = 2048, all ordinates in between",
      arb(14).zeta_nzeros().unique_fmpz() == 0 and arb(2566).zeta_nzeros().unique_fmpz() == 2048
      and g[0] > 14 and g[-1] < 2566)
logs = [arb(p).log() for p in (2, 3, 5, 7, 11, 13)]
counts, decided = [0]*64, True
for x in g:
    n = 0
    for j, lp in enumerate(logs):
        c = (x*lp).cos()
        decided = decided and (c < 0 or c > 0)
        n |= (1 << j) if c < 0 else 0
    counts[n] += 1
check("all 12288 cosine signs decided", decided)
tree = ast.parse(Path(__file__).with_name("route-address-bits.py").read_text(encoding="utf-8"))
stored = next(ast.literal_eval(s.value) for s in tree.body
              if isinstance(s, ast.Assign) and getattr(s.targets[0], "id", "") == "WINDOW")
check("frequencies agree with WINDOW in route-address-bits.py", tuple(counts) == stored)
finish()
