"""Certify the worst-cell rate with fifteen reference qubits and eight labels."""

from role_certificate import core_dual_scores, cube_rotations
import json
from pathlib import Path
from flint import arb, ctx
from star_certificate import star_columns, star_budget
from verify import RECIPROCAL_SUCCESS

ctx.prec = 384
one = arb(1)
g = arb(RECIPROCAL_SUCCESS.numerator) / RECIPROCAL_SUCCESS.denominator
v, pair, targets, top, Z = star_columns()
w = json.loads(Path(__file__).with_name("eight_label_witness.json").read_text())
upper, charges = star_budget(w, top, Z, arb(0))
cost_lower = sum(charges) + charges[0]
print("uniform star costs", cost_lower, upper, flush=True)
print("uniform star rates", g * g / (4 * upper), g * g / (4 * cost_lower), flush=True)
scores = core_dual_scores(
    w, targets, Z, cube_rotations(v), (1, 4, 7), one / 1000, one / 100
)
lower_iso = arb(0)
for a in range(8):
    for b in range(8):
        if a == b == 0:
            continue
        options = [scores[i, a, b] for i in {a, b} if i != 0]
        lower_iso += min(options)
print("isolated cost lower bound", lower_iso, flush=True)
assert lower_iso > 802 and lower_iso > 4 * upper
assert g * g / (4 * upper) > arb(720338408) / 10**12
assert g * g / (4 * cost_lower) < arb(720338484) / 10**12
