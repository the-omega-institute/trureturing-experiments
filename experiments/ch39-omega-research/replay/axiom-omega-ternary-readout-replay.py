"""Replay signed AXIOM-Ω measurement moments and the affine gate support."""

from itertools import product
from pathlib import Path
import runpy


root = Path(__file__).resolve().parent
base = runpy.run_path(str(root / "native-hidden-address-bit-replay.py"))
sp = base["sp"]
identity = base["IDENTITY"]

x = sp.Matrix(sp.symbols("x_0:4", real=True))
signs = (1, 1, -1, -1)
mean = 0
second_moment = 0
for index, sign in enumerate(signs):
    for first, second in product((-1, 1), repeat=2):
        probability = (1 + first*x[index]) * (1 + second*x[index]) / 16
        score = 4 * sign * first * second
        mean += probability * score
        second_moment += probability * score**2
assert sp.expand(mean - (x.T * sp.diag(*signs) * x)[0]) == 0
assert sp.expand(second_moment) == 16

for gates in (base["left_gates"], base["right_gates"]):
    for mask in product((0, 1), repeat=3):
        if sum(mask) < 2:
            continue
        coefficient = sum((
            sp.prod(sign for sign, chosen in zip(signs, mask) if chosen) * gate
            for signs, gate in gates.items()
        ), sp.zeros(identity.rows))
        assert coefficient == sp.zeros(identity.rows)

print("PASS. Stable-output AXIOM-Ω second moment and degree-one signed gate support.")
