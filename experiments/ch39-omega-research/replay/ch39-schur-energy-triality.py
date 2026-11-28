"""Enclose finite positive energies where two actual wall-face products are imaginary."""
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx

src = run_path(str(Path(__file__).with_name("ch39-shell-schur-flux.py")))
block = src["block"]
wall, interior = src["wall"], src["inside"]


def face_word(energy, face):
    # All clocks equal one at the selected origin p=q=0.
    m = src["shell"]["matrix"](energy, {})
    left = block(m, wall, interior)
    inner = block(m, interior, interior)
    effective = left*inner.solve(block(m, interior, wall)) - block(m, wall, wall)
    product = acb(1)
    for a, b in zip(face, face[1:]+face[:1]):
        product *= effective[wall.index(a),wall.index(b)]
    return product


def verify():
    ctx.prec = 192
    src["schur_data"](0)  # positive interior leading minors at zero
    for face, low, high, sign in [
        ((6,7,12,11), "2.97846130", "2.97846131", -1),
        ((6,14,7), "2.98222401", "2.98222403", 1),
    ]:
        a, b = arb(low), arb(high)
        assert face_word(a,face).real > 0 and face_word(b,face).real < 0
        enclosure = face_word(a.union(b), face)
        assert sign*enclosure.imag > arb("0.03")
        print(face, low, high, "signed imaginary lower bound", (sign*enclosure.imag).lower())


if __name__ == "__main__":
    verify()
