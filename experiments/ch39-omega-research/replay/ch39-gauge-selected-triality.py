"""Certify each clock projection of the five-charge generation-count set."""
from fractions import Fraction as F
from pathlib import Path
from runpy import run_path

from flint import arb, ctx

area = run_path(str(Path(__file__).with_name("ch39-gauge-coset-torus-area.py")))


def possible(size, i, j):
    for charge in (1, 2, 3, 4, 6):
        low, high = area["light_count"](size, i, j, charge)
        if low > 3 or high < 3:
            return False
    return True


def verify():
    ctx.prec = 160
    size = 32
    cells = [(i,j) for i in range(size) for j in range(size)]
    while True:
        cells = [(i,j) for i,j in cells if possible(size, i, j)]
        if size == 256:
            break
        cells = [(2*i+a,2*j+b) for i,j in cells for a in range(2) for b in range(2)]
        size *= 2
    assert len(cells) == 948
    allowed = set(range(10)) | set(range(118,138)) | set(range(246,256))
    for axis in (0, 1):
        assert {p[axis] for p in cells} == allowed
    radius = F(10, 256)
    gap = F(1,6) - 2*radius
    assert gap == F(17,192)
    assert (5*arb.pi()/32).cos() > arb("0.88192")
    print("outer squares:", len(cells), "projection bins:", sorted(allowed))
    print("support gap in turns:", gap, "second harmonic modulus > 0.88192")


if __name__ == "__main__":
    verify()
