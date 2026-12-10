"""Exact quadratic comparisons and the normalized frozen high-frequency limit."""

import argparse
from fractions import Fraction as Q
from hashlib import sha256
from itertools import product
from math import sqrt
from pathlib import Path

PINS = {
    "radiation-material-areal-gauge":
        "638e560f4e3a5b277b7d948f143219550ec039e4392d9a697f05e0bfe954f8d7",
    "volume-scalar-sound":
        "276d7139bcf7770c6848309ff0d5f70c9f64c0b5ec4463b004daddeae3892b36",
    "comoving-curvature":
        "78441f169c85802f5729ffe1401cfe9bbb2abfea54c4f5aaa5cfa986e8426367",
}


def check_pins():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sources", type=Path, default=Path(__file__).resolve().parent.parent)
    root = parser.parse_args().sources
    for name, digest in PINS.items():
        path = root / name / "README.md"
        assert sha256(path.read_bytes()).hexdigest() == digest, path


def check_quadratic():
    count = 0
    for hubble, background, x, u, y in product(
        (Q(1, 3), Q(2)), (Q(-3, 5), Q(-7)),
        (Q(0), Q(1, 4), Q(8), Q(31)),
        (Q(-2), Q(0), Q(3, 2)),
        (Q(-3), Q(0), Q(7, 5)),
    ):
        a = -hubble * (1 + x) / background
        b = hubble * (1 + 3 * x)
        c = -hubble * background * (Q(1, 2) + Q(9, 4) * x)
        assert 4 * a * c - b**2 == hubble**2 * (1 + 5 * x)
        w = y + Q(3, 2) * background * u
        normalized = w / background
        direct = -hubble * background * (
            normalized**2 - normalized*u + u**2/2 + x*(normalized-3*u/2)**2
        )
        assert direct == a*w*w + b*w*u + c*u*u
        assert (direct > 0) == (u != 0 or y != 0)
        shifted = a*y*y - 2*hubble*y*u - hubble*background*u*u/2
        assert direct + Q(3, 4)*hubble*background*u*u == shifted
        old_momentum = y + background*u
        old = a*old_momentum**2 + 2*hubble*x*old_momentum*u - hubble*background*x*u*u
        assert old + hubble*background*u*u/2 == shifted
        count += 1
    return count


def check_polarization():
    target = (5/2)**0.25
    for scale in (0.5, 1.0, 3.0):
        hubble = 1/scale
        background = -3*scale
        cstar = sqrt(-hubble*background)
        for k in (1000, 10000):
            x = k*k/(6*hubble*hubble)
            a = -hubble*(1+x)/background
            omega = k/sqrt(3)
            frozen = hubble*sqrt(1+5*x)
            s11 = -2*hubble*sqrt(frozen/omega)/(sqrt(2*a)*cstar)
            s12 = sqrt(frozen*omega)/(sqrt(2*a)*cstar)
            common = sqrt(2*a)*background/(sqrt(frozen)*cstar*(1+x))
            s21 = common*hubble*(x-1)/sqrt(omega)
            s22 = common*sqrt(omega)
            assert abs(s11*s22 - s12*s21 - 1) < 1e-12
            if k == 10000:
                assert abs(s12-target) < 1e-6
                assert abs(s21+1/target) < 1e-6
                assert abs(s11) < 0.002 and abs(s22) < 0.002
                beta = abs(complex(s11-s22, s21+s12))/2
                assert abs(beta-(target-1/target)/2) < 1e-6


if __name__ == "__main__":
    check_pins()
    print(f"{check_quadratic()} exact quadratic cases passed")
    check_polarization()
    print("Three high-frequency polarization comparisons passed")
