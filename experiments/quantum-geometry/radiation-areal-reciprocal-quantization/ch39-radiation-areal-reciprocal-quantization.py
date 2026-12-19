"""Exact finite-dimensional inverse form and energy-scale examples."""

import argparse
from fractions import Fraction as Q
from hashlib import sha256
from itertools import product
from math import exp
from pathlib import Path


PINS = {
    "radiation-material-areal-gauge":
        "638e560f4e3a5b277b7d948f143219550ec039e4392d9a697f05e0bfe954f8d7",
    "radiation-four-standing-coherent-crossing":
        "aeec3a750a632308071677318dad1043591c9f721f11a699814bdb6686763f37",
}


def check_pins():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sources", type=Path, default=Path(__file__).resolve().parent.parent)
    root = parser.parse_args().sources
    for name, expected in PINS.items():
        source = root / name / "README.md"
        assert sha256(source.read_bytes()).hexdigest() == expected, source


def check_time_order():
    count = 0
    for f1, f2, a1, ratio, h1, h_ratio in product(
        (Q(1, 7), Q(5)), (Q(1, 23), Q(3)), (Q(2), Q(7)),
        (Q(4, 5), Q(6, 5)), (Q(1, 3), Q(5)),
        (Q(1, 2), Q(3, 2)),
    ):
        energy1 = h1 * (f1 + a1*a1*f2)
        energy2 = h1*h_ratio * (f1 + (a1*ratio)**2*f2)
        factor_min = min(Q(1), h_ratio, h_ratio*ratio**2)
        factor_max = max(Q(1), h_ratio, h_ratio*ratio**2)
        assert factor_min*(1+energy1) <= 1+energy2 <= factor_max*(1+energy1)
        b1, b2 = 1/(1+energy1), 1/(1+energy2)
        assert b1/factor_max <= b2 <= b1/factor_min
        count += 1
    return count


def check_constant_and_nonconstant():
    for offset_q, offset_p in product((-1.0, 0.0, 1.0), repeat=2):
        reciprocal = []
        width = []
        for radius in (4, 6, 8, 10):
            q, momentum = -radius+offset_q, -radius+offset_p
            rest = exp(q)
            energy = rest + exp(momentum/rest)/rest
            reciprocal.append(1/(1+energy))
            # A nonconstant momentum offset theta*sin(x) incurs TV(u).
            # At constant q the TV of exp(-q)*sin(x) is 4 exp(-q).
            width.append(2*rest/4)
        assert all(a < b for a,b in zip(reciprocal, reciprocal[1:]))
        assert reciprocal[-1] > 0.999
        assert all(a > b for a,b in zip(width, width[1:]))
    return 9


def check_inverse_variational():
    count = 0
    # A positive matrix with nonzero off-diagonal tests the polarized inverse form.
    for a,b,c,p,q in product(
        (Q(1), Q(3)), (Q(1, 7), Q(1, 3), Q(-1, 5)),
        (Q(1), Q(2)), (Q(0),Q(2)), (Q(-1),Q(0),Q(3)),
    ):
        determinant = a*c-b*b
        assert determinant>0
        x = (c*p-b*q)/determinant
        y = (a*q-b*p)/determinant
        expected = p*x+q*y
        assert a*x+b*y == p and b*x+c*y == q
        for dx,dy in ((Q(0),Q(0)), (Q(1),Q(-2)), (Q(-1,3),Q(2,5))):
            u,v = x+dx,y+dy
            objective = 2*(p*u+q*v)-(a*u*u+2*b*u*v+c*v*v)
            assert objective <= expected
            assert expected-objective == a*dx*dx+2*b*dx*dy+c*dy*dy
        count += 1
    return count


if __name__ == "__main__":
    check_pins()
    print(f"{check_time_order()} time-order and {check_inverse_variational()} inverse-form cases passed")
    print(f"{check_constant_and_nonconstant()} constant and nonconstant mode comparisons passed")
