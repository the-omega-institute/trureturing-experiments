"""Rational symplectic identities and high-frequency bracket diagnostics."""

import argparse
from fractions import Fraction as Q
from hashlib import sha256
from itertools import product
from math import cos, pi, sin, sqrt
from pathlib import Path

PINS = {
    "radiation-null-foot-area-clock": "2bef4f15f3bac4b32633d53e354d0cbe652ab6f70fcfd9ce8cf6d3f91c93002c",
    "volume-scalar-sound": "276d7139bcf7770c6848309ff0d5f70c9f64c0b5ec4463b004daddeae3892b36",
    "comoving-curvature": "78441f169c85802f5729ffe1401cfe9bbb2abfea54c4f5aaa5cfa986e8426367",
}

def check_pins():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sources", type=Path, default=Path(__file__).resolve().parent.parent)
    root = parser.parse_args().sources
    for name, digest in PINS.items():
        path = root / name / "README.md"
        assert sha256(path.read_bytes()).hexdigest() == digest, path

def wedge(a, b):
    return a[0] * b[1] - a[1] * b[0]

def check_symplectic():
    count = 0
    du, dp = (Q(1), Q(0)), (Q(0), Q(1))
    for q_u, q_p, d, k, trace_rate in product(
        (Q(-2), Q(0), Q(3, 2)),
        (Q(-3), Q(0), Q(1, 7)),
        (Q(1, 3), Q(2)),
        (1, 3, 17),
        (Q(-1), Q(0), Q(4)),
    ):
        dq = (q_u, q_p)
        dk2 = d * k**2
        dp_a = tuple(v - dk2 * w for v, w in zip(dp, dq))
        dt_a = tuple(-dk2 * v + (dk2 + trace_rate) * w for v, w in zip(du, dq))
        assert wedge(dp_a, du) + wedge(dt_a, dq) == wedge(dp, du)
        assert wedge(du, dp_a) == 1 - dk2 * q_p
        count += 1
    return count

def check_bracket():
    count = 0
    for h, h0, omega, c, r in product(
        (Q(1, 3), Q(2)), (Q(1), Q(4)), (Q(2, 5), Q(7)),
        (Q(1), Q(3, 5), Q(-5, 13)), (Q(0), Q(4, 5), Q(-12, 13)),
    ):
        u = (-2 * h, Q(1))
        u0 = (omega * r - 2 * h0 * c, c + 2 * h0 * r / omega)
        explicit = 2 * (h0 - h) * c - (omega + 4 * h * h0 / omega) * r
        assert wedge(u, u0) == explicit
        count += 1
    return count

def check_high_frequency():
    # The real-background radiation choice a=eta, M=1.
    for m in (1, 4, 16, 64):
        eta0, eta = 1.0, 1.0 + pi/m
        h0, h = 1/eta0, 1/eta
        d = eta**2/(2*h)
        ratios = []
        for j in range(1000, 1300):
            k = 2*m*j
            w = k/sqrt(3)
            c, r = cos(w*pi/m), sin(w*pi/m)
            bracket = 1 + d*k*k*(eta0/eta)**2 * (
                2*(h0-h)*c - (w+4*h*h0/w)*r
            )/3
            ratios.append(bracket/k**3)
        coefficient = d*(eta0/eta)**2/(3*sqrt(3))
        assert min(ratios) < -0.9*coefficient
        assert max(ratios) > 0.9*coefficient

if __name__ == "__main__":
    check_pins()
    print(f"{check_symplectic()} symplectic cases, {check_bracket()} bracket cases passed")
    check_high_frequency()
    print("Four opposite-sign high-frequency diagnostics passed")
