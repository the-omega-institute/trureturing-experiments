"""Check the raising terms and graph powers in the actual mixed pole chart."""

from argparse import ArgumentParser
from fractions import Fraction
from hashlib import sha256
from itertools import product
from pathlib import Path
from runpy import run_path
import json

import mpmath as mp

FLOW_SHA = "4c07efbaef1fcbe150463a1cd11ed9b039a925c06edb828221a5073b90592e44"


def check_power_bounds():
    # Polynomial degree and the longitudinal increment govern the lift.
    # exponents of N use rational arithmetic, including R_N = N^(3/2).
    scale = Fraction(3, 2)
    count = 0
    for a, b, d in product(range(5), repeat=3):
        if a + b + d > 4:
            continue
        increment = a - b
        if increment <= 0:
            assert b + Fraction(d, 2) + scale * increment <= 2
        if increment == 1:
            assert b + Fraction(d, 2) <= scale
        if b and increment <= 2:
            for j in range(1, b + 1):
                assert b - j + Fraction(d, 2) + scale * (increment - 1) <= scale
        count += 1
    assert count == 35
    print("exact degree and graph-power checks", count)


def exact_raising_coefficients():
    # r^rho differentiation and Weyl binomial ordering, on either end.
    # The output coefficients are polynomials in rho.  Use exact dyadic
    # complex values as fixtures (all operations below remain dyadic).
    count = 0
    for sigma, imaginary, g, lam in product((-1, 1), (-8, 0, 4), (-2, 2), (-3, 1, 5)):
        rho = -1.5 - 1j * lam / g
        # More general Weyl fixture at a distinct exponent.
        exponent = -1.5 + 1j * imaginary
        for a in (2, 3):
            for nu in (rho, rho - 1, exponent):
                # The finite Weyl expansion for b=1:
                # x^a D - i*a*x^(a-1)/2.
                derivative = sigma ** (a + 1) * (-1j * nu)
                reorder = sigma ** (a - 1) * (-1j * a / 2)
                assert derivative + reorder == sigma ** (a - 1) * (-1j * (nu + a / 2))
                count += 1
        assert g * (-1j * (rho + 1.5)) + lam == 0
        assert g * (-1j * (rho - 1 + 1.5)) + lam == 1j * g
    print("exact dyadic Weyl raising checks", count)


def reconstruct(flow, evidence, seed):
    Xc, fixed, a, cubic, quartic, rotated = flow["physical_chart"](evidence, seed)
    J = flow["symplectic"](3)
    largest_forbidden = mp.mpf(0)
    for h in map(mp.mpf, ("1e-7", "1e-8", "1e-9")):
        X = Xc + h
        S, radius, _, _ = flow["pole_chart"](rotated(quartic, X, fixed), J, a, h)
        for sign in (-1, 1):
            y = sign * radius
            chirp = mp.eye(6)
            chirp[1, 0] = y
            chart = fixed * S * chirp
            p4 = rotated(quartic, X, chart)
            p3 = rotated(cubic, X, chart)
            allowed4 = {(3, 1, 0), (2, 0, 2), (2, 1, 1), (1, 0, 3)}
            allowed3 = {(2, 0, 1), (1, 0, 2)}
            for poly, allowed in ((p4, allowed4), (p3, allowed3)):
                for m, value in poly.items():
                    a0, b0, *transverse = m
                    if a0 > b0 and (a0, b0, sum(transverse)) not in allowed:
                        largest_forbidden = max(largest_forbidden, abs(value))
            A = [v for m, v in p4.items() if m[:2] == (2, 1) and sum(m[2:]) == 1]
            R = [v for m, v in p4.items() if m[:2] == (1, 0) and sum(m[2:]) == 3]
            L = [v for m, v in p3.items() if m[:2] == (2, 0) and sum(m[2:]) == 1]
            assert max(map(abs, A)) > mp.mpf("1e-13")
            assert max(map(abs, R)) > mp.mpf("1e-13")
            assert max(map(abs, L)) > mp.mpf("1e-13")
            print("h", mp.nstr(h), "pole", sign, "max mixed derivative", mp.nstr(max(map(abs, A)), 9),
                  "max transverse cubic raising", mp.nstr(max(map(abs, R)), 9),
                  "max affine oscillator linear", mp.nstr(max(map(abs, L)), 9))
    assert largest_forbidden < mp.mpf("1e-60")
    print("largest forbidden raising coefficient", mp.nstr(largest_forbidden, 8))


def main():
    parser = ArgumentParser(description=__doc__)
    sibling = Path(__file__).resolve().parent.parent
    flow_name = "radiation-three-standing-projective-flow"
    parser.add_argument("--flow", type=Path, default=sibling / flow_name / ("ch39-" + flow_name + ".py"))
    for name, slug in (
        ("two", "radiation-two-standing-drift"),
        ("three", "radiation-three-standing-threshold-obstruction"),
        ("endpoint", "radiation-three-standing-incoming-endpoint"),
    ):
        parser.add_argument("--" + name, type=Path, default=sibling / slug / ("ch39-" + slug + ".py"))
    parser.add_argument("--critical-seeds", type=Path,
                        default=sibling / "radiation-three-standing-critical-geometry" / "critical-seeds.json")
    args = parser.parse_args()
    assert sha256(args.flow.read_bytes()).hexdigest() == FLOW_SHA
    flow = run_path(str(args.flow))
    evidence = {}
    for key, (_, digest) in flow["PINS"].items():
        path = getattr(args, key)
        assert sha256(path.read_bytes()).hexdigest() == digest
        evidence[key] = run_path(str(path))
    assert sha256(args.critical_seeds.read_bytes()).hexdigest() == flow["SEED_SHA"]
    mp.mp.dps = 85
    seed = json.loads(args.critical_seeds.read_text())
    check_power_bounds()
    exact_raising_coefficients()
    reconstruct(flow, evidence, seed)


if __name__ == "__main__":
    main()
