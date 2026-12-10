"""Verify the outgoing three-standing shear and exceptional Weyl terms."""

from argparse import ArgumentParser
from collections import defaultdict
from fractions import Fraction
from hashlib import sha256
from itertools import product
import json
from math import comb, factorial
from pathlib import Path
from runpy import run_path

import mpmath as mp


FLOW_SHA = "4c07efbaef1fcbe150463a1cd11ed9b039a925c06edb828221a5073b90592e44"
TIGHTNESS_SHA = "ad775148ad712e21fbb0de9526b570e5b52b6bfd44dfffaee74812d407277cbb"


def add(*terms):
    result = defaultdict(mp.mpc)
    for polynomial, coefficient in terms:
        for powers, value in polynomial.items():
            result[powers] += coefficient * value
    return result


def multiply(left, right):
    result = defaultdict(mp.mpc)
    for p, a in left.items():
        for q, b in right.items():
            result[tuple(i + j for i, j in zip(p, q))] += a * b
    return result


def moyal_term(left, right, degree):
    partner = (1, 0, 3, 2, 5, 4)
    result = defaultdict(mp.mpc)
    for p, a in left.items():
        for q, b in right.items():
            if not a or not b:
                continue
            bounds = [min(p[i], q[j]) for i, j in enumerate(partner)]
            for contractions in product(*(range(bound + 1) for bound in bounds)):
                if sum(contractions) != degree:
                    continue
                exchanged = [contractions[j] for j in partner]
                coefficient = a * b * (mp.j / 2) ** degree
                coefficient *= (-1) ** sum(contractions[i] for i in (1, 3, 5))
                for k in range(6):
                    coefficient *= comb(p[k], contractions[k]) * factorial(contractions[k])
                    coefficient *= comb(q[k], exchanged[k]) * factorial(exchanged[k])
                powers = tuple(p[k] + q[k] - contractions[k] - exchanged[k]
                               for k in range(6))
                result[powers] += coefficient
    return result


def verify_radial_powers():
    off_diagonal = 0
    for x_degree, momentum_degree, transverse_degree in product(range(5), repeat=3):
        if (x_degree + momentum_degree + transverse_degree > 4 or
                transverse_degree == 0 or momentum_degree == 0):
            continue
        if (x_degree, momentum_degree, transverse_degree) == (2, 1, 1):
            continue  # This term is eliminated by the outgoing shear.
        leading = Fraction(3 * momentum_degree - x_degree, 2)
        if momentum_degree == 1:
            assert leading >= 1
        elif momentum_degree == 2:
            assert leading >= Fraction(5, 2)
            assert leading - 1 >= Fraction(3, 2)
        else:
            assert momentum_degree == 3
            assert leading == Fraction(9, 2)
            assert leading - 1 == Fraction(7, 2)
        off_diagonal += 1
    assert off_diagonal == 9
    print("exact offdiagonal radial powers", off_diagonal)


def replay(flow, tightness, evidence, seed):
    full, _, _, _, _ = tightness["real_chart"](flow, evidence, seed)
    substitute = evidence["endpoint"]["substitute"]
    origin = [1, 0, 0, 0, 0, 0]
    derivative, value = flow["derivative"], flow["value"]
    quartic = {powers: coefficient for powers, coefficient in full.items()
               if sum(powers) == 4}
    g = value(derivative(quartic, 1), origin)
    B = flow["matrix_from_quartic"](quartic)
    a1 = mp.matrix([value(derivative(derivative(quartic, 1), k), origin)
                    for k in range(2, 6)])
    J, Jp = flow["symplectic"](3), flow["symplectic"](2)
    c = mp.lu_solve(2 * B - 3 * g * Jp, a1)
    shear = mp.eye(6)
    for k in range(4):
        shear[k + 2, 1] = -c[k]
        shear[0, k + 2] = -(c.T * Jp)[k]
    assert mp.norm(shear.T * J * shear - J) < mp.mpf("1e-70")
    assert mp.norm(shear[:, 0] - mp.matrix(origin)) == 0
    assert mp.norm(c[2:]) < mp.mpf("1e-70")
    transformed = substitute(full, shear.tolist())
    transformed_quartic = {powers: coefficient for powers, coefficient in transformed.items()
                           if sum(powers) == 4}
    new_a1 = mp.matrix([value(derivative(derivative(transformed_quartic, 1), k), origin)
                        for k in range(2, 6)])
    zero_tolerance = mp.mpf("1e-57")
    assert mp.norm(a1) > mp.mpf("1e-7")
    assert mp.norm(new_a1) < zero_tolerance
    assert mp.norm(flow["matrix_from_quartic"](transformed_quartic) - B) < zero_tolerance
    assert abs(value(derivative(transformed_quartic, 1), origin) - g) < zero_tolerance
    assert abs(transformed.get((3, 0, 0, 0, 0, 0), 0)) < zero_tolerance
    print("actual mixed derivative before and after shear",
          mp.nstr(mp.norm(a1), 13), mp.nstr(mp.norm(new_a1), 5))

    # The extra connection in this shear is quadratic. Its third Moyal
    # term vanishes, and it changes neither B, U_* nor the leading bracket
    # of the correction below. The earlier connection is already in full.
    linear = mp.matrix([transformed.get((2, 0) + tuple(int(j == k) for j in range(4)), 0)
                        for k in range(4)])
    center = -mp.lu_solve(B, linear) / 2
    shifted_coordinates = []
    for k in range(4):
        powers = tuple(int(j == k + 2) for j in range(6))
        shifted_coordinates.append({powers: 1, (0,) * 6: -center[k]})
    q = defaultdict(mp.mpc, {(0,) * 6: 1, (0, 2, 0, 0, 0, 0): g * g})
    for i in range(4):
        for j in range(4):
            q = add((q, 1), (multiply(shifted_coordinates[i], shifted_coordinates[j]), -B[i, j]))
    square = multiply(q, q)
    third = add((moyal_term(transformed, square, 3), mp.j),
                (moyal_term(square, transformed, 3), -mp.j))
    transverse_coeff = mp.matrix([third[(1, 0) + tuple(int(j == k) for j in range(4))].real
                                  for k in range(4)])
    scalar = third[(1, 0, 0, 0, 0, 0)].real
    eta_term = third[(1, 1, 0, 0, 0, 0)].real
    assert mp.norm(transverse_coeff) > mp.mpf("1e-10")
    allowed = {(1, 0) + tuple(int(j == k) for j in range(4)) for k in range(4)}
    allowed.update(((1, 0, 0, 0, 0, 0), (1, 1, 0, 0, 0, 0)))
    assert max((abs(v) for k, v in third.items() if k[0] and k not in allowed),
               default=mp.mpf(0)) < zero_tolerance
    oscillator = 2 * Jp * B - g * mp.eye(4)
    beta = mp.lu_solve(oscillator.T, -transverse_coeff)
    gamma = (scalar + (beta.T * Jp * linear)[0]) / g
    assert mp.norm(oscillator.T * beta + transverse_coeff) < zero_tolerance
    assert abs(scalar + (beta.T * Jp * linear)[0] - g * gamma) < zero_tolerance
    print("actual exceptional Moyal transverse norm", mp.nstr(mp.norm(transverse_coeff), 12),
          "scalar", mp.nstr(scalar, 12), "dilation coefficient", mp.nstr(eta_term, 12))
    print("exact bracket correction checks passed at tolerance", mp.nstr(zero_tolerance))


def main():
    parser = ArgumentParser(description=__doc__)
    sibling = Path(__file__).resolve().parent.parent
    for argument, slug in (
        ("flow", "radiation-three-standing-projective-flow"),
        ("tightness", "radiation-three-standing-transverse-tightness"),
        ("two", "radiation-two-standing-drift"),
        ("three", "radiation-three-standing-threshold-obstruction"),
        ("endpoint", "radiation-three-standing-incoming-endpoint"),
    ):
        parser.add_argument("--" + argument, type=Path,
                            default=sibling / slug / ("ch39-" + slug + ".py"))
    parser.add_argument("--critical-seeds", type=Path,
                        default=sibling / "radiation-three-standing-critical-geometry/critical-seeds.json")
    args = parser.parse_args()
    assert sha256(args.flow.read_bytes()).hexdigest() == FLOW_SHA
    assert sha256(args.tightness.read_bytes()).hexdigest() == TIGHTNESS_SHA
    flow = run_path(str(args.flow))
    tightness = run_path(str(args.tightness))
    evidence = {}
    for key, (_, digest) in flow["PINS"].items():
        path = getattr(args, key)
        assert sha256(path.read_bytes()).hexdigest() == digest
        evidence[key] = run_path(str(path))
    assert sha256(args.critical_seeds.read_bytes()).hexdigest() == flow["SEED_SHA"]
    seed = json.loads(args.critical_seeds.read_text())
    verify_radial_powers()
    mp.mp.dps = 85
    replay(flow, tightness, evidence, seed)


if __name__ == "__main__":
    main()
