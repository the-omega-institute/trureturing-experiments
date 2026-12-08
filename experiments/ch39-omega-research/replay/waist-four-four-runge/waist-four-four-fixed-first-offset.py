#!/usr/bin/env python3
"""Exact rational elimination at a prescribed directed first-control offset."""

from fractions import Fraction
from itertools import product
from pathlib import Path
from runpy import run_path
import sys

from flint import fmpq, fmpq_mpoly_ctx, fmpq_poly


ROOT = Path(__file__).resolve().parent
GEOMETRY = run_path(str(ROOT / "waist-four-four-equal-first-elimination.py"))
FINITENESS = run_path(str(ROOT / "waist-four-four-global-finiteness.py"))
RING = fmpq_mpoly_ctx.get(("t", "tau"), "lex")
T, TAU = RING.gens()


def graph_restriction(polynomial, offset):
    degree_t, degree_s, degree_tau = polynomial.degrees()
    c = fmpq(offset.numerator, offset.denominator)
    powers_t = [T**i for i in range(degree_t + 1)]
    powers_tau = [TAU**k for k in range(degree_tau + 1)]
    graph_powers = [(T + c)**j * (1 - c * T)**(degree_s - j) for j in range(degree_s + 1)]
    result = RING.constant(0)
    for (i, j, k), coefficient in polynomial.to_dict().items():
        result += coefficient * powers_t[i] * graph_powers[j] * powers_tau[k]
    return result


def one_variable(polynomial, axis):
    coefficients = [fmpq(0)] * (1 + polynomial.degrees()[axis])
    for powers, coefficient in polynomial.to_dict().items():
        assert powers[1 - axis] == 0
        coefficients[powers[axis]] = coefficient
    return fmpq_poly(coefficients)


def control_slice(reset, phase, offset, excluded_transports):
    left = graph_restriction(reset, offset)
    right = graph_restriction(phase, offset)
    elimination = left.resultant(right, "tau")
    assert elimination
    c = fmpq(offset.numerator, offset.denominator)
    candidates = []
    root_count = 0
    for t, _ in one_variable(elimination, 0).roots():
        root_count += 1
        denominator = 1 - c * t
        if not denominator:
            continue
        s = (t + c) / denominator
        if t in (0, 1, -1) or s in (0, 1, -1):
            continue
        F = one_variable(left.subs({"t": t}), 1)
        H = one_variable(right.subs({"t": t}), 1)
        common = F.gcd(H)
        assert common
        for tau, _ in common.roots():
            value = Fraction(int(tau.numerator), int(tau.denominator))
            if value not in excluded_transports:
                candidates.append((str(t), str(s), str(tau)))
    return elimination.degrees()[0], root_count, candidates


if __name__ == "__main__":
    chosen = {Fraction(item) for item in sys.argv[1:]} or {Fraction(1, 2), Fraction(-1, 2)}
    assert 0 not in chosen
    offsets = sorted(chosen | {-1 / value for value in chosen})
    rows = 0
    root_count = 0
    surviving = []
    degree = 0
    for order, mounting in product((Fraction(3, 14), Fraction(1, 3)), (-1, 1)):
        for _, reset, signs, index, phase, excluded in FINITENESS["phase_systems"](GEOMETRY, order, mounting):
            for offset in offsets:
                bound, roots, candidates = control_slice(reset, phase, offset, excluded)
                rows += 1
                degree = max(degree, bound)
                root_count += roots
                surviving.extend((str(order), mounting, signs, index, str(offset), candidate)
                                 for candidate in candidates)
        print(order, mounting, rows, "systems", root_count, "rational roots", len(surviving), "survivors", flush=True)
    print("Maximum resultant degree", degree)
    print("Surviving rational triples", surviving)
