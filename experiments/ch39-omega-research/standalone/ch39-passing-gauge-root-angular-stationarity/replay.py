#!/usr/bin/env python3
"""Certify the flat one-loop angular variation at the pinned gauge root."""

import argparse
from hashlib import sha256
import json
from pathlib import Path
from urllib.request import urlopen

from flint import acb, acb_mat, arb, ctx

BASE = "https://raw.githubusercontent.com/the-omega-institute/trureturing-experiments"
RESEARCH = "experiments/ch39-omega-research"
ANCHOR = "dddd962e13793d2321c3d68979c9350863ba709d"
ABSOLUTE = (
    ANCHOR, "standalone/ch39-cubic-absolute-gauge-masses/replay.py",
    "034428295026b7db4238e39c7e45c41502af930bc3b766c1bc2e0478b3ff4579",
)
SECTORS = (("X", -4, 3), ("E", 6, 1), ("C", 1, 6))


def load(pin, directory):
    oid, path, digest = pin
    if directory is None:
        with urlopen(f"{BASE}/{oid}/{RESEARCH}/{path}", timeout=30) as response:
            raw = response.read()
    else:
        raw = (directory / oid / path).read_bytes()
    if sha256(raw).hexdigest() != digest:
        raise ValueError(f"Source digest mismatch for {oid}:{path}")
    namespace = {"__name__": "_pinned_source", "__file__": path}
    exec(compile(raw, path, "exec"), namespace)
    return namespace


def polynomial(matrix, c2, c1):
    square = matrix * matrix
    return square * matrix + c2 * square + c1 * matrix


def polynomial_derivative(matrix, rate, c2, c1):
    left, right = matrix * rate, rate * matrix
    return matrix * left + matrix * right + right * matrix + c2 * (left + right) + c1 * rate


def angular_matrices(terms, charge, point, c2, c1):
    positive, reflected = acb_mat(6, 6), acb_mat(6, 6)
    positive_rates = [acb_mat(6, 6) for _ in point]
    reflected_rates = [acb_mat(6, 6) for _ in point]
    for (i, j, m, n), coefficient in terms.items():
        clock = acb(0, charge * (m * point[0] + n * point[1])).exp()
        forward = coefficient * clock
        backward = coefficient * clock.conjugate()
        positive[i, j] += forward
        reflected[i, j] += backward
        for k, frequency in enumerate((m, n)):
            exponent_rate = acb(0, charge * frequency)
            positive_rates[k][i, j] += exponent_rate * forward
            reflected_rates[k][i, j] -= exponent_rate * backward
    matrix = polynomial(positive, c2, c1) - polynomial(reflected, c2, c1)
    rates = [polynomial_derivative(positive, da, c2, c1)
             - polynomial_derivative(reflected, db, c2, c1)
             for da, db in zip(positive_rates, reflected_rates, strict=True)]
    return matrix, rates


def trace(matrix):
    value = sum(matrix[i, i] for i in range(matrix.nrows()))
    assert value.imag.contains(0)
    return value.real


def eigenvalue_rates(matrix, rates, determinant, determinant_rates):
    square = matrix * matrix
    cube = square * matrix
    e1 = trace(square) / 2
    e2 = (e1**2 - trace(square * square) / 2) / 2
    e3 = determinant**2

    def characteristic(c):
        return ((c - e1) * c + e2) * c - e3

    # Approximation only locates brackets. Opposite exact signs and degree
    # three certify one simple squared eigenvalue in each disjoint bracket.
    seeds = sorted(value.real.mid() for value in matrix.eig(algorithm="approx"))[3:]
    eigenvalues = []
    for i, seed in enumerate(seeds):
        precision = 10**21 if seed < arb("1e-4") else 10**13
        center = int((seed * precision + arb(1) / 2).floor().unique_fmpz())
        lo, hi = (arb(center + shift) / precision for shift in (-4, 4))
        assert lo > 0 and (not eigenvalues or lo > eigenvalues[-1])
        sign = (-1)**i
        assert sign * characteristic(lo**2) < 0 < sign * characteristic(hi**2), (i, lo, hi, characteristic(lo**2), characteristic(hi**2))
        eigenvalues.append(lo.union(hi))

    first_rates = [trace(matrix * rate) for rate in rates]
    second_rates = [e1 * first - trace(cube * rate)
                    for first, rate in zip(first_rates, rates, strict=True)]
    third_rates = [2 * determinant * rate for rate in determinant_rates]

    result = []
    for eigenvalue in eigenvalues:
        c = eigenvalue**2
        denominator = (3 * c - 2 * e1) * c + e2
        assert not denominator.contains(0)
        gradient = [((first * c - second) * c + third) / denominator
                    for first, second, third in zip(first_rates, second_rates, third_rates, strict=True)]
        result.append((eigenvalue, c, gradient))
    return result


def spectrum(directory):
    absolute = load(ABSOLUTE, directory)
    joint = load(absolute["JOINT"], directory)
    selector = load(absolute["SELECTOR"], directory)
    sources = {key: load(pin, directory) for key, pin in joint["PINS"].items()}
    gauge, cubic = joint["Gauge"](sources), joint["Cubic"](sources)
    operators, c2, c1 = absolute["fixed_cubic"](selector, sources["graph"], cubic.shell)
    v, _, delta, reference, ratios, _, _ = absolute["matching_inputs"](
        gauge, gauge.epsilon[1], joint["L"], joint["W"]
    )
    _, point, values, _, _, _ = absolute["root_box"](joint, cubic, ratios)
    unit = v * (-reference[2] - delta[1] / 6 - (-values[2]).log() / 3).exp()
    assert arb("74360441291581.58") < unit < arb("74360441291581.59")
    all_rates = cubic.rates(*point)
    rows = []
    for (sector, q, dimension), value, determinant_rate in zip(SECTORS, values, all_rates, strict=True):
        matrix, rates = angular_matrices(operators[q], q, point, c2, c1)
        eigenvalues = eigenvalue_rates(matrix, rates, value, determinant_rate)
        for index, (eigenvalue, c, grad_c) in enumerate(eigenvalues, 1):
            mass = unit * eigenvalue
            assert mass > 1000 and mass / v < (4 * arb.pi()).sqrt()
            rows.append({
                "mass_label": f"{sector}{index}",
                "complex_dimension": dimension,
                "mass": mass,
                "c": c,
                "grad_c": grad_c,
                "grad_mass": [unit * rate / (2 * eigenvalue) for rate in grad_c],
            })
    return rows, point, (c2, c1), unit


def e2(argument):
    # E2(z) <= exp(-z) because the unattenuated t^-2 integral is 1.
    if argument >= 200:
        return arb(0).union(arb(-200).exp())
    return argument.expint(2)


def angular_sum(rows, lo, hi=None):
    total = [arb(0), arb(0)]
    for row in rows:
        c = row["c"]
        factor = e2(c * lo)
        if hi is not None:
            # E2(c*x) decreases with x for every c in its enclosure.
            factor = factor.union(e2(c * hi))
        for j, rate in enumerate(row["grad_c"]):
            total[j] += row["complex_dimension"] * rate * factor
    return total


def cutoff_proof(rows, unit):
    ordered = sorted(rows, key=lambda row: row["c"].mid())
    assert all(0 < row["c"] for row in ordered)
    assert all(a["c"] < b["c"] for a, b in zip(ordered, ordered[1:]))
    assert ordered[0]["mass_label"] == "C1"
    assert ordered[0]["grad_c"][1] > 0
    assert all(row["grad_c"][1] < 0 for row in ordered[1:])
    assert sum(row["complex_dimension"] for row in ordered) == 30

    # After division by the smallest-mass E2, the b-component strictly
    # increases, since each other normalized E2 is a decreasing tail mean.
    b_lo, b_hi = (arb(i) * 10**16 for i in (4, 5))
    b_endpoints = [angular_sum(rows, x)[1] for x in (b_lo, b_hi)]
    assert b_endpoints[0] < 0 < b_endpoints[1]
    b_zero_band = angular_sum(rows, b_lo, b_hi)
    assert b_zero_band[0] > 0

    # x = s^2/Q^2. The first vector is in the negative quadrant.
    x1 = arb(1)
    first = angular_sum(rows, x1)
    assert first[0] < 0 and first[1] < 0
    x_lo, x_hi = (arb(i) * 10**15 for i in (72, 73))
    second = angular_sum(rows, x_lo, x_hi)
    assert second[1] > 0

    def cross(vector):
        return first[0] * vector[1] - first[1] * vector[0]

    cross_lo = cross(angular_sum(rows, x_lo))
    cross_hi = cross(angular_sum(rows, x_hi))
    assert cross_lo > 0 > cross_hi
    # At a determinant zero, G(x*) = -ratio * G(1). The physical
    # derivative brings another factor of 1/x before taking a mixture.
    ratio = -second[1] / first[1]
    assert ratio > 0
    x_band = x_lo.union(x_hi)
    weight_at_unit = ratio / (x_band + ratio)
    assert 0 < weight_at_unit < 1

    return {
        "unique_b_zero_x_bracket": [str(b_lo.unique_fmpz()), str(b_hi.unique_fmpz())],
        "b_zero_bracket_endpoint_values_ticks_1e-19": [enclose(value, 19) for value in b_endpoints],
        "a_component_on_b_zero_bracket_ticks_1e-16": enclose(b_zero_band[0], 16),
        "first_x": 1,
        "first_G_ticks_1e-12": [enclose(value, 12) for value in first],
        "second_x_bracket": [str(x_lo.unique_fmpz()), str(x_hi.unique_fmpz())],
        "second_b_component_ticks_1e-19": enclose(second[1], 19),
        "determinant_endpoint_ticks_1e-19": [enclose(cross_lo, 19), enclose(cross_hi, 19)],
        "first_Q_GeV_ticks_1e-2": enclose(unit, 2),
        "second_Q_GeV_ticks_1e-2": enclose(unit / x_band.sqrt(), 2),
        "stationary_probability_at_first_Q_ticks_1e-33": enclose(weight_at_unit, 33),
    }


def enclose(value, places):
    ticks = value * 10**places
    return [str(ticks.lower().floor().unique_fmpz()), str(ticks.upper().ceil().unique_fmpz())]


def main():
    if not __debug__:
        raise RuntimeError("Run with Python assertions enabled.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pins", type=Path, help="offline files under <commit>/<research-relative path>")
    args = parser.parse_args()
    ctx.prec, ctx.threads = 256, 1
    rows, point, coefficients, unit = spectrum(args.pins)
    proof = cutoff_proof(rows, unit)
    certificate = {
        "anchor": ANCHOR,
        "u": 1,
        "orientation": "H[end,start]",
        "fixed_unit_GeV_ticks_1e-2": enclose(unit, 2),
        "root_radian_ticks_1e-23": [enclose(angle, 23) for angle in point],
        "selector_quadratic_linear_ticks_1e-25": [enclose(value, 25) for value in coefficients],
        "angular_order": ["a", "b"],
        "nine_Dirac_multiplets": [
            {
                "mass_label": row["mass_label"],
                "complex_dimension": row["complex_dimension"],
                "signed_flat_weight": -4 * row["complex_dimension"],
                "mass_GeV_ticks_1e-3": enclose(row["mass"], 3),
                "mass_derivatives_GeV_per_radian": [enclose(rate, 0) for rate in row["grad_mass"]],
                "c_derivatives_per_radian_ticks_1e-22": [enclose(rate, 22) for rate in row["grad_c"]],
            }
            for row in rows
        ],
        "increasing_mass_order": [row["mass_label"] for row in sorted(rows, key=lambda row: row["c"].mid())],
        "c_definition": "m^2/s^2",
        "x_definition": "s^2/Q^2",
        "G_definition": "sum of complex dimension times angular c gradient times E_2(c*x)",
        "cutoff_proof": proof,
        "stationary_at_any_hard_cutoff": False,
        "common_direction_of_strict_sign": False,
        "stationary_positive_two_cutoff_mixture_exists": True,
        "evidence": "conditional written proof with directed Arb bounds",
    }
    print(json.dumps(certificate, indent=2))


if __name__ == "__main__":
    main()
