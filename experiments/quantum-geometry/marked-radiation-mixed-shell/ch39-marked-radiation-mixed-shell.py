"""Extract a tensor-to-two-scalar cubic from the full marked constraint.

Run with Python 3, NumPy and mpmath. Pass the #2199 tensor replay as the
optional first argument. By default the adjacent lab copy is used.
"""

from hashlib import sha256
from pathlib import Path
from runpy import run_path
import sys

import mpmath as mp
import numpy as np


TENSOR_HASH = "650c1a7bef1054549558eb4a980644e4b4e9da1cfebfa2cf54e1b36fa55eb85c"


def mixed_vertex(geometry, incoming, first, second, expansion, polarization, *, return_rows=False):
    """Full labeled cubic with unit v and scalar xi amplitudes."""
    add, scale = geometry["add"], geometry["scale"]
    gradient, contract = geometry["gradient"], geometry["contract"]
    multiply, tensors = geometry["matrix_product"], geometry["tensor_product"]
    as_tensors, norm = geometry["as_tensors"], geometry["mode_norm"]
    eye = geometry["IDENTITY"]

    vectors = np.array([-np.array(incoming), first, second], dtype=int)
    assert np.all(vectors.sum(axis=0) == 0)
    assert mp.almosteq(contract("ii->", polarization), 0)
    assert mp.almosteq(contract("ij,ij->", polarization, polarization), 1)
    assert max(map(abs, polarization @ vectors[0])) < mp.mpf("1e-65")
    modes = {}
    for mask in range(8):
        modes[mask] = sum(
            (vector for index, vector in enumerate(vectors) if mask & (1 << index)),
            np.zeros(3, dtype=int),
        )

    # M=1, aH=1, with a=1/H in the radiation background.
    a = 1 / expansion
    h, volume = expansion / a, a**3
    A, Z, enthalpy = a / 2, 3 * a**2 * expansion, 4 * a * expansion**2
    shape = {1: (2 / a) * polarization}
    canonical = {1: (a / 2) * (mp.j * norm(incoming) - expansion) * polarization}
    scalar_basis, W = {}, {}
    for mask in (2, 4):
        vector = modes[mask]
        radius = norm(vector)
        direction = np.array([mp.mpf(int(value)) / radius for value in vector], dtype=object)
        scalar_basis[mask] = 3 * np.outer(direction, direction) - eye
        u = -mp.j * radius / mp.sqrt(3) - 2 * expansion
        shape[mask] = u * scalar_basis[mask]
        W[mask] = -Z * (u + expansion)

    curvature, metric, inverse = geometry["ricci_scalar"](shape, modes)
    trace = {0: -Z, **{mask: A * curvature[mask] / (2 * h) for mask in shape}}
    assert abs(trace[1]) < mp.mpf("1e-65")
    for mask in scalar_basis:
        canonical[mask] = (W[mask] - trace[mask]) / 6 * scalar_basis[mask]

    commutator = add(multiply(shape, canonical), multiply(canonical, shape), -1)
    mixed = add(canonical, commutator, -mp.mpf(1) / 2)
    # Only degrees one and two of the mixed momentum can enter the cubic row.
    kinetic = scale(tensors("ij,ji->", mixed, mixed), 2 / volume)
    assert abs(kinetic[7]) < mp.mpf("1e-65")
    metric_source = tensors("ac,ica->i", multiply(mixed, inverse), gradient(metric, modes))
    canonical_source = tensors("ab,iba->i", canonical, gradient(shape, modes))
    for mask, value in add(metric_source, canonical_source, -1).items():
        if mask.bit_count() <= 2:
            assert max(map(abs, value)) < mp.mpf("1e-65")
    divergence = {
        mask: contract("jji->i", value)
        for mask, value in gradient(mixed, modes).items()
    }
    spatial = add(metric_source, divergence, -2)
    geometric = scale(curvature, -A)

    def constraint():
        material_covector = add(spatial, gradient(trace, modes), -mp.mpf(2) / 3)
        pressure = tensors(
            "i,i->", material_covector, tensors("ij,j->i", inverse, material_covector)
        )
        trace_square = tensors(",->", as_tensors(trace), as_tensors(trace))
        total = add(geometric, kinetic)
        total = add(total, pressure, 1 / (2 * enthalpy * a**2))
        total = add(total, trace_square, -1 / (3 * volume))
        return add(total, {0: 3 * volume * h**2})

    frozen_trace_cubic = constraint()[7] if return_rows else None
    for degree in (2, 3):
        residual = constraint()
        for mask in range(1, 8):
            if mask.bit_count() == degree:
                trace[mask] = -residual[mask] / (2 * h)
    assert max(map(abs, constraint().values())) < mp.mpf("1e-65")
    full = -2 * a * h * trace[7]
    return (full, a * frozen_trace_cubic) if return_rows else full


def predicted_sixth(geometry, incoming, first, second, expansion, polarization):
    norm = geometry["mode_norm"]
    a, c = 1 / expansion, 1 / mp.sqrt(3)
    h = expansion / a
    g, d, Z, enthalpy = 2 / a, a / (2 * h), 3 * a**2 * expansion, 4 * a * expansion**2
    K, P, Q = (norm(vector) for vector in (incoming, first, second))
    projection = np.array(first) @ polarization @ np.array(first)
    return a * g * d * Z / (9 * enthalpy * a**2) * projection * K * P * Q * (
        c * (P + Q) - 3 * c**2 * K
    )


def extract_degrees(evaluate):
    integers = tuple(range(1, 10))
    matrix = mp.matrix([[n**degree for degree in range(len(integers))] for n in integers])
    coefficients = mp.lu_solve(matrix, [evaluate(n) for n in integers])
    assert mp.almosteq(evaluate(11), mp.polyval(coefficients[::-1], 11), rel_eps=mp.mpf("1e-65"),
                       abs_eps=mp.mpf("1e-65"))
    assert max(abs(coefficients[degree]) for degree in (7, 8)) < mp.mpf("1e-65")
    return coefficients


def check_fixtures(geometry):
    unit = 1 / mp.sqrt(2)
    cross = np.array([[0, 0, 0], [0, 0, unit], [0, unit, 0]], dtype=object)
    plus = np.array([[0, 0, 0], [0, unit, 0], [0, 0, -unit]], dtype=object)
    fixtures = (
        ("equal resonant", (2, 0, 0), (1, 1, 1), (1, -1, -1), cross, True),
        ("unequal resonant", (4, 0, 0), (-1, 1, 1), (5, -1, -1), cross, True),
        ("off shell", (2, 0, 0), (1, 2, 1), (1, -2, -1), cross, False),
        ("zero projection", (2, 0, 0), (1, 1, 1), (1, -1, -1), plus, True),
        ("off-shell zero projection", (2, 0, 0), (1, 2, 0), (1, -2, 0), cross, False),
    )
    on_shell_fifth = {"equal resonant": 3 / mp.sqrt(2), "unequal resonant": 18 / mp.sqrt(2)}
    for expansion in (mp.mpf(1), mp.mpf("0.7")):
        for name, *columns, polarization, resonant in fixtures:
            incoming, first, second = map(np.array, columns)
            lengths = [geometry["mode_norm"](vector) for vector in (incoming, first, second)]
            gap = (lengths[1] + lengths[2]) / mp.sqrt(3) - lengths[0]
            assert bool(abs(gap) < mp.mpf("1e-65")) == resonant

            def evaluate(multiple):
                return mixed_vertex(
                    geometry, multiple * incoming, multiple * first, multiple * second,
                    expansion, polarization,
                )

            coefficients = extract_degrees(evaluate)
            expected = predicted_sixth(geometry, incoming, first, second, expansion, polarization)
            assert mp.almosteq(coefficients[6], expected, rel_eps=mp.mpf("1e-60"), abs_eps=mp.mpf("1e-60"))
            if name in on_shell_fifth:
                expected_fifth = mp.j * on_shell_fifth[name] / expansion**2
                assert mp.almosteq(coefficients[5], expected_fifth, rel_eps=mp.mpf("1e-60"))
                full, frozen_trace = mixed_vertex(
                    geometry, incoming, first, second, expansion, polarization, return_rows=True
                )
                assert abs(full - frozen_trace) > mp.mpf("0.01")
            elif "zero projection" in name:
                assert max(map(abs, coefficients)) < mp.mpf("1e-65")
            else:
                assert abs(coefficients[6]) > 1
            print(
                f"{name}, H={expansion}: degree six={mp.nstr(coefficients[6], 14)}, "
                f"degree five={mp.nstr(coefficients[5], 14)}, degree four={mp.nstr(coefficients[4], 14)}"
            )


if __name__ == "__main__":
    sibling = Path(__file__).resolve().parent.parent / "marked-radiation-nonplanar-symbol"
    source = Path(sys.argv[1]) if len(sys.argv) > 1 else sibling / "ch39-marked-radiation-nonplanar-symbol.py"
    assert sha256(source.read_bytes()).hexdigest() == TENSOR_HASH
    geometry = run_path(str(source))
    mp.mp.dps = 105
    check_fixtures(geometry)
