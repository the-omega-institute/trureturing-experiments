"""Replay the marked radiation quartic on two traveling scalar modes.

Run with Python 3, NumPy and mpmath. The optional first argument selects
the pinned #2199 tensor replay. The chart slice uses a=M=h=1.
"""

from argparse import ArgumentParser
from collections import Counter, defaultdict
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
from runpy import run_path

import mpmath as mp
import numpy as np


GEOMETRY_SHA = "650c1a7bef1054549558eb4a980644e4b4e9da1cfebfa2cf54e1b36fa55eb85c"
FULL = 15


def four_label_ricci(geometry, shape, modes):
    add, multiply = geometry["add"], geometry["matrix_product"]
    gradient, contract = geometry["gradient"], geometry["contract"]
    tensors = geometry["tensor_product"]
    square = multiply(shape, shape)
    cube = multiply(square, shape)
    fourth = multiply(cube, shape)
    even = add(add({0: geometry["IDENTITY"]}, square, mp.mpf(1) / 2), fourth, mp.mpf(1) / 24)
    odd = add(shape, cube, mp.mpf(1) / 6)
    metric, inverse = add(even, odd), add(even, odd, -1)
    connection_lower = {
        mask: (value.transpose(1, 0, 2) + value.transpose(1, 2, 0) - value) / 2
        for mask, value in gradient(metric, modes).items()
    }
    connection = tensors("kl,lij->kij", inverse, connection_lower)
    derivative = gradient(connection, modes)
    contracted = {mask: contract("kkij->ij", value) for mask, value in derivative.items()}
    trace_derivative = {mask: contract("jkik->ij", value) for mask, value in derivative.items()}
    ricci = add(contracted, trace_derivative, -1)
    ricci = add(ricci, tensors("kkl,lij->ij", connection, connection))
    ricci = add(ricci, tensors("kjl,lik->ij", connection, connection), -1)
    return tensors("ij,ij->", inverse, ricci), inverse


def quartic_tensor(geometry, k, ell, *, keep_mean=True, scattering=False):
    add, scale, multiply = geometry["add"], geometry["scale"], geometry["matrix_product"]
    tensors, as_tensors = geometry["tensor_product"], geometry["as_tensors"]
    gradient, contract, norm = geometry["gradient"], geometry["contract"], geometry["mode_norm"]
    eye = geometry["IDENTITY"]
    vectors = np.array((k, -k, ell, -ell))
    modes = {
        mask: sum((vector for index, vector in enumerate(vectors) if mask & (1 << index)), np.zeros(3, dtype=int))
        for mask in range(FULL + 1)
    }

    # Expansion and scale factor are one. Each Fourier input has unit xi
    # amplitude. Its oscillator and coordinate-volume factors are added later.
    c = 1 / mp.sqrt(3)
    shape, canonical, linear_trace = {}, {}, {}
    signs = (-1, -1, 1, 1) if scattering else (-1, 1, -1, 1)
    for index, vector in enumerate(vectors):
        mask = 1 << index
        radius = norm(vector)
        direction = np.array([mp.mpf(int(value)) / radius for value in vector], dtype=object)
        basis = 3 * np.outer(direction, direction) - eye
        u = signs[index] * mp.j * c * radius - 2
        shape[mask] = u * basis
        linear_trace[mask] = -radius**2 * u / 2
        shifted = -3 * (u + 1)
        canonical[mask] = (shifted - linear_trace[mask]) * basis / 6
    curvature, inverse = four_label_ricci(geometry, shape, modes)
    trace = {0: mp.mpf(-3), **linear_trace}
    assert all(mp.almosteq(value, curvature[mask] / 4) for mask, value in linear_trace.items())

    commutator = add(multiply(shape, canonical), multiply(canonical, shape), -1)
    nested = add(multiply(shape, commutator), multiply(commutator, shape), -1)
    mixed = add(add(canonical, commutator, -mp.mpf(1) / 2), nested, mp.mpf(1) / 12)
    kinetic = scale(tensors("ij,ji->", mixed, mixed), 2)
    divergence = {
        mask: contract("jji->i", value)
        for mask, value in gradient(mixed, modes).items()
    }
    spatial = add(tensors("ab,iba->i", canonical, gradient(shape, modes)), divergence, -2)
    gravity = add(kinetic, curvature, -mp.mpf(1) / 2)

    def row():
        source = add(spatial, gradient(trace, modes), -mp.mpf(2) / 3)
        norm_squared = tensors("i,i->", source, tensors("ij,j->i", inverse, source))
        pressure_contact = tensors(",->", as_tensors(norm_squared), as_tensors(norm_squared))
        trace_square = tensors(",->", as_tensors(trace), as_tensors(trace))
        total = add(gravity, trace_square, -mp.mpf(1) / 3)
        total = add(total, norm_squared, mp.mpf(1) / 8)
        total = add(total, pressure_contact, -mp.mpf(1) / 768)
        return add(total, {0: mp.mpf(3)})

    for degree in (2, 3, 4):
        residual = row()
        for mask in range(1, FULL + 1):
            if mask.bit_count() == degree and (keep_mean or any(modes[mask]) or degree != 2):
                trace[mask] = -residual[mask] / 2
    if keep_mean:
        assert max(map(abs, row().values())) < mp.mpf("1e-65")
    else:
        assert max(abs(value) for mask, value in row().items() if mask.bit_count() == 2) > 1
    # Isolate |grad T2|^2 by taking precisely the degree-two trace on each leg.
    gradient_two = gradient({mask: value for mask, value in trace.items() if mask.bit_count() == 2}, modes)
    pressure_gradient = tensors("i,i->", gradient_two, gradient_two)[FULL] / 18

    V = (2 * mp.pi)**3
    L = 1 / (3 * c)
    normalization = V * L**4 / ((2 * V * c)**2 * norm(k) * norm(ell))
    return -2 * trace[FULL] * normalization, pressure_gradient * normalization


def exact_gradient_mean():
    k, ell = (1, 0, 0), (0, 1, 0)
    product_modes = [
        tuple(first * x + second * y for x, y in zip(k, ell))
        for first in (1, -1) for second in (1, -1)
    ]
    assert sum(sum(x**2 for x in mode) for mode in product_modes) == 8
    # |b_N|^2/N -> c/(6 V); gamma=(1/2)^2/2=1/8. Remove the one
    # remaining inverse volume to recover the rational coefficient.
    coefficient = Fraction(8, 3 * 36) * Fraction(1, 8)**2 * Fraction(1, 18)
    assert coefficient == Fraction(1, 15552)


def leading_dilation(geometry, k, ell):
    r, s = geometry["mode_norm"](k), geometry["mode_norm"](ell)
    angular = 1 - (mp.mpf(int(k @ ell)) / (r * s))**2
    return r**5 * s**5 * (r**2 + s**2) * angular**2 / (31104 * (2 * mp.pi)**3)


def check_tensors(geometry):
    for first, second in (((1, 0, 0), (0, 1, 0)), ((1, 0, 1), (1, 2, 0)), ((2, 1, 0), (-1, 2, 2))):
        k, ell = np.array(first), np.array(second)
        expected = leading_dilation(geometry, k, ell)
        errors = []
        for scale in (16, 64, 256):
            full, from_gradient = quartic_tensor(geometry, scale * k, scale * ell)
            actual = full / (expected * scale**12)
            gradient_ratio = from_gradient / (expected * scale**12)
            assert abs(actual.imag) < mp.mpf("1e-65")
            assert abs(gradient_ratio.imag) < mp.mpf("1e-65")
            assert scale**2 * abs(actual - gradient_ratio) < 4
            errors.append(abs(actual.real - 1))
            print(f"k={first}, l={second}, N={scale}, full / leading={mp.nstr(actual.real, 11)}, "
                  f"gradient / leading={mp.nstr(gradient_ratio.real, 11)}.")
        assert errors[-1] < mp.mpf(".001") and errors[-1] < errors[0] / 20
    k, ell = np.array([1, 0, 0]), np.array([0, 1, 0])
    full, _ = quartic_tensor(geometry, k, ell)
    omitted, _ = quartic_tensor(geometry, k, ell, keep_mean=False)
    assert abs(full - omitted) > mp.mpf("1e-8")
    print("Omitting quadratic trace means changes the full quartic even at the orthogonal unit pair.")
    expected = leading_dilation(geometry, k, ell)
    for scale in (64, 256):
        full, from_gradient = quartic_tensor(geometry, scale * k, scale * ell, scattering=True)
        ratio, gradient_ratio = full / (expected * scale**12), from_gradient / (expected * scale**12)
        assert abs(ratio - 1) < mp.mpf(".001")
        assert abs(gradient_ratio - 1) < mp.mpf(".001")
        print(f"Opposite-pair scattering N={scale}, full / leading={mp.nstr(ratio, 11)}.")


def check_wick_visibility():
    # Signed coordinate IDs stand for k,l,-k,-l.
    k, ell = 1, 2
    kernel = {
        ((k, ell), (k, ell)): Fraction(1, 15552),
        ((-ell, -k, k, ell), ()): Fraction(1, 5),
        ((), (-ell, -k, k, ell)): Fraction(1, 5),
        ((-k, k, k), (k,)): Fraction(2, 7),
        ((k,), (-k, k, k)): Fraction(2, 7),
        ((-ell, ell), (-k, k)): Fraction(1, 15552),
        ((-k, k), (-ell, ell)): Fraction(1, 15552),
    }

    def apply(state):
        image = defaultdict(Fraction)
        for (creators, annihilators), amplitude in kernel.items():
            occupations = Counter(state)
            weight = 1
            for mode in annihilators:
                weight *= occupations[mode]
                occupations[mode] -= 1
            if weight:
                occupations.update(creators)
                image[tuple(sorted(occupations.elements()))] += weight * amplitude
        return image

    vacuum = apply(())
    assert vacuum and vacuum[()] == vacuum[(-k, k)] == 0
    assert apply((k,))[(k,)] == 0
    assert apply((k, ell))[(k, ell)] == Fraction(1, 15552)
    assert apply((-k, k))[(-ell, ell)] == Fraction(1, 15552)
    print("Exact Wick ladders give zero vacuum and one-particle diagonals and zero vacuum-to-pair.")
    print("The normalized k,l state reads the quartic coefficient.")


def main():
    adjacent = Path(__file__).resolve().parent.parent
    parser = ArgumentParser(description=__doc__)
    parser.add_argument(
        "tensor_replay", nargs="?", type=Path,
        default=adjacent / "marked-radiation-nonplanar-symbol/ch39-marked-radiation-nonplanar-symbol.py",
    )
    source = parser.parse_args().tensor_replay
    assert sha256(source.read_bytes()).hexdigest() == GEOMETRY_SHA
    geometry = run_path(str(source))
    mp.mp.dps = 105
    exact_gradient_mean()
    check_tensors(geometry)
    check_wick_visibility()


if __name__ == "__main__":
    main()
