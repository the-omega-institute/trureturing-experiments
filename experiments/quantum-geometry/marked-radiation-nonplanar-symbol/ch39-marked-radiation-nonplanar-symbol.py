"""Tensor Fourier replay of the marked radiation cubic on scalar triads.

Run with Python 3, NumPy and mpmath. Each bitmask selects a distinct linear
Fourier input in a multilinear jet. The full mask reads the cubic coefficient,
while the bit labels preserve the multiplicities of a repeated daughter.
"""

from itertools import product

import mpmath as mp
import numpy as np


mp.mp.dps = 65
C = 1 / mp.sqrt(3)
J = mp.j * C
DIMENSION = 3
IDENTITY = np.eye(DIMENSION, dtype=object)
FULL_MASK = 7


def add(left, right, factor=1):
    combined = left.copy()
    for mask, coefficient in right.items():
        combined[mask] = combined.get(mask, 0) + factor * coefficient
    return combined


def scale(jet, factor):
    return {mask: factor * coefficient for mask, coefficient in jet.items()}


def contract(equation, *tensors):
    """Small explicit tensor contractions that preserve multiprecision."""
    sources, target = equation.split("->")
    sources = sources.split(",")
    summed = "".join(sorted(set("".join(sources)) - set(target)))
    result = np.empty((DIMENSION,) * len(target), dtype=object)
    external_indices = product(range(DIMENSION), repeat=len(target))
    for external in external_indices:
        known = dict(zip(target, external))
        value = 0
        for internal in product(range(DIMENSION), repeat=len(summed)):
            known.update(zip(summed, internal))
            term = 1
            for labels, tensor in zip(sources, tensors):
                term *= tensor[tuple(known[index] for index in labels)]
            value += term
        result[external] = value
    return result if target else result[()]


def tensor_product(equation, left, right):
    result = {}
    for left_mask, first in left.items():
        for right_mask, second in right.items():
            if left_mask & right_mask:
                continue
            mask = left_mask | right_mask
            result[mask] = result.get(mask, 0) + contract(equation, first, second)
    return result


def matrix_product(left, right):
    return tensor_product("ij,jk->ik", left, right)


def gradient(jet, modes):
    result = {}
    for mask, coefficient in jet.items():
        frequency = np.array([mp.j * int(k) for k in modes[mask]], dtype=object)
        result[mask] = np.multiply.outer(frequency, coefficient)
    return result


def ricci_scalar(shape, modes):
    shape_square = matrix_product(shape, shape)
    shape_cube = matrix_product(shape, shape_square)
    even = add({0: IDENTITY}, shape_square, mp.mpf(1) / 2)
    odd = add(shape, shape_cube, mp.mpf(1) / 6)
    metric = add(even, odd)
    inverse = add(even, odd, -1)
    lower = {}
    for mask, derivative in gradient(metric, modes).items():
        lower[mask] = (
            derivative.transpose(1, 0, 2) + derivative.transpose(1, 2, 0) - derivative
        ) / mp.mpf(2)
    connection = tensor_product("kl,lij->kij", inverse, lower)
    derivative = gradient(connection, modes)
    first = {mask: contract("kkij->ij", entry) for mask, entry in derivative.items()}
    second = {mask: contract("jkik->ij", entry) for mask, entry in derivative.items()}
    ricci = add(first, second, -1)
    ricci = add(ricci, tensor_product("kkl,lij->ij", connection, connection))
    ricci = add(ricci, tensor_product("kjl,lik->ij", connection, connection), -1)
    for entry in connection.values():
        assert max(map(abs, contract("kik->i", entry))) < mp.mpf("1e-42")
    return tensor_product("ij,ij->", inverse, ricci), metric, inverse


def mode_norm(mode):
    return mp.sqrt(sum(int(component)**2 for component in mode))


def tensor_bracket(vectors, expansion, temporal_signs=(1, -1, -1)):
    vectors = np.asarray(vectors, dtype=np.int64)
    assert np.all(vectors.sum(axis=0) == 0)
    modes = {
        mask: sum((vector for index, vector in enumerate(vectors) if mask & (1 << index)), np.zeros(3, dtype=int))
        for mask in range(8)
    }

    # The fixture uses M=a_rad=1 and aH=1 in the exact radiation background.
    a = 1 / expansion
    h = expansion / a
    volume = a**3
    Z = 3 * a**2 * expansion
    enthalpy = 4 * a * expansion**2
    curvature_prefactor = a / 2
    rest_energy = 3 * volume * h**2
    shape, basis, u, W = {}, {}, {}, {}
    for index, (vector, sign) in enumerate(zip(vectors, temporal_signs)):
        mask = 1 << index
        radius = mode_norm(vector)
        direction = np.array([mp.mpf(int(component)) / radius for component in vector], dtype=object)
        basis[mask] = 3 * np.outer(direction, direction) - IDENTITY
        u[mask] = sign * J * radius - 2 * expansion
        W[mask] = -Z * (u[mask] + expansion)
        shape[mask] = u[mask] * basis[mask]

    curvature, metric, inverse_metric = ricci_scalar(shape, modes)
    trace = {0: -Z}
    momentum = {}
    for mask in shape:
        trace[mask] = curvature_prefactor * curvature[mask] / (2 * h)
        expected = -curvature_prefactor / h * mode_norm(modes[mask])**2 * u[mask]
        assert mp.almosteq(trace[mask], expected, rel_eps=mp.mpf("1e-56"))
        momentum[mask] = (W[mask] - trace[mask]) * basis[mask] / mp.mpf(6)

    # The canonical logarithmic momentum P gives the mixed ADM momentum
    # P - [S,P]/2 + [S,[S,P]]/12, up to the separate scalar trace.
    commutator = add(matrix_product(shape, momentum), matrix_product(momentum, shape), -1)
    nested = add(matrix_product(shape, commutator), matrix_product(commutator, shape), -1)
    mixed_momentum = add(add(momentum, commutator, -mp.mpf(1) / 2), nested, mp.mpf(1) / 12)
    kinetic = scale(tensor_product("ij,ji->", mixed_momentum, mixed_momentum), 2 / volume)
    assert abs(kinetic[FULL_MASK]) < mp.mpf("1e-40")
    geometry = scale(curvature, -curvature_prefactor)
    pressure_source = tensor_product("ab,iba->i", momentum, gradient(shape, modes))
    metric_source = tensor_product(
        "ac,ica->i", matrix_product(mixed_momentum, inverse_metric), gradient(metric, modes)
    )
    for entry in add(metric_source, pressure_source, -1).values():
        assert max(map(abs, entry)) < mp.mpf("1e-40")
    divergence = {
        mask: contract("jji->i", derivative)
        for mask, derivative in gradient(mixed_momentum, modes).items()
    }
    spatial_source = add(pressure_source, divergence, -2)

    def constraint():
        full_momentum = add(spatial_source, gradient(trace, modes), -mp.mpf(2) / 3)
        pressure_covector = tensor_product("ij,j->i", inverse_metric, full_momentum)
        pressure = scale(tensor_product("i,i->", full_momentum, pressure_covector), 1 / (2 * enthalpy * a**2))
        trace_kinetic = scale(tensor_product(",->", as_tensors(trace), as_tensors(trace)), -1 / (3 * volume))
        return add(add(add(add(geometry, kinetic), trace_kinetic), pressure), {0: rest_energy})

    for order in (2, 3):
        residual = constraint()
        for mask in range(1, 8):
            if mask.bit_count() == order:
                trace[mask] = -residual[mask] / (2 * h)
    assert max(map(abs, constraint().values())) < mp.mpf("1e-40")

    # H_eta,3=-2 a h T3. The ordered convention divides by two.
    # Strip the same common factor aA/c^2 as the planar coefficient.
    return (-a * h * trace[FULL_MASK]) / (a * curvature_prefactor / C**2), mp.fprod(u.values())


def as_tensors(scalar):
    return {mask: np.asarray(coefficient, dtype=object) for mask, coefficient in scalar.items()}


def planar_bracket(first, second, expansion):
    joined = first + second
    kpq = joined * first * second
    difference = joined**2 - first * second
    return (
        -mp.mpf("4.5") * J * C**4 * kpq * difference
        - 5 * expansion * C**4 * (first**2 * second**2 + joined**2 * (first**2 + second**2))
        + mp.mpf("1.5") * J * C**2 * expansion**2 * kpq
        + 4 * expansion**3 * C**2 * difference
    )


def check_planar_and_symmetries():
    for expansion in (mp.mpf(1), mp.mpf("0.7")):
        for first, second in ((1, 1), (1, 2), (3, 5)):
            triad = ((-first - second, 0, 0), (first, 0, 0), (second, 0, 0))
            actual, _ = tensor_bracket(triad, expansion)
            assert mp.almosteq(actual, planar_bracket(first, second, expansion), rel_eps=mp.mpf("1e-55"))
    expansion = mp.mpf("0.9")
    triad = np.array(((-4, -3, 0), (1, 2, -2), (3, 1, 2)))
    actual, _ = tensor_bracket(triad, expansion)
    rotated, _ = tensor_bracket(triad[:, [2, 0, 1]], expansion)
    reflected, _ = tensor_bracket(triad * [-1, 1, 1], expansion)
    swapped, _ = tensor_bracket(triad[[0, 2, 1]], expansion)
    conjugate, _ = tensor_bracket(-triad, expansion, (-1, 1, 1))
    assert mp.almosteq(rotated, actual, rel_eps=mp.mpf("1e-55"))
    assert mp.almosteq(reflected, actual, rel_eps=mp.mpf("1e-55"))
    assert mp.almosteq(swapped, actual, rel_eps=mp.mpf("1e-55"))
    assert mp.almosteq(conjugate, actual.conjugate(), rel_eps=mp.mpf("1e-55"))
    print("Six planar fixtures collapse to the planar symbol. Axis symmetries and conjugation agree.")


def check_primitive_neighbors():
    expansion = mp.mpf(1)
    errors = []
    for n in (8, 32, 128, 512):
        p, q = (n, 1, 0), (n + 1, 1, 0)
        triad = ((-2 * n - 1, -2, 0), p, q)
        actual, _ = tensor_bracket(triad, expansion)
        planar = planar_bracket(mode_norm(p), mode_norm(q), expansion)
        errors.append(abs(actual / planar - 1))
        print(f"Primitive n={n:3d}, relative departure from the planar value {mp.nstr(errors[-1], 9)}.")
    assert errors[-1] < mp.mpf("1e-4") and errors[-1] < errors[0] / 256


def check_fixed_transverse():
    for transverse, expansion, split in (
        ((1, 0), mp.mpf(1), mp.mpf(1) / 3),
        ((2, -1), mp.mpf("0.7"), mp.mpf(2) / 5),
        ((0, 3), mp.mpf("1.25"), mp.mpf(1) / 2),
    ):
        ell_y, ell_z = transverse
        ell_squared = ell_y**2 + ell_z**2
        errors = []
        for k in (32, 128, 512, 2048):
            first = int(k * split)
            second = k - first
            vectors = ((-k, 0, 0), (first, ell_y, ell_z), (second, -ell_y, -ell_z))
            actual, u_prod = tensor_bracket(vectors, expansion)
            delta = actual - planar_bracket(first, second, expansion)
            predicted = (5 / (24 * expansion**2)) * k**2 * ell_squared * u_prod
            ratio = delta / predicted
            errors.append(abs(ratio - 1))
            leading_u_product = -mp.j * C**3 * k * first * second
            assert k * abs(u_prod / leading_u_product - 1) < 30
            assert k * errors[-1] < 8
            print(f"ell={transverse}, H={expansion}, K={k:4d}, angular correction ratio {mp.nstr(ratio, 11)}.")
        assert errors[-1] < mp.mpf("0.02") and errors[-1] < errors[0] / 16


if __name__ == "__main__":
    check_planar_and_symmetries()
    check_primitive_neighbors()
    check_fixed_transverse()
