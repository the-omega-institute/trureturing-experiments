"""Certify the mass-1/4 unit-charge Wilson gap on the whole clock torus."""

from fractions import Fraction
from hashlib import sha256
from itertools import product
import json
import os
from pathlib import Path
import runpy
import sys

for variable in ("BLIS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS",
                 "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[variable] = "1"
sys.dont_write_bytecode = True

import numpy as np
from flint import acb, acb_mat, arb, ctx, fmpz_mat


ROOT = Path(__file__).resolve().parent
SOURCE = "ch39-free-torus-magnetic-cover.py"
SOURCE_SHA = "87e1eff9afe6c818519f0bec0bd58eb7bad1029a529b3e3eefb48404a68c44b5"
PERIOD = 13
GRID = 16
ENTRY_SCALE = 2**28
FACTOR_SCALE = 2**20
GRAM_SCALE = FACTOR_SCALE**2
SHIFT = Fraction(57, 64)
INVERSE_ERROR = Fraction(1, 10**9)
SCHUR_GAP = Fraction(23, 50)


def green_compression(magnetic, sites):
    g5, hops = magnetic["spin_coefficients"]()
    spin = [g5] + [(hop - hop.conjugate().transpose()) * acb(0, 1) for hop in hops]
    for hop in hops:
        for a, b in product(range(4), repeat=2):
            if a // 2 == b // 2:
                assert hop[a, b] == (0 if a != b else (-1 if a < 2 else 1) / 2)

    roots = magnetic["powers"](magnetic["primitive13"](), PERIOD)
    momenta = range(PERIOD)
    entries = []
    for k in product(momenta, repeat=4):
        phases = [roots[j % PERIOD] for j in (*k, -sum(k))]
        scalar = arb(19) / 4 - sum(z.real for z in phases)
        sines = [z.imag for z in phases]
        total = sum(sines)
        # Multiplication also works for balls containing zero.
        square = scalar * scalar + sum(s * s for s in sines) - total * total / 5
        if any(k):
            assert square > arb(1) / 16, (k, square)
        else:
            assert square == arb(1) / 16
        entries.extend(coefficient / square for coefficient in (scalar, *sines))

    # Inverse Fourier transform of the six scalar coefficient arrays.
    transform = acb_mat([[roots[i * j % PERIOD] / PERIOD for j in momenta]
                         for i in momenta])
    for _ in range(4):
        data = transform * acb_mat(PERIOD, PERIOD**3 * 6, entries)
        entries = [data[a, 6 * ((b * PERIOD + c) * PERIOD + d) + f]
                   for b, c, d, a in product(momenta, repeat=4) for f in range(6)]

    green = acb_mat(4 * len(sites), 4 * len(sites))
    blocks = {}
    for i, x in enumerate(sites):
        for j, y in enumerate(sites):
            delta = tuple((a - b) % PERIOD for a, b in zip(x, y, strict=True))
            if delta not in blocks:
                a, b, c, d = delta
                start = 6 * (((a * PERIOD + b) * PERIOD + c) * PERIOD + d)
                blocks[delta] = sum((matrix * entries[start + f]
                                     for f, matrix in enumerate(spin)), acb_mat(4, 4))
            block = blocks[delta]
            for a, b in product(range(4), repeat=2):
                green[4 * i + a, 4 * j + b] = block[a, b]
    return green


def quantize(z):
    scaled = z * ENTRY_SCALE
    real, imag = round(float(scaled.real)), round(float(scaled.imag))
    assert abs(scaled - acb(real, imag)) < 1
    # One free term and at most ten edge terms can accumulate at an entry.
    assert abs(real) + abs(imag) < 2**40
    return real, imag


def quantized_chiral_blocks(base, site_count):
    size = site_count * 2
    blocks = []
    assert base == base.conjugate().transpose()
    for offset, sign in ((0, 1), (2, -1)):
        indices = [4 * site + offset + spin for site in range(site_count) for spin in range(2)]
        real = np.zeros((size, size), dtype=np.int64)
        imag = np.zeros_like(real)
        for i, a in enumerate(indices):
            for j, b in enumerate(indices[:i + 1]):
                r, s = quantize(sign * base[a, b])
                real[i, j] = real[j, i] = r
                imag[i, j], imag[j, i] = s, -s
                assert i != j or s == 0
        blocks.append((real, imag))
    return blocks


def vertex_update(links, u, v, size):
    real = np.zeros((size, size), dtype=np.int64)
    imag = np.zeros_like(real)
    roots = {}
    for i, j, p, q in links:
        angle = (p * u + q * v) % GRID
        if angle not in roots:
            phase = acb(0, 2 * arb.pi() * angle / GRID).exp()
            roots[angle] = quantize((1 - phase) / 2)
        a, b = roots[angle]
        for spin in range(2):
            x, y = 2 * i + spin, 2 * j + spin
            real[x, y] += a
            real[y, x] += a
            imag[x, y] += b
            imag[y, x] -= b
    return real, imag


def max_abs(array):
    return max(int(array.max()), -int(array.min()))


def gram_residual(real, imag):
    # NumPy proposes a dyadic factor. FLINT computes its Gram matrix exactly.
    size = len(real)
    matrix = (real + 1j * imag) / ENTRY_SCALE
    matrix[np.diag_indices(size)] -= float(SHIFT)
    factor = np.linalg.cholesky(matrix)
    assert np.all(np.isfinite(factor)) and np.max(np.abs(factor)) < 4
    a = np.rint(factor.real * FACTOR_SCALE).astype(np.int64)
    b = np.rint(factor.imag * FACTOR_SCALE).astype(np.int64)
    multiplier = GRAM_SCALE // ENTRY_SCALE
    shift = int(SHIFT * GRAM_SCALE)
    # Bound both residual components and their complete row sums before int64 arithmetic.
    gram_bound = size * (max_abs(a)**2 + max_abs(b)**2)
    target_bound = multiplier * max(max_abs(real), max_abs(imag)) + shift
    assert 2 * size * (gram_bound + target_bound) < 2**63
    ar, bi = fmpz_mat(a.tolist()), fmpz_mat(b.tolist())
    cross = bi * ar.transpose()
    gram_real = np.array((ar * ar.transpose() + bi * bi.transpose()).tolist(), dtype=np.int64)
    gram_imag = np.array((cross - cross.transpose()).tolist(), dtype=np.int64)
    rr = multiplier * real - gram_real
    rr[np.diag_indices(size)] -= shift
    ri = multiplier * imag - gram_imag
    return int(np.max(np.sum(np.abs(rr) + np.abs(ri), axis=1)))


def main():
    if not __debug__:
        raise SystemExit("Replay requires Python assertions.")
    ctx.prec, ctx.threads = 128, 1
    assert sha256((ROOT / SOURCE).read_bytes()).hexdigest() == SOURCE_SHA
    cover = runpy.run_path(str(ROOT / SOURCE))
    magnetic = cover["load_magnetic"]()
    addresses, sites = magnetic["closed"]["paths"]()
    digest = cover["digest"](sorted([*x, j, p, q] for (x, j), (p, q) in addresses.items()))
    assert magnetic["N"] == PERIOD and digest == cover["EDGE_SHA"]
    assert (len(addresses), len(sites)) == (425, 259)
    offsets = {site: i for i, site in enumerate(sites)}
    links = [(offsets[x], offsets[magnetic["shift"](x, magnetic["STEPS"][j])], p, q)
             for (x, j), (p, q) in addresses.items()]
    degree = [0] * len(sites)
    squares = degree.copy()
    for i, j, p, q in links:
        assert i != j
        for site in (i, j):
            degree[site] += 1
            squares[site] += p * p + q * q
    assert max(degree) <= 10 and max(squares) == 44

    green = green_compression(magnetic, sites)
    base, inverse_error = magnetic["inverse_certificate"](green)
    del green
    assert inverse_error < arb(INVERSE_ERROR.numerator) / INVERSE_ERROR.denominator
    blocks = quantized_chiral_blocks(base, len(sites))
    del base
    size = 2 * len(sites)
    vertices = set(product(range(GRID), repeat=2))
    reflection = {z: tuple(-coordinate % GRID for coordinate in z) for z in vertices}
    representatives = sorted(z for z in vertices if z <= reflection[z])
    assert len(representatives) == 130
    assert set(representatives) | {reflection[z] for z in representatives} == vertices
    max_residual = [0, 0]
    for u, v in representatives:
        dr, di = vertex_update(links, u, v, size)
        for chirality, (real, imag) in enumerate(blocks):
            residual = gram_residual(real + dr, imag + di)
            assert residual < GRAM_SCALE // 1024, (u, v, chirality, residual)
            max_residual[chirality] = max(max_residual[chirality], residual)

    node_gap = (SHIFT - Fraction(max(max_residual), GRAM_SCALE)
                - Fraction(size + max(degree), ENTRY_SCALE) - INVERSE_ERROR)
    assert node_gap > Fraction(889, 1000)
    # Linear interpolation in each coordinate, using pi < 355/113.
    width = Fraction(2 * 355, GRID * 113)
    interpolation_error = max(squares) * width**2 / 16
    assert interpolation_error < Fraction(17, 40)
    assert node_gap - interpolation_error > SCHUR_GAP
    free_inverse, defect_norm = 4, 20
    full_gap = 1 / (free_inverse + free_inverse**2 * (
        defect_norm + defect_norm**2 / SCHUR_GAP))
    print(json.dumps({
        "mass": "1/4", "period": PERIOD, "fourier_fibers": PERIOD**4,
        "free_gap": "1/4", "edge_sha256": digest, "edges": len(links), "sites": len(sites),
        "max_degree": max(degree), "max_squared_address_degree": max(squares),
        "spin_block_dimension": size, "schur_dimension": 2 * size,
        "checked_vertices": len(representatives), "covered_vertices": len(vertices),
        "covered_closed_cells": GRID**2, "covered_area_fraction": "1",
        "gram_residual_max_numerators": max_residual, "gram_residual_denominator": GRAM_SCALE,
        "inverse_error_upper": str(INVERSE_ERROR), "vertex_gap_lower": str(node_gap),
        "interpolation_error_upper": str(interpolation_error),
        "schur_gap_lower": str(SCHUR_GAP), "wilson_gap_lower": str(full_gap),
        "full_inertia_negative_positive": [2 * PERIOD**4] * 2, "index": 0,
    }, sort_keys=True, allow_nan=False), flush=True)


if __name__ == "__main__":
    main()
