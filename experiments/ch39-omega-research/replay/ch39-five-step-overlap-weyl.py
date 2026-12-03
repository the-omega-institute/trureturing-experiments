#!/usr/bin/env python3
"""Certify the periodic five-step overlap-Weyl modulus in small Fourier blocks."""

import argparse
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
import runpy

from flint import acb, acb_mat, arb, ctx
import numpy as np


HERE = Path(__file__).resolve().parent
BASE_NAME = "ch39-five-step-wilson-current.py"
BASE_COMMIT = "db57d859295da66e267e0b32afa5c9bf29a801ad"
BASE_SHA256 = "740a084412e4df75b3cf65cd4484eabb75199b5e9ab51bc825ea2990687139bb"
PERIOD = 16
KEY_DIGITS = 6
SCALE = 10**KEY_DIGITS


def eye(n):
    return acb_mat([[int(i == j) for j in range(n)] for i in range(n)])


def adj(matrix):
    return matrix.conjugate().transpose()


def trace(matrix):
    return sum(matrix[i, i] for i in range(matrix.nrows()))


def norm(matrix):
    return max(sum(abs(z).upper() for z in row).upper() for row in matrix.tolist())


def diagonal(values):
    return acb_mat([[value if i == j else 0 for j in range(len(values))]
                    for i, value in enumerate(values)])


def compress(matrix):
    half = matrix.nrows() // 2
    return acb_mat([[matrix[i, j] for j in range(half)] for i in range(half)])


def widen(matrix, error):
    radius = arb(0, error.upper())
    return acb_mat([[z + acb(radius, radius) for z in row] for row in matrix.tolist()])


def midpoint_array(matrix):
    return [[complex(z.mid()) for z in row] for row in matrix.tolist()]


def enclosure(value):
    assert value.is_finite()
    ticks = SCALE * value
    return [int(ticks.lower().floor().unique_fmpz()),
            int(ticks.upper().ceil().unique_fmpz())]


class Block:
    def __init__(self, hamiltonian, eigenvalues, eigenvectors, exact_zero):
        self.values = list(map(arb, eigenvalues.tolist()))
        self.signs = [1 if value > 0 else -1 for value in self.values]
        self.gap = min(abs(value) for value in self.values)
        assert self.signs.count(1) == len(self.values) // 2
        self.basis = acb_mat([[acb(z.real, z.imag) for z in row]
                              for row in eigenvectors.tolist()])
        self.inverse = self.basis.inv()
        self.residual = norm(self.inverse * hamiltonian * self.basis - diagonal(self.values))
        assert self.residual < self.gap
        self.basis_norm = norm(self.basis)
        self.inverse_norm = norm(self.inverse)
        self.sign = widen(self.basis * diagonal(self.signs) * self.inverse,
                          self.basis_norm * self.inverse_norm
                          * self.residual / (self.gap - self.residual))
        half = len(self.values) // 2
        if exact_zero:
            self.green = acb_mat(half, half)
        else:
            gram = 2 * (eye(half) + compress(self.sign))
            self.green = gram.inv()
            assert norm(self.green) < 400

    def into(self, matrix, source):
        return self.inverse * matrix * source.basis

    def out(self, matrix, source, error):
        return widen(self.basis * matrix * source.inverse,
                     self.basis_norm * source.inverse_norm * error)


def comparison_bounds(blocks):
    gap = min(block.gap for block in blocks)
    residual = max(block.residual for block in blocks)
    assert residual < gap
    return gap, residual, 1 - residual / gap


def first_sign(target, source, vertex):
    return acb_mat([[
        vertex[i, j] * (s - t) / (target.values[i] - source.values[j]) if s != t else 0
        for j, t in enumerate(source.signs)] for i, s in enumerate(target.signs)])


def edge(target, source, vertex):
    forward = target.into(vertex, source)
    backward = source.into(adj(vertex), target)
    sign_forward = first_sign(target, source, forward)
    sign_backward = first_sign(source, target, backward)
    gap, residual, fraction = comparison_bounds((target, source))
    error = 2 * residual * norm(forward) / (gap**2 * fraction**2)
    return forward, backward, sign_forward, sign_backward, target.out(sign_forward, source, error)


def second_sign(block, neighbors, seagull, incoming, outgoing):
    forward_in, backward_in, s_forward_in, s_backward_in, _ = incoming
    forward_out, backward_out, s_forward_out, s_backward_out, _ = outgoing
    contact = block.into(seagull, block)
    sign_contact = first_sign(block, block, contact)
    square = s_forward_in * s_backward_in + s_backward_out * s_forward_out
    commutator = (s_forward_in * backward_in - forward_in * s_backward_in
                  + s_backward_out * forward_out - backward_out * s_forward_out)
    sign_bubble = acb_mat([[
        commutator[i, j] / (block.values[i] - block.values[j]) if s != t
        else -square[i, j] / (s + t)
        for j, t in enumerate(block.signs)] for i, s in enumerate(block.signs)])
    gap, residual, fraction = comparison_bounds((block, *neighbors))
    contact_error = 2 * residual * norm(contact) / (gap**2 * fraction**2)
    vertex_bound = norm(forward_in) * norm(backward_in) + norm(forward_out) * norm(backward_out)
    bubble_error = 3 * residual * vertex_bound / (gap**3 * fraction**3)
    return (block.out(sign_contact, block, contact_error),
            block.out(sign_bubble, block, bubble_error))


def blocks_on_orbit(constant, forward, backward, indices, singlet):
    hamiltonians = [
        constant + sum((row[n] + reverse[n]
                        for row, reverse, n in zip(forward, backward, point)),
                       acb_mat(constant.nrows(), constant.ncols()))
        for point in indices
    ]
    guesses, bases = np.linalg.eigh(np.array([midpoint_array(h) for h in hamiltonians]))
    return [Block(h, guess, basis, singlet and point == (0,)*5)
            for h, guess, basis, point in zip(hamiltonians, guesses, bases, indices)]


def source_jets(blocks, forward, backward, indices, polarization):
    edges = []
    contacts = []
    for j, point in enumerate(indices):
        following = (j + 1) % PERIOD
        next_point = indices[following]
        vertex = sum((acb(0, 1) * b * (row[n] - reverse[m])
                      for row, reverse, n, m, b in
                      zip(forward, backward, point, next_point, polarization)),
                     acb_mat(blocks[j].basis.nrows(), blocks[j].basis.ncols()))
        contact = sum((-abs(b)**2 * (row[n] + reverse[n])
                       for row, reverse, n, b in zip(forward, backward, point, polarization)),
                      acb_mat(blocks[j].basis.nrows(), blocks[j].basis.ncols()))
        edges.append(edge(blocks[following], blocks[j], vertex))
        contacts.append(contact)
    second = []
    for j, block in enumerate(blocks):
        previous, following = (j - 1) % PERIOD, (j + 1) % PERIOD
        second.append(second_sign(block, (blocks[previous], blocks[following]),
                                  contacts[j], edges[previous], edges[j]))
    return [entry[-1] for entry in edges], second


def hessian(blocks, edges, second, has_zero):
    pieces = [acb(0) for _ in range(4)]
    for j, (block, derivative, (contact, bubble)) in enumerate(zip(blocks, edges, second)):
        next_block = blocks[(j + 1) % PERIOD]
        low_vertex = 2 * compress(derivative)
        pieces[0] -= trace(block.green * (2 * compress(contact)))
        pieces[1] -= trace(block.green * (2 * compress(bubble)))
        pieces[2] += trace(block.green * adj(low_vertex) * next_block.green * low_vertex)
        if has_zero and j in (0, PERIOD-1):
            green, oriented = ((next_block.green, low_vertex) if j == 0
                               else (block.green, adj(low_vertex)))
            pieces[3] -= trace(adj(oriented) * green * green * oriented)
    assert all(z.imag.contains(0) for z in pieces)
    return [z.real for z in pieces]


def lift_test(blocks, edges, second):
    chirality = diagonal((1, 1, -1, -1))
    ident = eye(4)
    right_edge, left_edge = edges[0], edges[-1]
    schur = chirality * (second[0][0] + second[0][1])
    for j, vertex in ((1, right_edge), (PERIOD-1, adj(left_edge))):
        inverse = (ident + chirality * blocks[j].sign).inv()
        schur -= chirality * adj(vertex) * inverse * chirality * vertex
    determinant = schur.det()
    assert determinant.imag.contains(0) and determinant.real > arb("0.000001")
    return enclosure(determinant.real)


def replay(base, transport, roots, special_only):
    phases = [roots[n] for n in base["phase_indices"](base["MOMENTUM"])]
    column = base["closure"](phases)
    assert column[0].contains(-1) and column[1].contains(-1)
    one = 1 / arb(2).sqrt()

    def make_polarization(b):
        return [*(one * v for v in b), one * sum(v*c for v, c in zip(b, column))]

    polarization = make_polarization((1, 0, 0, 0))
    lift_polarization = make_polarization((1, acb(0, 1), 0, 0))
    longitudinal = make_polarization(tuple(phase - 1 for phase in phases[:4]))
    sums = {}
    special = {}
    for sector in ("singlet", "doublet"):
        constant, hops = transport(None if sector == "singlet" else 35)
        singlet = sector == "singlet"
        if singlet:
            constant, *hops = [
                acb_mat([[matrix[2*i, 2*j] for j in range(4)] for i in range(4)])
                for matrix in (constant, *hops)
            ]
        forward = [[root * hop for root in roots] for hop in hops]
        backward = [[adj(matrix) for matrix in row] for row in forward]
        pieces = [arb(0) for _ in range(4)]
        orbit_labels = ((0, 0, 0),) if special_only else product(range(PERIOD), repeat=3)
        for a, b, c in orbit_labels:
            indices = [base["phase_indices"]((a, b, j, (c - j) % PERIOD)) for j in range(PERIOD)]
            blocks = blocks_on_orbit(constant, forward, backward, indices, singlet)
            gap_bound = arb("0.065" if singlet else "0.075")
            assert all(block.gap - block.residual > gap_bound for block in blocks)
            first, second = source_jets(blocks, forward, backward, indices, polarization)
            has_zero = singlet and (a, b, c) == (0, 0, 0)
            response = hessian(blocks, first, second, has_zero)
            pieces = [x + y for x, y in zip(pieces, response)]
            if (a, b, c) == (0, 0, 0):
                if singlet:
                    first_lift, second_lift = source_jets(
                        blocks, forward, backward, indices, lift_polarization)
                    special["unit_charge_lifting_schur_determinant"] = lift_test(
                        blocks, first_lift, second_lift)
                ward_first, ward_second = source_jets(blocks, forward, backward, indices, longitudinal)
                ward = sum(hessian(blocks, ward_first, ward_second, has_zero))
                assert ward.contains(0) and abs(ward) < arb("1e-6")
                special[f"{sector}_zero_orbit_ward"] = enclosure(ward)
                special[f"{sector}_zero_orbit_hessian_unnormalized"] = enclosure(sum(response))
        sums[sector] = [piece / PERIOD**4 for piece in pieces]
    return sums, special


def main():
    if not __debug__:
        raise SystemExit("Run without -O so the interval checks are active.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--zero-orbit-only", action="store_true",
                        help="Replay just the lifting, Ward and Hessian checks on the zero orbit.")
    options = parser.parse_args()
    ctx.prec = 128
    ctx.threads = 1
    assert sha256((HERE / BASE_NAME).read_bytes()).hexdigest() == BASE_SHA256
    base = runpy.run_path(str(HERE / BASE_NAME))
    source, prior = base["load_inputs"]()
    roots = [(acb(0, 2) * arb.pi() * n / PERIOD).exp() for n in range(PERIOD)]
    sums, special = replay(base, source["transport"], roots, options.zero_orbit_only)
    result = {
        "base_commit": BASE_COMMIT,
        "base_script_sha256": BASE_SHA256,
        "interval_denominator": SCALE,
        "zero_index": 35,
        "period": PERIOD,
        "momentum_in_period_units": base["MOMENTUM"],
        "wilson_shift": "139/40",
        "special_orbit": special,
    }
    if not options.zero_orbit_only:
        table = prior["representations"]["triality_parity_charge_dimension"]
        representations = [table[name] for name in ("Q", "uc", "dc", "L", "ec")]
        weights = [sum(d*q*q // (1+weak) for _, weak, q, d in representations if weak == w)
                   for w in (0, 1)]
        assert weights == [96, 12]
        names = ("wilson_second_derivative", "sign_second_derivative",
                 "gram_bubble", "kernel_motion")
        total = [weights[0]*s + weights[1]*d for s, d in zip(sums["singlet"], sums["doublet"])]
        assert not sum(total).contains(0)
        result.update({
            "fourier_block_counts": {"4": PERIOD**4, "8": PERIOD**4},
            "wilson_gap_strict_lower": {"4": "0.065", "8": "0.075"},
            "nonzero_weyl_gram_eigenvalue_strict_lower": "1/400",
            "singlet_and_doublet_weights": weights,
            "unit_charge_e1_hessian_per_site": {
                name: {**dict(zip(names, map(enclosure, pieces))), "sum": enclosure(sum(pieces))}
                for name, pieces in sums.items()
            },
            "multiplet_e1_hessian_per_site": {
                **dict(zip(names, map(enclosure, total))), "sum": enclosure(sum(total)),
            },
        })
    print(json.dumps(result, sort_keys=True, indent=2))


if __name__ == "__main__":
    main()
