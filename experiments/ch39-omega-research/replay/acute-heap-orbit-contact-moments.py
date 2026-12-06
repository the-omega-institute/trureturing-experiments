"""Two unsigned contact moments with exact or noisy round orbit laws."""

from collections import defaultdict
from fractions import Fraction
from pathlib import Path
from runpy import run_path

import numpy as np
from flint import fmpz_mat

source = run_path(str(Path(__file__).with_name("acute-heap-orbit-recovery.py")))
probe = source["probe"]
axes = ((0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1))
signed_bounds = [Fraction(1)] * len(axes)
unsigned_bound = Fraction(1)


def gain_squared(first, second):
    frobenius_squared = sum(x * x for x in first + second)
    if len(first) == 1:
        return frobenius_squared / 6
    determinant = first[0] * second[1] - first[1] * second[0]
    return determinant**2 / (6 * frobenius_squared)


def certify_combined_gain(groups, numerators):
    """Verify lower gains of 1/230 and 1/63 at weights 1 and 16."""
    width = len(numerators)
    incidence = np.zeros((len(groups), width), dtype=np.int64)
    for row, indices in enumerate(groups):
        incidence[row, list(indices)] = 1
    incidence_gram = fmpz_mat((incidence.T @ incidence).tolist())
    denominator = 310**4
    moments = fmpz_mat([[b**2 * 310**2 for b in numerators],
                        [b**4 for b in numerators]])
    moment_gram = moments.transpose() * moments
    scale = 2**40
    for weight, reciprocal in ((1, 230), (16, 63)):
        gram = (weight * denominator)**2 * incidence_gram + moment_gram
        # A floating factor is a proposal. The residual check is exact.
        proposed = np.array(gram.tolist(), dtype=float) / denominator**2
        shift = 1 / reciprocal**2 + 2**-22
        factor = np.linalg.cholesky(proposed - shift * np.eye(width))
        integer_factor = fmpz_mat(np.rint(scale * factor).astype(np.int64).tolist())
        norm_scale = scale**2 * denominator**2
        # Subtract a dyadic shift at least 2^-22 above the target, then
        # verify an exact residual norm smaller than 2^-23.
        shift_times_scale = (scale**2 + reciprocal**2 - 1) // reciprocal**2
        shift_times_scale += scale**2 // 2**22
        residual = scale**2 * gram - denominator**2 * (integer_factor * integer_factor.transpose())
        for i in range(width):
            residual[i, i] -= denominator**2 * shift_times_scale
        assert max(sum(abs(residual[i, j]) for j in range(width))
                   for i in range(width)) * 2**23 < norm_scale


for terminal in source["gates"]:
    end = source["apply"](terminal, probe)
    edges = source["acute_edges"](terminal)
    labels = defaultdict(set)
    states = []
    for index, (u, v, clock) in enumerate(edges):
        u, v = source["apply"](u, probe), source["apply"](v, probe)
        states.append((u, v))
        orbit_key = (clock, source["dot"](probe, v), source["dot"](u, end),
                     source["det"]((probe, u, v, end)))
        for key in (("first", u), ("second", v), ("orbit", orbit_key)):
            labels[key].add(index)
    unsigned_numerators = [source["dot"](source["mul"](u, axes[0]), v) for u, v in states]
    certify_combined_gain(labels.values(), unsigned_numerators)
    active = set(range(len(edges)))
    while True:
        forced = set().union(*(row & active for row in labels.values()
                               if len(row & active) == 1))
        if not forced:
            break
        active -= forced
    if not active:
        continue

    indices = sorted(active)
    rows = [[int(j in row) for j in indices] for row in labels.values() if row & active]
    basis = source["primitive_kernel_basis"](rows, len(indices))
    if not basis:
        continue
    assert len(basis) <= 2
    assert all(sum(value**2 for value in column.values()) == 6 for column in basis)
    if len(basis) == 2:
        assert not set(basis[0]).intersection(basis[1])

    for axis_id, axis in enumerate(axes):
        values = [Fraction(source["dot"](source["mul"](states[j][0], axis),
                                         states[j][1]), 310) for j in indices]

        def moment(power):
            return [sum(value * values[j]**power for j, value in column.items())
                    for column in basis]

        first, second = moment(1), moment(2)
        signed_bounds[axis_id] = min(signed_bounds[axis_id], gain_squared(first, second))
        if axis_id == 0:
            unsigned_bound = min(unsigned_bound, gain_squared(second, moment(4)))

assert min(signed_bounds) > Fraction(1, 50)**2
assert signed_bounds[2] > Fraction(1, 9)**2
assert unsigned_bound > Fraction(1, 60)**2
print("Two signed moments have uniform gain > 1/50 on all three axes and > 1/9 on k.")
print("The second and fourth moments of the unsigned i contact have gain > 1/60.")
print("Certified squared bounds:", signed_bounds, unsigned_bound)
print("All 64 combined categorical and unsigned moment maps have gains > 1/230 and > 1/63 at weights 1 and 16.")
