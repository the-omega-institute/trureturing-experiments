"""Certify the native zero-36 unit-charge Wilson index on the closed mass band."""

from argparse import ArgumentParser
from fractions import Fraction
from hashlib import sha256
from itertools import product
import os
from pathlib import Path
import runpy
import sys
from tempfile import TemporaryDirectory

for variable in ("BLIS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS",
                 "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[variable] = "1"
sys.dont_write_bytecode = True

import numpy as np
from flint import acb, acb_mat, arb, ctx


ROOT = Path(__file__).resolve().parent
REFERENCE = "ch39-single-species-zero36-index.py"
REFERENCE_SHA256 = "a0602df26b5d6990e6fa53cf6ad4d4b51a1887c45fe607fea0e307f1ef0a48c6"
PERIOD = 13
MASS_CUTS = tuple(Fraction(k, 4) for k in range(1, 14)) + (
    Fraction(27, 8), Fraction(7, 2),
)
MASS_MARGIN = Fraction(1, 100_000)
COMPONENT_ERROR = arb(2)**-45
UNIT_ROUNDOFF = arb(2)**-53


def rational_ball(value):
    return arb(value.numerator) / value.denominator


def fourier_data(roots):
    momenta = range(PERIOD)
    frequencies = []
    for k in product(momenta, repeat=4):
        phases = [roots[j % PERIOD] for j in (*k, -sum(k))]
        wilson = 5 - sum(phase.real for phase in phases)
        sines = tuple(phase.imag for phase in phases)
        kinetic = sum(s * s for s in sines) - sum(sines)**2 / 5
        frequencies.append((wilson, sines, kinetic))
    transform = acb_mat([[roots[i * j % PERIOD] / PERIOD for j in momenta]
                         for i in momenta])
    return frequencies, transform


def shifted_coefficients(mass, shift, frequencies, transform):
    diagonal, energy = map(rational_ball, (mass, shift))
    coeffs, squares = [], []
    for wilson, sines, kinetic in frequencies:
        scalar = wilson - diagonal
        square = scalar * scalar + kinetic
        denominator = square - energy * energy
        assert denominator > 0, (mass, shift, len(squares), denominator)
        squares.append(square.lower())
        coeffs.extend(value / denominator for value in (scalar, *sines, energy))
    # The first six coefficients are common to the two shifts. Only the last
    # multiplier of the spin identity changes sign at -shift.
    count = 7
    for _ in range(4):
        data = transform * acb_mat(PERIOD, PERIOD**3 * count, coeffs)
        coeffs = [data[a, count * ((b * PERIOD + c) * PERIOD + d) + f]
                  for b, c, d, a in product(range(PERIOD), repeat=4)
                  for f in range(count)]
    return coeffs, min(squares).sqrt() - energy


def rounded_entry(value):
    point = complex(value)
    assert abs(value.real - arb(point.real)) < COMPONENT_ERROR, value
    assert abs(value.imag - arb(point.imag)) < COMPONENT_ERROR, value
    return point


def hermitian_upper(matrix):
    upper = np.triu(matrix, 1)
    return upper + upper.conj().T + np.diag(matrix.diagonal().real)


def compressed_greens(coeffs, spin, displacement_ids, displacements):
    blocks = np.empty((2, len(displacements), 4, 4), dtype=np.complex128)
    for i, (a, b, c, d) in enumerate(displacements):
        index = 7 * (((a * PERIOD + b) * PERIOD + c) * PERIOD + d)
        block = sum((basis * coeffs[index + f] for f, basis in enumerate(spin)),
                    acb_mat(4, 4))
        scalar = coeffs[index + 6]
        for s, t in product(range(4), repeat=2):
            value = block[s, t]
            if s == t:
                blocks[0, i, s, t] = rounded_entry(value - scalar)
                blocks[1, i, s, t] = rounded_entry(value + scalar)
            else:
                blocks[:, i, s, t] = rounded_entry(value)
    size = 4 * len(displacement_ids)
    for sign_blocks in blocks:
        matrix = sign_blocks[displacement_ids].transpose(0, 2, 1, 3)
        yield hermitian_upper(matrix.reshape(size, size))


def magnetic_defect(reference, size, hops, links, target):
    ball = reference["magnetic_schur"](acb_mat(size, size), hops, links, target)
    point = np.zeros((size, size), dtype=np.complex128)
    for i, j, *_ in links:
        for a, b in product(range(4), repeat=2):
            row, col = sorted((i + a, j + b))
            point[row, col] = rounded_entry(ball[row, col])
    return hermitian_upper(point)


def max_component(matrix):
    bound = float(max(np.max(np.abs(matrix.real)), np.max(np.abs(matrix.imag))))
    assert np.isfinite(matrix).all() and bound < 2**20
    return arb(bound)


def single_round(magnitude):
    # This also covers underflow, even with an absolute error of 2^-1022.
    return 2 * UNIT_ROUNDOFF * (1 + magnitude)


def checked_product(left, right):
    """Return a binary64 product and an Arb bound per real/imaginary component."""
    left_max, right_max = map(max_component, (left, right))
    terms = left.shape[1]
    assert terms == right.shape[0] and terms <= 2048
    real_left, imag_left = (np.ascontiguousarray(part) for part in (left.real, left.imag))
    real_right, imag_right = (np.ascontiguousarray(part) for part in (right.real, right.imag))
    result = np.empty((left.shape[0], right.shape[1]), dtype=np.complex128)
    result.real = real_left @ real_right - imag_left @ imag_right
    result.imag = real_left @ imag_right + imag_left @ real_right
    # A product term sees at most terms+2 roundings, including the final add.
    t = (terms + 2) * UNIT_ROUNDOFF
    component_error = t / (1 - t) * (2 * terms * left_max * right_max) + arb(2)**-980
    return result, component_error


def residual_norm(left, right, component_error):
    assert left.shape == right.shape and left.shape[0] == left.shape[1]
    rounding = single_round(max_component(left) + max_component(right))
    return 2 * left.shape[0] * (max_component(left - right) + component_error + rounding)


def checked_spectrum(point, matrix_error, identity):
    """Bound the true Hermitian spectrum using a verified approximate basis."""
    dimension = len(point)
    values, basis = np.linalg.eigh(point)
    basis_star = basis.conj().T
    metric, error = checked_product(basis_star, basis)
    orthogonality = residual_norm(metric, identity, error)
    assert orthogonality < 1

    product_point, error = checked_product(point, basis)
    value_max = max_component(values)
    scaled = basis * values
    multiply_error = single_round(max_component(basis) * value_max)
    residual = residual_norm(product_point, scaled, error + multiply_error)
    # ||basis||_2 < 2 by the metric check.
    residual += 2 * matrix_error
    congruence_error = 2 * residual + orthogonality * value_max
    gap = (arb(float(np.min(np.abs(values)))) - congruence_error) / (1 + orthogonality)
    assert gap > 0, gap
    counts = [int(np.count_nonzero(values < 0)), int(np.count_nonzero(values > 0))]
    assert sum(counts) == dimension
    return counts, gap


def certify_shift(green, defect, identity):
    size = len(green)
    green_error = 2 * size * COMPONENT_ERROR
    free_counts, green_gap = checked_spectrum(green, green_error, identity)
    # Inversion preserves signs. Check the independent trial inverse used to
    # form the magnetic Schur block against the true Green matrix.
    inverse = hermitian_upper(np.linalg.inv(green))
    product_point, error = checked_product(green, inverse)
    residual = residual_norm(product_point, identity, error)
    residual += green_error * (2 * size * max_component(inverse))
    assert residual < 1
    inverse_error = residual / green_gap

    schur = inverse + defect
    add_error = single_round(max_component(inverse) + max_component(defect))
    schur_error = inverse_error + 2 * size * (COMPONENT_ERROR + add_error)
    magnetic_counts, schur_gap = checked_spectrum(schur, schur_error, identity)
    assert free_counts == magnetic_counts == [size // 2] * 2
    assert schur_gap > arb(7) / 100, schur_gap
    return free_counts, magnetic_counts, green_gap, schur_gap, inverse_error


def main():
    if not __debug__:
        raise SystemExit("Replay requires Python assertions.")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--scratch", required=True, type=Path,
                        help="existing project cache directory for transient gauge replay input")
    args = parser.parse_args()
    assert np.finfo(np.float64).nmant == 52 and np.finfo(np.float64).eps == 2**-52
    assert (ROOT / REFERENCE).is_file()
    assert sha256((ROOT / REFERENCE).read_bytes()).hexdigest() == REFERENCE_SHA256
    reference = runpy.run_path(str(ROOT / REFERENCE))
    for name, expected in reference["SOURCES"].items():
        assert sha256((ROOT / name).read_bytes()).hexdigest() == expected, name
    emit, lower_ticks, upper_ticks = (reference[name] for name in
                                      ("emit", "lower_ticks", "upper_ticks"))

    ctx.prec, ctx.threads = 256, 1
    phase_replay = runpy.run_path(str(ROOT / "ch39-zero36-first-certified-box-winding.py"))
    base, a, b = [(1 - arb(d) / 1734).acos() for d in (244, 724, 804)]
    slopes = [(value - base) / (2 * arb.pi()) for value in (a, b)]
    target, target_record = phase_replay["counted_phase"](36, slopes)
    reference_turns, reference_record = phase_replay["counted_phase"](35, slopes)
    emit({"kind": "inputs", "h": 1, "charge": 1, "book_mass": "139/40",
          "target": target_record, "reference": reference_record,
          "guard_denominator": phase_replay["GUARD_SCALE"],
          "sources_sha256": {REFERENCE: REFERENCE_SHA256, **reference["SOURCES"]}})
    gauge_replay = runpy.run_path(str(ROOT / "ch39-winding75-actual-density.py"))
    with TemporaryDirectory(prefix="ch39-zero36-mass-band-", dir=args.scratch) as directory:
        gauge_replay["gauge_bounds"](ROOT, Path(directory), target, reference_turns)

    ctx.prec = 128
    cover = runpy.run_path(str(ROOT / "ch39-free-torus-magnetic-cover.py"))
    magnetic = cover["load_magnetic"]()
    addresses, sites = magnetic["closed"]["paths"]()
    edge_digest = cover["digest"](sorted([*x, j, p, q] for (x, j), (p, q) in addresses.items()))
    assert magnetic["N"] == PERIOD and edge_digest == cover["EDGE_SHA"]
    assert (len(addresses), len(sites)) == (425, 259)
    size = 4 * len(sites)
    offset = {site: 4 * i for i, site in enumerate(sites)}
    links = [(offset[x], offset[magnetic["shift"](x, magnetic["STEPS"][j])], j, p, q)
             for (x, j), (p, q) in addresses.items()]
    emit({"kind": "geometry", "period": PERIOD, "closed_fifth_link": True,
          "color": "identity", "edge_sha256": edge_digest, "edges": len(links),
          "sites": len(sites), "schur_dimension": size, "full_dimension": 4 * PERIOD**4})

    points = np.asarray(sites, dtype=np.int64)
    displacements, displacement_ids = np.unique(
        ((points[:, None, :] - points[None, :, :]) % PERIOD).reshape(-1, 4),
        axis=0, return_inverse=True,
    )
    displacement_ids = displacement_ids.reshape(len(sites), len(sites))
    g5, hops = magnetic["spin_coefficients"]()
    spin = [g5] + [(hop - hop.conjugate().transpose()) * acb(0, 1) for hop in hops]
    roots = magnetic["powers"](magnetic["primitive13"](), PERIOD)
    frequencies, transform = fourier_data(roots)
    defect = magnetic_defect(reference, size, hops, links, target)
    identity = np.eye(size, dtype=np.complex128)

    assert len(MASS_CUTS) == 15 and MASS_CUTS[0] < Fraction(139, 40) < MASS_CUTS[-1]
    min_schur_ticks = None
    half = 2 * PERIOD**4
    for low, high in zip(MASS_CUTS[:-1], MASS_CUTS[1:], strict=True):
        mass = (low + high) / 2
        assert high > low
        shift = (high - low) / 2 + MASS_MARGIN
        coeffs, free_margin = shifted_coefficients(mass, shift, frequencies, transform)
        free_margin_ticks = lower_ticks(free_margin)
        assert free_margin_ticks > 0
        shifts = []
        for energy, green in zip((-shift, shift),
                                 compressed_greens(coeffs, spin, displacement_ids, displacements),
                                 strict=True):
            free, magnetic_counts, green_gap, schur_gap, inverse_error = certify_shift(
                green, defect, identity,
            )
            ticks = lower_ticks(schur_gap)
            assert ticks >= 70_000_000_000
            min_schur_ticks = ticks if min_schur_ticks is None else min(min_schur_ticks, ticks)
            shifts.append({"z": str(energy), "free_schur_inertia_neg_pos": free,
                           "magnetic_schur_inertia_neg_pos": magnetic_counts,
                           "green_gap_lower_e12": lower_ticks(green_gap),
                           "magnetic_schur_gap_lower_e12": ticks,
                           "inverse_error_upper_e12": upper_ticks(inverse_error, 10**12),
                           "full_shifted_inertia_neg_zero_pos": [half, 0, half]})
        emit({"kind": "interval", "mass": [str(low), str(high)], "center": str(mass),
              "free_gap_minus_shift_lower_e12": free_margin_ticks,
              "fourier_fibers": len(frequencies), "shifts": shifts,
              "full_inertia_neg_zero_pos": [half, 0, half], "index": 0,
              "full_wilson_gap_strict_lower": str(MASS_MARGIN)})
    emit({"kind": "summary", "mass": [str(MASS_CUTS[0]), str(MASS_CUTS[-1])],
          "closed_intervals": len(MASS_CUTS) - 1, "energy_shifts": 2 * (len(MASS_CUTS) - 1),
          "h": 1, "charge": 1, "index": 0, "full_inertia_neg_zero_pos": [half, 0, half],
          "full_wilson_gap_strict_lower": str(MASS_MARGIN),
          "min_magnetic_schur_gap_lower_e12": min_schur_ticks})


if __name__ == "__main__":
    main()
