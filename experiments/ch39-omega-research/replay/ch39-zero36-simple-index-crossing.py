"""Verify the simple crossing of the second magnetic angle on the zero-36 path."""

from argparse import ArgumentParser
from collections import defaultdict
from fractions import Fraction
from hashlib import sha256
from importlib import import_module
from itertools import product
import os
from pathlib import Path
import runpy
import sys

for variable in ("BLIS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS",
                 "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[variable] = "1"
sys.dont_write_bytecode = True

import numpy as np
from flint import acb, acb_mat, arb, ctx


PARENT = Path(__file__).with_name("ch39-zero36-magnetic-height-crossings.py")
PARENT_SHA = "23f530d3fe5766255d0d5a2af69590ec4c57b7861ca10d03fcdf92526e5e2e94"
PRECISION = 192
K = 2
BRACKET = ("114.3204781910454568547174", "114.3204781910454568547175")
NARROW_INVERSE_ERROR = Fraction(1, 10**25)


def ball(x):
    return arb(x.numerator) / x.denominator


def adjoint(matrix):
    return matrix.conjugate().transpose()


def norm(vector):
    return (adjoint(vector) * vector)[0, 0].real.sqrt().upper()


def project(v, z):
    return z - v * (adjoint(v) * z)[0, 0]


def load_inputs(baseline):
    assert sha256(PARENT.read_bytes()).hexdigest() == PARENT_SHA
    parent = runpy.run_path(str(PARENT))
    for name, digest in parent["SOURCES"].items():
        assert sha256((baseline / name).read_bytes()).hexdigest() == digest, name
    sys.path.insert(0, str(baseline))
    slopes = import_module("ch39-free-reference-real-zero-candidates").arb_slopes()
    assert all(s > 0 for s in slopes)
    return parent, slopes


def height_kernel(parent, baseline, slopes):
    class CrossingKernel(parent["HeightKernel"]):
        def __init__(self):
            self.cover = runpy.run_path(str(baseline / "ch39-free-torus-magnetic-cover.py"))
            mag = self.cover["load_magnetic"]()
            addresses, sites = mag["closed"]["paths"]()
            assert len(sites) == 259 and len(addresses) == 425
            address_rows = sorted([*x, k, p, q] for (x, k), (p, q) in addresses.items())
            assert self.cover["digest"](address_rows) == self.cover["EDGE_SHA"]
            roots = mag["powers"](mag["primitive13"](), 13)
            for k in product(range(13), repeat=4):
                z = [roots[j % 13] for j in (*k, -sum(k))]
                scalar = arb(61) / 40 - sum(t.real for t in z)
                sines = [t.imag for t in z]
                total = sum(sines)
                # Multiplication also encloses the square of a ball straddling zero.
                symbol_square = scalar * scalar + sum(t * t for t in sines) - total * total / 5
                assert symbol_square > arb(1) / 100

            g5, self.hops = mag["spin_coefficients"]()
            self.green = mag["green_compression"](sites, roots, g5, self.hops)
            self.base, error = mag["inverse_certificate"](self.green)
            assert error < ball(parent["INVERSE_ERROR"])
            self.n = self.base.nrows()
            self.base_numeric = np.array(self.base.tolist(), dtype=complex)
            self.hops_numeric = [np.array(hop.tolist(), dtype=complex) for hop in self.hops]
            grid = parent["GRID"]
            re, im = parent["quantize"](self.base_numeric)
            assert np.array_equal(re, re.T) and np.array_equal(im, -im.T)
            for i, j in product(range(self.n), repeat=2):
                dyadic = acb(arb(int(re[i, j])) / grid, arb(int(im[i, j])) / grid)
                assert abs(self.base[i, j] - dyadic) < arb(2) / grid
            self.entry_error = arb(2 * self.n) / grid
            free_spectrum, _, free_error = parent["center_spectrum"](self.base_numeric, self.entry_error)
            assert np.count_nonzero(free_spectrum < 0) == 518
            assert arb(int(min(abs(free_spectrum)))) / grid - free_error > arb(1) / 10

            offset = {site: 4 * i for i, site in enumerate(sites)}
            self.links = [(offset[x], offset[mag["shift"](x, mag["STEPS"][k])], k, p, q)
                          for (x, k), (p, q) in addresses.items()]
            self.frequencies = tuple(150 * arb.pi() * slope for slope in slopes)
            first, second = defaultdict(arb), defaultdict(arb)
            for i, j, _, p, q in self.links:
                velocity = p * self.frequencies[0] + q * self.frequencies[1]
                for site in (i, j):
                    first[site] += abs(velocity)
                    second[site] += velocity * velocity
            self.first = max(x.upper() for x in first.values())
            self.second = max(x.upper() for x in second.values())
            assert self.first < 586 and self.second < 48043

    return CrossingKernel()


def fixed_projection(parent, kernel):
    left, right = parent["SUCCESS_END"], parent["FAIL_LEFT"]
    # Recover the same trial column as in the original right-hand failure cell.
    anchor = (right + parent["FAIL_RIGHT"]) / 2
    span = ball(max(abs(left - anchor), abs(right - anchor)))
    center, derivative, proposal = kernel.center(anchor, K)
    diagonal, vectors, spectral_error = parent["center_spectrum"](proposal, kernel.entry_error)
    active = int(np.argmin(abs(diagonal)))
    trial = acb_mat(vectors[:, active:active + 1].tolist())
    v = trial * (1 / (adjoint(trial) * trial)[0, 0].real.sqrt())
    center_action = center * v
    a0 = (adjoint(v) * center_action)[0, 0].real
    b0 = norm(project(v, center_action)) + ball(parent["INVERSE_ERROR"])

    diagonal_gap = arb(min(abs(int(x)) for j, x in enumerate(diagonal) if j != active))
    center_gap = diagonal_gap / parent["GRID"] - spectral_error - b0
    assert center_gap > abs(a0) + ball(parent["INVERSE_ERROR"])
    negative = int(np.count_nonzero(diagonal < 0)) - int(diagonal[active] < 0)
    positive = len(diagonal) - 1 - negative
    assert (negative, positive) == (520, 515)

    speed = K * kernel.first
    curvature = K**2 * kernel.second
    gap = center_gap - span * speed
    assert gap > 0
    velocity = derivative * v
    a1 = (adjoint(v) * velocity)[0, 0].real
    b1 = norm(project(v, velocity))

    # Approximate D(anchor)^-1 b'(anchor) and verify its equation residual.
    inactive = np.arange(len(diagonal)) != active
    basis = vectors[:, inactive]
    velocity_numeric = np.array(velocity.tolist(), dtype=complex)
    weights = diagonal[inactive, None] / parent["GRID"]
    trial_response = basis @ ((basis.conj().T @ velocity_numeric) / weights)
    response = project(v, acb_mat(trial_response.tolist()))
    response_norm = norm(response)
    inverse_error = ball(parent["INVERSE_ERROR"])
    equation_error = norm(project(v, velocity - center * response)) + inverse_error * response_norm

    # D(T)^-1 b(T) differs from (T-anchor) * response by at most tilt_error.
    tilt_error = (b0 + span * equation_error
                  + span**2 * (curvature / 2 + speed * response_norm)) / gap
    tilt = span * response_norm + tilt_error
    pairing = abs((adjoint(velocity) * response)[0, 0].real)
    cross = (span * pairing + span**2 * curvature * response_norm
             + (b1 + span * curvature) * tilt_error)
    variation = span * curvature + 2 * cross + speed * tilt**2
    slope = a1 + arb(0, variation.upper())
    assert slope > 0, (a1, gap, response_norm, pairing, variation)
    return v, gap, slope, anchor, (negative, positive)


def schur_at(kernel, v, gap, height):
    matrix, _, proposal = kernel.center(height, K)
    vn = np.array(v.tolist(), dtype=complex).ravel()
    an = np.vdot(vn, proposal @ vn).real
    bn = proposal @ vn - an * vn
    # Put eigenvalue 1 on v in the approximate compressed solve.
    completed = (proposal + (1 - an) * np.outer(vn, vn.conj())
                 - np.outer(vn, bn.conj()) - np.outer(bn, vn.conj()))
    trial = np.linalg.solve(completed, bn)
    q = v - project(v, acb_mat(trial.reshape(-1, 1).tolist()))

    # X + X R + X R², where R = I - G X and ||R|| < 10 ||G^-1 - X||.
    x = kernel.base
    r1 = q - kernel.green * (x * q)
    r2 = r1 - kernel.green * (x * r1)
    image = matrix * q + x * (r1 + r2)
    q_norm = norm(q)
    image_error = ball(NARROW_INVERSE_ERROR) * q_norm

    # F = q* S q - (P S q)* D^-1 (P S q) for any q = v - y, y in v-perp.
    energy = (adjoint(q) * image)[0, 0].real
    residual = norm(project(v, image)) + image_error
    uncertainty = q_norm * image_error + residual**2 / gap
    return energy + arb(0, uncertainty.upper())


def verify_coverage(parent, kernel):
    left, right, end = (parent[key] for key in ("SUCCESS_END", "FAIL_LEFT", "FAIL_RIGHT"))
    emit = parent["emit"]
    for k in (1, 3, 4):
        evidence = parent["certify_window"](kernel, k, left, end, parent["EXPECTED"][k - 1], end - left)
        emit("other_angle", left=str(left), right=str(end), **evidence)
    evidence = parent["certify_window"](kernel, K, right, end, 2, end - right)
    emit("suffix", left=str(right), right=str(end), **evidence)


def main():
    if not __debug__:
        raise SystemExit("Replay requires Python assertions.")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("baseline", type=Path, help="Source directory of the fixed fcb5c88f ZIP")
    parser.add_argument("neighborhood", type=Path, help="Existing pinned gauge-root certificate")
    args = parser.parse_args()
    baseline = args.baseline.resolve()
    ctx.prec, ctx.threads = PRECISION, 1
    parent, slopes = load_inputs(baseline)
    with ctx.workprec(160):
        gamma, reference = map(parent["zero_height"], (36, 35))
        assert ball(parent["START"]) < gamma < ball(parent["GAUGE_END"])
        parent["gauge_window"](baseline, args.neighborhood, gamma, reference, slopes)
        parent["extend_gauge_window"](baseline, slopes)

    kernel = height_kernel(parent, baseline, slopes)
    v, gap, slope, anchor, inertia = fixed_projection(parent, kernel)
    assert gap > arb("0.01244")
    assert 1 < slope < arb("1.30")
    emit = parent["emit"]
    emit("projection", anchor=str(anchor), complement_inertia=inertia,
         complement_gap_lower="0.01244", schur_derivative_bounds=["1", "1.30"],
         derivative_lower=slope.lower().str(18), derivative_upper=slope.upper().str(18))
    left, right = map(Fraction, BRACKET)
    assert parent["SUCCESS_END"] < left < right < parent["FAIL_LEFT"]
    assert right - left == Fraction(1, 10**22)
    assert NARROW_INVERSE_ERROR == 100 * parent["INVERSE_ERROR"]**3
    values = [schur_at(kernel, v, gap, height) for height in (left, right)]
    assert values[0] < 0 < values[1], values
    emit("crossing", bracket=BRACKET, width=str(right - left),
         schur_at_endpoints=[value.str(16) for value in values],
         inverse_error_upper=str(NARROW_INVERSE_ERROR),
         kernel_dimension=1, upward_spectral_flow=1, doubled_index=[inertia[0] + 1 - 518, inertia[0] - 518])
    verify_coverage(parent, kernel)
    emit("summary", first_singular_angle=K, first_singular_bracket=BRACKET,
         before=parent["EXPECTED"], after=[3, 2, 0, 1], gauge_strength=[0, 1],
         gauge_end=str(parent["FAIL_RIGHT"]), earlier_magnetic_coverage=PARENT.name)


if __name__ == "__main__":
    main()
