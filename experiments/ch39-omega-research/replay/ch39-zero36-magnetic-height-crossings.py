"""Certify the first magnetic loss on the zero-36 height path."""

from argparse import ArgumentParser
from collections import defaultdict
from fractions import Fraction
from hashlib import sha256
from importlib import import_module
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


SOURCES = {
    "ch39-free-reference-real-zero-candidates.py":
        "4ec4bc044d4617e66412498c8dea3b44b04304764ae1656ef3b3114891319d34",
    "ch39-free-torus-magnetic-cover.py":
        "87e1eff9afe6c818519f0bec0bd58eb7bad1029a529b3e3eefb48404a68c44b5",
    "ch39-all-strength-gauge-root-continuation.py":
        "c62f320033114cf22f5e206c8549b021f40a841f90b170919b1f9b9f4a21dfc7",
}
GAUGE_INPUT = "222381089dcd4dc2271201d90383e579e7af8c6abe0d889cb6a21e4d97c5e2cc"
GAUGE_OUTPUT = "eda4ed46849bf92b58a37bec26e17bcaa5b1e22780c47ed94ec1d51c33027fec"
GRID = 2**44
INVERSE_ERROR = Fraction(1, 10**9)
START = Fraction("114.3202209154527")
GAUGE_END = Fraction("114.3203064")
SUCCESS_END = Fraction("114.3204780")
FAIL_LEFT, FAIL_RIGHT = map(Fraction, ("114.3204784", "114.3204786"))
EXPECTED = (3, 3, 0, 1)


def ball(x):
    return arb(x.numerator)/x.denominator


def emit(kind, **fields):
    print(json.dumps({"kind": kind, **fields}, allow_nan=False, sort_keys=True), flush=True)


def positive_ticks(x):
    return int((10**15*x).lower().floor().unique_fmpz())


def zero_height(n):
    zero = acb.zeta_zero(n)
    assert zero.real == arb(1)/2
    code = int((zero.imag*2**112).floor().unique_fmpz())
    left, right = arb(code)/2**112, arb(code+1)/2**112
    assert left < zero.imag < right
    assert left.zeta_nzeros() == n-1 and right.zeta_nzeros() == n
    return zero.imag


def smooth_height(gamma):
    def argument(t):
        return acb(arb(1)/4, t/2)

    def residual(t):
        theta = argument(t).lgamma().imag - (t/2)*arb.pi().log()
        return 1 + theta/arb.pi() - arb("35.5")

    left, right = arb("114.3952650102794"), arb("114.3952650102795")
    assert residual(left) < 0 < residual(right)
    assert (argument(gamma.union(right)).digamma().real - arb.pi().log())/2 > 0
    return left.union(right)


def turns(height, slopes):
    values = tuple(height*slope for slope in slopes)
    return tuple(v-v.floor().unique_fmpz() for v in values)


def gauge_window(baseline, certificate, target, reference, slopes):
    from contextlib import redirect_stdout
    from io import StringIO

    raw = certificate.read_bytes()
    assert sha256(raw).hexdigest() == GAUGE_INPUT
    existence = json.loads(raw)
    assert existence["strength"] == [0, 1] and existence["root_count_lower"] == 1

    capture = StringIO()
    with redirect_stdout(capture):
        entry = baseline/"ch39-all-strength-gauge-root-continuation.py"
        saved_argv = sys.argv
        try:
            sys.argv = [str(entry), str(certificate)]
            runpy.run_path(str(entry), run_name="__main__")
        finally:
            sys.argv = saved_argv
    continuation = json.loads(capture.getvalue())
    assert sha256(capture.getvalue().encode()).hexdigest() == GAUGE_OUTPUT
    assert 0 < continuation["contraction_upper_e12"] < 10**12

    def check_tile(height, key, number):
        box = continuation[key]
        denominator = box["denominator"]
        assert box == existence[key] and box["zero"] == number
        for coordinate, (left, right) in zip(turns(height, slopes), box["endpoints"], strict=True):
            assert arb(left)/denominator < coordinate < arb(right)/denominator

    height = target.union(ball(GAUGE_END))
    check_tile(height, "target", 36)
    check_tile(reference, "reference", 35)
    # The 804 clock meets its upper face before the 724 clock.
    phase = turns(target, slopes)
    box = continuation["target"]
    face_heights = [target+(arb(right)/box["denominator"]-coord)/slope
                    for coord, slope, (_, right) in zip(phase, slopes, box["endpoints"], strict=True)]
    assert ball(GAUGE_END) < face_heights[1] < arb("114.3203064110") < face_heights[0]
    assert arb("114.3203064109") < face_heights[1]
    emit("gauge", end=str(GAUGE_END), first_tile_face="804 upper",
         first_tile_face_bracket=["114.3203064109", "114.3203064110"],
         box=[["-0.435", "-0.427"], ["28.51", "28.76"]], strength=[0, 1],
         contraction_upper_e12=continuation["contraction_upper_e12"],
         certificate_sha256=GAUGE_INPUT, replay_sha256=GAUGE_OUTPUT)


def target_tower(gauge, model, left, right, slopes):
    phases = model["phases"](ball((left+right)/2))
    radius = ball((right-left)/2)
    motion = {chord: 2*arb.pi()*slope*radius
              for chord, slope in zip((724, 804), slopes, strict=True)}
    levels = gauge.charged["arc"]["light_levels"]
    tower = []
    for charge in gauge.charged["charges"]:
        rows = [arb(0) for _ in model["sites"]]
        for i, j, chord, link in model["edges"]:
            if chord not in motion:
                continue
            u = (13*model["rho"]*model["theta"](chord)).sqrt()
            assert 0 < u < arb.pi()
            variation = u/u.sin()*abs(link**charge)*abs(charge)*motion[chord]
            rows[i] += variation
            rows[j] += variation
        variation = max(v.upper() for v in rows)
        energies = levels(model, phases, charge=charge, scan=(0, 16), heavy_bound=arb(20000),
                          radius_text="1e-12")
        assert len(energies) == 9
        enclosed = [v+arb(0, variation) for v in energies]
        assert all(0 < v < 13 for v in enclosed)
        tower.append([v.log()/2-arb(32).log() for v in enclosed])
    return tower


def extend_gauge_window(baseline, slopes):
    continuation = runpy.run_path(str(baseline/"ch39-all-strength-gauge-root-continuation.py"))
    load = continuation["load"]
    free = load("free-reference-chiral-gauge")
    refined = load("refined-340-gauge")
    light = load("light-yukawa-magnetic-targets")
    control = load("light-yukawa-full-magnetic-rectangles")
    model = free["same"]["load_model"]()
    gauge = refined["GaugeFlow"](free)
    clocks, _ = load("complete-height-magnetic-box-census")["shell_clocks"]()
    reference, _ = continuation["neighbor"]["tower_rectangle"](gauge, model, clocks, 35, 2**16)
    limits = [(arb("-.435"), arb("-.427")), (arb("28.51"), arb("28.76"))]
    w, length = [lo.union(hi) for lo, hi in limits]
    dot = continuation["dot"]
    left = GAUGE_END
    while left < FAIL_RIGHT:
        right = min(left+Fraction("0.00005"), FAIL_RIGHT)
        target = target_tower(gauge, model, left, right, slopes)
        image, _ = control["parameter_image"](gauge, refined, light, target, reference,
                                                None, (w,length), arb(0).union(1))
        margins = [[control["floor_ticks"](v.lower()-lo.upper()),
                    control["floor_ticks"](hi.lower()-v.upper())]
                   for (lo, hi), v in zip(limits, image, strict=True)]
        assert all(m > 0 for row in margins for m in row)
        inverse = refined["preconditioner"](gauge.enclosure(target, reference, w, length, 64))
        assert inverse is not None
        rows = [[dot(v, col) for col in zip(*gauge.rows, strict=True)] for v in inverse]
        profile = continuation["make_profile"](gauge, light, target, reference, w, length)
        jacobian = [continuation["adjoint_row"](gauge, v, w, profile)[0] for v in rows]
        error = [[int(i == j)-v for j, v in enumerate(row)] for i, row in enumerate(jacobian)]
        norm = max((abs(error[0][0])+16*abs(error[0][1])).upper(),
                   (abs(error[1][0])/16+abs(error[1][1])).upper())
        assert norm < 1
        emit("gauge_extension", left=str(left), right=str(right), inward_margins_e12=margins,
             contraction_upper_e12=int((norm*10**12).upper().ceil().unique_fmpz()))
        left = right


def quantize(matrix):
    assert np.isfinite(matrix).all() and np.max(abs(matrix)) < 256
    return tuple(np.rint(part*GRID).astype(np.int64) for part in (matrix.real, matrix.imag))


def integer_matrix(values):
    return fmpz_mat(*values.shape, values.ravel().tolist())


def max_abs(matrix):
    return max(abs(int(value)) for value in matrix.entries())


def center_spectrum(matrix, entry_error):
    """Exact dyadic factors and Arb bounds for the ordered center spectrum."""
    values, vectors = np.linalg.eigh(matrix)
    mr, mi = quantize(matrix)
    vr, vi = quantize(vectors)
    assert np.isfinite(values).all() and np.max(abs(values)) < 256
    eigen_codes = np.rint(values*GRID).astype(np.int64)
    n = len(values)
    a, b, x, y = map(integer_matrix, (mr, mi, vr, vi))
    diagonal = fmpz_mat(n,n)
    for i, code in enumerate(eigen_codes):
        diagonal[i,i] = int(code)

    # Gram and equation residual are exact integer dot products.
    xt, yt = x.transpose(), y.transpose()
    cross = xt*y
    gram = xt*x+yt*y
    for i in range(n):
        gram[i, i] -= GRID**2
    gram_bound = arb(n*(max_abs(gram)+max_abs(cross-cross.transpose())))/GRID**2

    ax, by = a*x, b*y
    residual_real = ax-by-x*diagonal
    residual_imag = (a+b)*(x+y)-ax-by-y*diagonal
    residual = arb(n*(max_abs(residual_real)+max_abs(residual_imag)))/GRID**2
    norm_d = arb(int(max(abs(eigen_codes))))/GRID
    assert gram_bound < arb("1e-5")
    norm_m = (norm_d*(1+gram_bound).sqrt()+residual)/(1-gram_bound).sqrt()
    # Convert the Gram estimate into a unitary polar factor. This is a
    # Hermitian congruence, with a residual uniform in every spectral shift.
    error = residual + gram_bound*(norm_m+norm_d) + entry_error + ball(INVERSE_ERROR)
    return eigen_codes, vectors, error.upper()


def vector_norm(v):
    return sum((abs(z)**2 for z in v.entries()), arb(0)).sqrt().upper()


class HeightKernel:
    def __init__(self, baseline, slopes):
        self.cover = runpy.run_path(str(baseline/"ch39-free-torus-magnetic-cover.py"))
        self.base, self.hops, self.links, _ = self.cover["prepare"](self.cover["load_magnetic"]())
        self.frequencies = tuple(150*arb.pi()*slope for slope in slopes)
        self.base_numeric = np.array(self.base.tolist(), dtype=complex)
        self.hops_numeric = [np.array(h.tolist(), dtype=complex) for h in self.hops]
        self.n = self.base.nrows()
        re, im = quantize(self.base_numeric)
        assert np.array_equal(re, re.T) and np.array_equal(im, -im.T)
        for i, j in product(range(self.n), repeat=2):
            assert abs(self.base[i, j]-acb(arb(int(re[i,j]))/GRID, arb(int(im[i,j]))/GRID)) < arb(2)/GRID
        self.entry_error = arb(2*self.n)/GRID

        # Both endpoint rows count a link, in block operator norm.
        first, second = defaultdict(arb), defaultdict(arb)
        for i, j, _, p, q in self.links:
            velocity = p*self.frequencies[0]+q*self.frequencies[1]
            for site in (i, j):
                first[site] += abs(velocity)
                second[site] += velocity**2
        self.first = max(x.upper() for x in first.values())
        self.second = max(x.upper() for x in second.values())
        assert self.first < 586 and self.second < 48043

    def center(self, height, k):
        matrix, derivative = self.base*1, acb_mat(self.n, self.n)
        numeric = self.base_numeric.copy()
        touched = set()
        blocks = {}
        for i, j, edge, p, q in self.links:
            key = edge, p, q
            if key not in blocks:
                frequency = k*(p*self.frequencies[0]+q*self.frequencies[1])
                phase = acb(0, frequency*ball(height)).exp()
                blocks[key] = (self.hops[edge]*(phase-1),
                               self.hops[edge]*phase*acb(0, frequency),
                               self.hops_numeric[edge]*complex(phase-1))
            hop, speed, proposal = blocks[key]
            numeric[i:i+4, j:j+4] += proposal
            numeric[j:j+4, i:i+4] += proposal.conj().T
            for u, v in product(range(4), repeat=2):
                matrix[i+u, j+v] += hop[u,v]
                matrix[j+v, i+u] += hop[u,v].conjugate()
                derivative[i+u, j+v] += speed[u,v]
                derivative[j+v, i+u] += speed[u,v].conjugate()
                touched.update(((i+u,j+v), (j+v,i+u)))
        re, im = quantize(numeric)
        assert np.array_equal(re, re.T) and np.array_equal(im, -im.T)
        for i, j in touched:
            assert abs(matrix[i, j]-acb(arb(int(re[i,j]))/GRID, arb(int(im[i,j]))/GRID)) < arb(2)/GRID
        return matrix, derivative, numeric

    def certify(self, k, left, right):
        center = (left+right)/2
        radius = ball((right-left)/2)
        matrix, derivative, proposal = self.center(center, k)
        values, vectors, error = center_spectrum(proposal, self.entry_error)
        active = int(np.argmin(abs(values)))
        lowest = arb(int(abs(values[active])))/GRID
        linear = radius*k*self.first
        center_negative = int(np.count_nonzero(values < 0))
        if lowest > error+linear:
            return center_negative-518, lowest-error-linear, "operator variation"

        column = acb_mat(vectors[:, active:active+1].tolist())
        adjoint = column.conjugate().transpose()
        norm2 = (adjoint*column)[0,0].real
        action = matrix*column
        value = (adjoint*action)[0,0].real/norm2
        residual = vector_norm(action-column*value)/norm2.sqrt()+ball(INVERSE_ERROR)
        other = min(abs(int(v)) for j, v in enumerate(values) if j != active)
        high_gap = arb(other)/GRID-error-residual-linear
        # At the center, deleting the off-diagonal block changes the operator
        # by at most residual. Its scalar entry must be the lone central mode.
        if not high_gap > abs(value)+ball(INVERSE_ERROR):
            return None
        velocity = derivative*column
        slope = (adjoint*velocity)[0,0].real/norm2
        remainder = radius**2*k**2*self.second/2
        cross = residual+radius*vector_norm(velocity-column*slope)/norm2.sqrt()+remainder
        uncertainty = ball(INVERSE_ERROR)+radius*abs(slope)+remainder+cross**2/high_gap
        margin = abs(value)-uncertainty
        if not margin > 0:
            return None
        high_negative = center_negative-int(values[active] < 0)
        # The full Schur gap follows by the triangular factors in block LDL*.
        gap = min(margin.lower(), high_gap.lower())/(1+cross/high_gap)**2
        return high_negative+int(value < 0)-518, gap, "one-dimensional Schur complement"

    def signed_point(self, k, height, want, gap):
        matrix, _, _ = self.center(height, k)
        counts = self.cover["fixed_inertia"](matrix, ball(gap)+ball(INVERSE_ERROR))
        assert counts == [518+want, 518-want]


def certify_window(kernel, k, left, right, want, step):
    pending = []
    while right-left > step:
        pending.append((right-step, right))
        right -= step
    pending.append((left,right))
    minimum, count, split, projected = None, 0, 0, 0
    while pending:
        a, b = pending.pop()
        result = kernel.certify(k, a, b)
        if result is None:
            assert b-a > Fraction(1, 10**10), (k, a, b)
            m = (a+b)/2
            pending.extend(((m,b),(a,m)))
            split += 1
            continue
        index, gap, method = result
        assert index == want, (k, a, b, index, want)
        ticks = positive_ticks(gap)
        assert ticks > 0
        minimum = ticks if minimum is None else min(minimum, ticks)
        count += 1
        projected += int(method == "one-dimensional Schur complement")
    return {"k": k, "index": want, "cells": count, "bisections": split,
            "projected_cells": projected, "schur_gap_e15_lower": minimum}


def main():
    if not __debug__:
        raise SystemExit("Replay requires Python assertions.")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("baseline", type=Path, help="Source directory of the fixed fcb5c88f ZIP")
    parser.add_argument("neighborhood", type=Path, help="Existing pinned gauge-root certificate")
    args = parser.parse_args()
    baseline = args.baseline.resolve()
    for name, expected in SOURCES.items():
        assert sha256((baseline/name).read_bytes()).hexdigest() == expected, name
    sys.path.insert(0, str(baseline))
    ctx.prec, ctx.threads = 160, 1
    clock = import_module("ch39-free-reference-real-zero-candidates")
    slopes = clock.arb_slopes()
    assert all(s > 0 for s in slopes)
    gamma, reference = map(zero_height, (36, 35))
    smooth = smooth_height(gamma)
    assert ball(START) < gamma < ball(GAUGE_END) < ball(SUCCESS_END) < ball(FAIL_LEFT)
    assert ball(FAIL_LEFT) < ball(FAIL_RIGHT) < smooth
    gauge_window(baseline, args.neighborhood, gamma, reference, slopes)
    extend_gauge_window(baseline, slopes)
    emit("path", actual=gamma.str(30), smooth=smooth.str(18),
         winding=75, reference=35, slope=[s.str(23) for s in slopes])
    with ctx.workprec(128):
        kernel = HeightKernel(baseline, slopes)
        emit("bounds", first=586, second=48043, inverse_error=str(INVERSE_ERROR))
        for k, want, step in zip(range(1,5), EXPECTED, ("0.00003", "0.00001", "1", "0.00001"), strict=True):
            end = SUCCESS_END if k == 2 else FAIL_RIGHT
            evidence = certify_window(kernel, k, START, end, want, Fraction(step))
            emit("prefix", left=str(START), right=str(end), **evidence)
        failure = certify_window(kernel, 2, FAIL_LEFT, FAIL_RIGHT, 2, FAIL_RIGHT-FAIL_LEFT)
        kernel.signed_point(2, SUCCESS_END, 3, Fraction("0.0000001"))
        kernel.signed_point(2, FAIL_LEFT, 2, Fraction("0.0000001"))
        emit("failure", left=str(FAIL_LEFT), right=str(FAIL_RIGHT), **failure)
    emit("summary", gauge_end=str(FAIL_RIGHT), joint_success_end=str(SUCCESS_END),
         first_singular_open=[str(SUCCESS_END), str(FAIL_LEFT)], first_loss_k=2,
         success_indices=EXPECTED, failure_indices=[3,2,0,1])


if __name__ == "__main__":
    main()
