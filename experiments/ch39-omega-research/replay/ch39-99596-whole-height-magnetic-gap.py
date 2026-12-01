"""Certify the unit-charge Wilson gap on the full smooth-to-99596 height segment."""

from argparse import ArgumentParser
from collections import defaultdict
from hashlib import sha256
from itertools import product
import json
import os
from pathlib import Path
from runpy import run_path
import sys

for variable in ("BLIS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS",
                 "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[variable] = "1"
sys.dont_write_bytecode = True

from flint import acb, acb_mat, arb, ctx
import numpy as np


SOURCES = {
    "raw-mirror-zero-height-entry": "59eb2131242c3a4cb538f6a9f02787c299fa53147398b618935cf04dfd0209ee",
    "squared-tower-five-representations": "f861ae447806dc8eb022a3c9002137934c32524bd8a970a9f0c256468356f397",
    "four-high-magnetic-targets": "68184ea614fd173af112efbad3708a9ef9f1fb313cce4840e697d59b2b044045",
    "free-torus-magnetic-cover": "87e1eff9afe6c818519f0bec0bd58eb7bad1029a529b3e3eefb48404a68c44b5",
    "zero36-magnetic-height-crossings": "23f530d3fe5766255d0d5a2af69590ec4c57b7861ca10d03fcdf92526e5e2e94",
}
TICKS = 4096
LOW_MODES = 4
GAP_LOWER_E9 = 628_000
GAP_UPPER_E9 = 628_400
INVERSE_ERROR_DENOMINATOR = 10**9


def load(root, name):
    path = root / f"ch39-{name}.py"
    assert sha256(path.read_bytes()).hexdigest() == SOURCES[name], path
    return run_path(str(path))


def emit(stage, **data):
    print(json.dumps({"stage": stage, **data}, sort_keys=True, separators=(",", ":"),
                     allow_nan=False), flush=True)


def height_path(root):
    entry = load(root, "raw-mirror-zero-height-entry")
    number, chords = entry["NUMBER"], entry["CHORDS"]
    assert (number, chords) == (99596, (724, 804))
    representations = load(root, "squared-tower-five-representations")
    hardy_z = load(root, "four-high-magnetic-targets")["hardy_z"]
    actual, guard = representations["height_certificate"](number, hardy_z)
    assert guard["cut_ticks"] == [1252427438599, 1252427438600]
    assert guard["counts"] == [99595, 99596] and guard["hardy_z_signs"] == [1, -1]

    # Recheck the published smooth-height enclosure with its defining equation.
    smooth_ticks = (74650401834535161, 74650401834535162)
    left, right = (arb(t)/10**12 for t in smooth_ticks)
    pi = arb.pi()
    log_pi = pi.log()

    def residual(height):
        return (acb(arb(1)/4, height/2).lgamma().imag
                -height*log_pi/2-(number-arb(3)/2)*pi)

    assert residual(left) < 0 < residual(right)
    assert (acb(arb(1)/4, left.union(right)/2).digamma().real-log_pi)/2 > 0
    for _ in range(32):
        middle = ((left+right)/2).mid()
        value = residual(middle)
        if value < 0:
            left = middle
        else:
            assert value > 0
            right = middle
    smooth = left.union(right)
    assert smooth < actual
    base_angle = (1-arb(244)/1734).acos()
    omega = [(1-arb(chord)/1734).acos()-base_angle for chord in chords]
    emit("path", index=number, chords=chords, smooth_bracket_e12=smooth_ticks,
         zero_guard_ticks_over_2p24=guard["cut_ticks"],
         zero_guard_counts=guard["counts"], zero_guard_signs=guard["hardy_z_signs"])
    return smooth, actual-smooth, omega


def row_norm(matrix):
    return max(sum(abs(matrix[i, j]) for j in range(matrix.ncols())).upper()
               for i in range(matrix.nrows()))


def column_norm(matrix):
    return row_norm(matrix.conjugate().transpose()*matrix).sqrt().upper()


def dyadic(real, imag, scale):
    return acb(arb(int(real))/scale, arb(int(imag))/scale)


def positive_definite(matrix):
    # Interval LDL* on the small signed compression.
    for k in range(matrix.nrows()):
        pivot = matrix[k, k].real
        if not pivot > 0:
            return False
        for i in range(k+1, matrix.nrows()):
            for j in range(k+1, matrix.ncols()):
                matrix[i, j] -= matrix[i, k]*matrix[k, j]/pivot
    return True


class Kernel:
    def __init__(self, root, path):
        cover = load(root, "free-torus-magnetic-cover")
        self.base, hops, links, _ = cover["prepare"](cover["load_magnetic"]())
        self.center_tools = load(root, "zero36-magnetic-height-crossings")
        self.grid = self.center_tools["GRID"]
        self.inverse_error = arb(1)/INVERSE_ERROR_DENOMINATOR
        self.size = self.base.nrows()
        self.float_base = np.array(self.base.tolist(), dtype=complex)
        assert self.size == 1036
        real, imag = self.center_tools["quantize"](self.float_base)
        assert np.array_equal(real, real.T) and np.array_equal(imag, -imag.T)
        for i, j in product(range(self.size), repeat=2):
            assert abs(self.base[i, j]-dyadic(real[i, j], imag[i, j], self.grid)) < arb(2)/self.grid
        self.entry_error = arb(2*self.size)/self.grid

        smooth, drift, (omega_a, omega_b) = path
        self.links = links
        self.hops = hops
        self.affine = {}
        first, second = defaultdict(arb), defaultdict(arb)
        for i, j, direction, p, q in links:
            key = direction, p, q
            if key not in self.affine:
                frequency = p*omega_a+q*omega_b
                self.affine[key] = frequency*smooth, frequency*drift
            _, velocity = self.affine[key]
            # Each hopping coefficient has norm at most one. Count both incident rows.
            for site in (i, j):
                first[site] += abs(velocity)
                second[site] += velocity**2
        self.speed = max(v.upper() for v in first.values())
        self.curvature = max(v.upper() for v in second.values())
        emit("block", free_schur_inertia=[518, 518], schur_dimension=self.size,
             links=len(links), inverse_error_upper="1e-9",
             speed_upper_e9=int((self.speed*10**9).upper().ceil().unique_fmpz()),
             curvature_upper_e9=int((self.curvature*10**9).upper().ceil().unique_fmpz()))

    def center(self, parameter, with_derivative=False):
        matrix = self.base*1
        derivative = acb_mat(self.size, self.size) if with_derivative else None
        numeric = self.float_base.copy()
        blocks, touched = {}, set()
        for i, j, direction, p, q in self.links:
            key = direction, p, q
            if key not in blocks:
                intercept, velocity = self.affine[key]
                phase = acb(0, intercept+parameter*velocity).exp()
                hop = self.hops[direction]*(phase-1)
                slope = self.hops[direction]*phase*acb(0, velocity) if with_derivative else None
                blocks[key] = hop, slope, np.array(hop.tolist(), dtype=complex)
            hop, slope, candidate = blocks[key]
            numeric[i:i+4, j:j+4] += candidate
            numeric[j:j+4, i:i+4] += candidate.conj().T
            for a, b in product(range(4), repeat=2):
                matrix[i+a, j+b] += hop[a, b]
                matrix[j+b, i+a] += hop[a, b].conjugate()
                if with_derivative:
                    derivative[i+a, j+b] += slope[a, b]
                    derivative[j+b, i+a] += slope[a, b].conjugate()
                touched.update(((i+a, j+b), (j+b, i+a)))

        real, imag = self.center_tools["quantize"](numeric)
        assert np.array_equal(real, real.T) and np.array_equal(imag, -imag.T)
        for i, j in touched:
            assert abs(matrix[i, j]-dyadic(real[i, j], imag[i, j], self.grid)) < arb(2)/self.grid
        codes, vectors, error = self.center_tools["center_spectrum"](numeric, self.entry_error)
        return matrix, derivative, codes, vectors, error

    def certify(self, left, right):
        middle, radius = arb(left+right)/(2*TICKS), arb(right-left)/(2*TICKS)
        matrix, derivative, codes, vectors, error = self.center(middle, with_derivative=True)
        order = np.argsort(abs(codes), kind="stable")
        selected = order[:LOW_MODES]
        low_codes = [int(codes[j]) for j in selected]
        negative = [j for j, code in enumerate(low_codes) if code < 0]
        positive = [j for j, code in enumerate(low_codes) if code > 0]
        assert len(negative)+len(positive) == LOW_MODES

        columns = acb_mat(vectors[:, selected].tolist())
        adjoint = columns.conjugate().transpose()
        gram = adjoint*columns
        identity = acb_mat(np.eye(LOW_MODES, dtype=int).tolist())
        gram_min = 1-row_norm(gram-identity)
        assert gram_min > 0
        action = matrix*columns
        low = adjoint*action
        eigenvalues = acb_mat([[arb(code)/self.grid if i == j else 0 for j in range(LOW_MODES)]
                               for i, code in enumerate(low_codes)])
        cross_center = column_norm(action-columns*eigenvalues)/gram_min.sqrt()
        high_center = arb(abs(int(codes[order[LOW_MODES]])))/self.grid-error-cross_center
        if not high_center > row_norm(low)/gram_min:
            return False

        # A(r) = A(0) + r A'(0) + O(r^2) in interval operator norm.
        remainder = self.curvature*radius**2/2
        target = arb(GAP_LOWER_E9)/10**9+self.inverse_error
        high = high_center-radius*self.speed-target
        if not high > 0:
            return False
        velocity = derivative*columns
        cross = cross_center+radius*column_norm(velocity)/gram_min.sqrt()+remainder
        allowance = target+cross**2/high+remainder
        slope = (adjoint*velocity)*radius
        for offset in (-slope, slope):
            for sign, group in ((-1, negative), (1, positive)):
                test = (low+offset)*sign-gram*allowance
                if group and not positive_definite(acb_mat([[test[i, j] for j in group] for i in group])):
                    return False
        assert arb(min(abs(code) for code in low_codes))/self.grid > error
        assert int(np.count_nonzero(codes < 0)) == 521
        return True

    def endpoint_gap_upper(self):
        _, _, codes, _, error = self.center(arb(1))
        # The public centered spectral bound already includes the free inverse error.
        return arb(int(min(abs(codes))))/self.grid+error


def main():
    if not __debug__:
        raise SystemExit("Replay requires assertions.")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--baseline", type=Path, default=Path(__file__).resolve().parent,
                        help="Replay directory from the published source revision")
    root = parser.parse_args().baseline.resolve()
    ctx.prec, ctx.threads = 160, 1
    path = height_path(root)
    ctx.prec = 128
    kernel = Kernel(root, path)
    assert kernel.endpoint_gap_upper() < arb(GAP_UPPER_E9)/10**9

    cells = []
    attempts = 0

    def cover(left, right):
        nonlocal attempts
        attempts += 1
        if kernel.certify(left, right):
            cells.append((left, right))
            return
        assert right-left >= 2, (left, right)
        middle = (left+right)//2
        cover(middle, right)
        cover(left, middle)

    stride = TICKS//16
    for left in range(TICKS-stride, -1, -stride):
        cover(left, left+stride)
    cells.reverse()
    assert cells[0][0] == 0 and cells[-1][1] == TICKS
    assert all(a < b for a, b in cells)
    assert all(b == c for (_, b), (c, _) in zip(cells, cells[1:]))
    emit("cover", denominator=TICKS, closed_cells=cells, center_tests=attempts,
         modes_per_cell=LOW_MODES)
    schur_gap = arb(GAP_LOWER_E9)/10**9
    wilson_gap = 1/(10+100*(20+400/schur_gap))
    assert wilson_gap > arb(15_699)/10**12
    emit("conclusion", coverage="all s in [0,1]", schur_inertia=[521, 515],
         full_inertia_zero_negative_positive=[0, 57125, 57119], index=3,
         minimum_schur_gap_strict_bracket_e9=[GAP_LOWER_E9, GAP_UPPER_E9],
         minimum_wilson_gap_strict_bracket_e12=[15_699, GAP_UPPER_E9*1000])


if __name__ == "__main__":
    main()
