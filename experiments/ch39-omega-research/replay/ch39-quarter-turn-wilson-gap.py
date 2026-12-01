"""Certify a simple Wilson index crossing inside the frozen Newton remainder."""

from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import product
import json
import os
from pathlib import Path
from runpy import run_path

for variable in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS",
                 "MKL_NUM_THREADS", "BLIS_NUM_THREADS"):
    os.environ[variable] = "1"

import numpy as np
from flint import acb, acb_mat, arb, ctx

SOURCE = "ch39-free-torus-magnetic-cover.py"
SOURCE_SHA = "87e1eff9afe6c818519f0bec0bd58eb7bad1029a529b3e3eefb48404a68c44b5"
NEWTON_SHA = "054bb67648f8a98e05504200f244638f9fbad4f9fc227daf467cb79c61cd56ee"
CELLS_SHA = "819cca9e5ff5241149b1df850f6aef51331e0f45e415d2220f4c89522407bc4b"
MAGNETIC_SHA = "538e2d384765cac0486428b6950e0cd8961d8cbf616a11baff6d5c4bb11409be"
SIZE = 1024
QUARTER = (256, 768)
INVERSE_ERROR = Fraction(1, 10**9)
SCALE = 10**12


def ball(value):
    number = Fraction(value)
    return arb(number.numerator) / number.denominator


def lower_ticks(value):
    return int((value.lower() * SCALE).lower().floor().unique_fmpz())


def fixed_report(path, expected_sha):
    raw = path.read_bytes()
    if sha256(raw).hexdigest() != expected_sha:
        raise ValueError(f"{path}: unexpected SHA-256")
    return json.loads(raw.splitlines()[-1])


def candidate_geometry(report, digest):
    reps = {(i, j) for (i, j, width), _, _ in report["remaining"] if width == 1}
    signed = reps | {(SIZE-1-i, SIZE-1-j) for i, j in reps}
    assert len(reps) == len(report["remaining"]) == 359
    assert len(signed) == report["remaining_full_fine_cells"] == 718
    assert report["fine_size"] == SIZE and report["base_tile_limit"] is None
    assert digest(sorted(signed)) == report["remaining_full_fine_sha256"] == CELLS_SHA
    limits = [(min(c[k] for c in reps), 1+max(c[k] for c in reps)) for k in range(2)]
    assert limits == [(245, 268), (757, 779)]
    midpoint = tuple(Fraction(lo+hi, 2) for lo, hi in limits)
    centroid = tuple(Fraction(sum(2*c[k]+1 for c in reps), 2*len(reps)) for k in range(2))
    return reps, signed, limits, midpoint, centroid


def matrix_at(data, x, y, derivative=False):
    base, hops, links, _ = data
    matrix = acb_mat(base.nrows(), base.ncols()) if derivative else base * 1
    phases = (acb(1), acb(0, 1), acb(-1), acb(0, -1))
    angle_unit = 2*arb.pi()/SIZE
    blocks = {}
    for i, j, direction, p, q in links:
        key = direction, p, q
        if key not in blocks:
            delta = angle_unit * ball(p*(x-QUARTER[0]) + q*(y-QUARTER[1]))
            phase = phases[(p+3*q) % 4] * acb(delta.cos(), delta.sin())
            factor = phase * acb(0, q*angle_unit) if derivative else phase-1
            blocks[key] = hops[direction] * factor
        block = blocks[key]
        for a, b in product(range(4), repeat=2):
            matrix[i+a, j+b] += block[a, b]
            matrix[j+b, i+a] += block[a, b].conjugate()
    return matrix


def vertical_norm_bound(links, order):
    sums = Counter()
    for i, j, _, _, q in links:
        sums[i] += abs(q)**order
        sums[j] += abs(q)**order
    # Each spin hop has norm < 1, and the block row-sum bound is symmetric.
    return max(sums.values()) * Fraction(710, 113*SIZE)**order


def adjoint(matrix):
    return matrix.conjugate().transpose()


def norm(vector):
    return (adjoint(vector)*vector)[0, 0].real.sqrt()


def check_compressed_gap(matrix, v, vectors, pivot, gap):
    for sign, basis in ((-1, vectors[:, :pivot]), (1, vectors[:, pivot+1:])):
        columns = acb_mat(basis.tolist())
        columns -= v*(adjoint(v)*columns)
        shifted = matrix * sign
        for i in range(shifted.nrows()):
            shifted[i, i] -= gap
        gram = adjoint(columns)*(shifted*columns)
        for i in range(gram.nrows()):
            off_diagonal = sum(abs(gram[i, j]) for j in range(gram.ncols()) if i != j)
            assert gram[i, i].real > off_diagonal, (sign, i, "complement gap")



def nominate_crossing(data, x):
    # Floating point only nominates a rational bracket. It establishes no sign.
    base, hops, links, _ = data
    center = np.array(base.tolist(), dtype=complex)
    spin = [np.array(hop.tolist(), dtype=complex) for hop in hops]
    angle_unit = 2*np.pi/SIZE
    y = 765.0
    for _ in range(6):
        matrix = center.copy()
        slope = np.zeros_like(matrix)
        for i, j, direction, p, q in links:
            phase = np.exp(1j*angle_unit*(p*float(x)+q*y))
            block = spin[direction]*(phase-1)
            rate = spin[direction]*(1j*q*angle_unit*phase)
            matrix[i:i+4, j:j+4] += block
            matrix[j:j+4, i:i+4] += block.conj().T
            slope[i:i+4, j:j+4] += rate
            slope[j:j+4, i:i+4] += rate.conj().T
        values, vectors = np.linalg.eigh(matrix)
        line = vectors[:, 520]
        adjustment = values[520] / np.vdot(line, slope @ line).real
        y -= adjustment
        if abs(adjustment) < 1e-8:
            break
    return Fraction(round(y * 16384), 16384)


def crossing(data, x, y, radius):
    center_matrix = matrix_at(data, x, y)
    _, vectors = np.linalg.eigh(np.array(center_matrix.tolist(), dtype=complex))
    pivot = 520
    v = acb_mat(vectors[:, pivot:pivot+1].tolist())
    v = v * (1/norm(v))
    gap_at_midpoint = ball(Fraction(1, 100))
    check_compressed_gap(center_matrix, v, vectors, pivot, gap_at_midpoint)

    error = ball(INVERSE_ERROR)
    h = ball(radius)
    speed = ball(vertical_norm_bound(data[2], 1))
    curvature = ball(vertical_norm_bound(data[2], 2))
    gap = gap_at_midpoint - error - speed*h
    assert gap > 0
    center_image = center_matrix*v
    a0 = (adjoint(v)*center_image)[0, 0].real
    a1 = (adjoint(v)*(matrix_at(data, x, y, derivative=True)*v))[0, 0].real
    coupling = norm(center_image-v*a0) + error + speed*h
    tilt = coupling/gap
    remainder = error + curvature*h*h/2 + coupling*tilt
    left_upper = a0-a1*h+remainder
    right_lower = a0+a1*h-remainder
    derivative_lower = a1-curvature*h-speed*(2*tilt+tilt*tilt)
    bounds = {
        "complement_gap_lower_ticks": lower_ticks(gap),
        "negative_endpoint_margin_lower_ticks": lower_ticks(-left_upper),
        "positive_endpoint_margin_lower_ticks": lower_ticks(right_lower),
        "scalar_derivative_lower_ticks": lower_ticks(derivative_lower),
    }
    assert all(value > 0 for value in bounds.values()), bounds
    return {
        "x": str(x), "y_endpoints": [str(y-radius), str(y+radius)],
        "orthogonal_complement_inertia": [pivot, data[0].nrows()-1-pivot],
        "indices": [3, 2], "unique_simple_crossing": True,
        "norm_derivative_upper": str(vertical_norm_bound(data[2], 1)),
        "norm_second_derivative_upper": str(vertical_norm_bound(data[2], 2)),
        **bounds,
    }


def point_check(data, magnetic, x, y, expected, direct_exp=False):
    if direct_exp:
        base, hops, links, _ = data
        matrix = base * 1
        for i, j, direction, p, q in links:
            angle = (2*arb.pi()/SIZE)*ball(p*x+q*y)
            block = hops[direction]*(acb(0, angle).exp()-1)
            for a, b in product(range(4), repeat=2):
                matrix[i+a, j+b] += block[a, b]
                matrix[j+b, i+a] += block[a, b].conjugate()
    else:
        matrix = matrix_at(data, x, y)
    inertia, gap = magnetic["prior"]["inertia_gap"](matrix)
    gap_ticks = lower_ticks(gap-ball(INVERSE_ERROR))
    assert inertia == [518+expected, 518-expected] and gap_ticks > 0
    schur = Fraction(gap_ticks, SCALE)
    return {"point": [str(x), str(y)], "index": expected, "inertia": inertia,
            "schur_gap_lower_ticks": gap_ticks,
            "wilson_gap_lower": str(1/(10+100*(20+400/schur)))}


def archived_overlap(archive, cells):
    cover = archive["cover"]
    assert cover["fine_size"] == 32768 and cover["size"] == 512
    lanes = cover["fine_size"]//SIZE
    hits = Counter({0: 0, 2: 0, 3: 0})
    for i, j, label in cover["whole"]:
        hits[label] += lanes**2*sum((2*i+a, 2*j+b) in cells for a, b in product(range(2), repeat=2))
    for i, start, stop, label in cover["fine_rows"]:
        for j in range(start//lanes, 1+(stop-1)//lanes):
            if (i//lanes, j) in cells:
                hits[label] += min(stop, (j+1)*lanes)-max(start, j*lanes)
    assert dict(hits) == {0: 0, 2: 0, 3: 0}
    return dict(hits)


def main():
    if not __debug__:
        raise SystemExit("Replay requires assertions")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("newton", type=Path, help="frozen Newton candidate JSONL")
    parser.add_argument("magnetic", type=Path, help="archived Arb cover JSONL")
    args = parser.parse_args()
    source = Path(__file__).resolve().with_name(SOURCE)
    assert sha256(source.read_bytes()).hexdigest() == SOURCE_SHA
    archive = run_path(str(source))
    candidate = fixed_report(args.newton, NEWTON_SHA)
    reps, cells, limits, midpoint, centroid = candidate_geometry(candidate, archive["digest"])
    old = fixed_report(args.magnetic, MAGNETIC_SHA)
    overlap = archived_overlap(old, cells)

    ctx.prec = 128
    ctx.threads = 1
    magnetic = archive["load_magnetic"]()
    data = archive["prepare"](magnetic)
    x, radius = Fraction(513, 2), Fraction(1, 1024)
    y = nominate_crossing(data, x)
    print(json.dumps({"nominated_midpoint": [str(x), str(y)]}), flush=True)
    cell = (x//1, y//1)
    assert cell in reps
    assert cell[0] < x < cell[0]+1 and cell[1] < y-radius < y+radius < cell[1]+1
    print(json.dumps({"crossing": crossing(data, x, y, radius)}, sort_keys=True), flush=True)

    anchors = {
        "quarter_turn": point_check(data, magnetic, *QUARTER, 2),
        "rectangle_midpoint": point_check(data, magnetic, *midpoint, 2),
        "cluster_centroid": point_check(data, magnetic, *centroid, 2),
        "lower_endpoint": point_check(data, magnetic, x, y-radius, 3, direct_exp=True),
        "upper_endpoint": point_check(data, magnetic, x, y+radius, 2, direct_exp=True),
    }
    print(json.dumps({"anchors": anchors, "rectangle": limits, "candidate_cell": cell,
                      "candidate_sha256": CELLS_SHA, "representatives": len(reps),
                      "signed_cells": len(cells), "closed_cell_denominator": SIZE,
                      "archived_overlap_fine_area_ticks": overlap, "bound_scale": SCALE},
                     sort_keys=True), flush=True)


if __name__ == "__main__":
    main()
