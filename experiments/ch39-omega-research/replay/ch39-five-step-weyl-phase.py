#!/usr/bin/env python3
"""Enclose the determinant-line curvature on the prescribed flat-holonomy plane."""

from hashlib import sha256
from itertools import islice, product
import json
from pathlib import Path
import runpy

from flint import acb, acb_mat, arb, ctx
import numpy as np


HERE = Path(__file__).resolve().parent
INPUTS = {
    "ch39-five-step-overlap-weyl.py": (
        "57ee1c8c2d1b0a2aab9967d98a2519621d890120",
        "9777da80baca2658a8fb689de4d3dc2e2f2c62b316aebeaf54fe75d63ca61b58",
    ),
    "ch39-five-step-overlap-weyl.json": (
        "57ee1c8c2d1b0a2aab9967d98a2519621d890120",
        "b05678952b96123c228d9cc982810a47facbdfa8f169724322c050705830b1ce",
    ),
    "ch39-five-step-wilson-current.py": (
        "db57d859295da66e267e0b32afa5c9bf29a801ad",
        "740a084412e4df75b3cf65cd4484eabb75199b5e9ab51bc825ea2990687139bb",
    ),
}
PERIOD = 16
WITNESS = (1, 2, 0, 0)  # Holonomy turns are these integers divided by 1024.
SCALE = 10**5


def load_inputs():
    for name, (_, digest) in INPUTS.items():
        assert sha256((HERE / name).read_bytes()).hexdigest() == digest, name
    base = runpy.run_path(str(HERE / "ch39-five-step-wilson-current.py"))
    overlap = runpy.run_path(str(HERE / "ch39-five-step-overlap-weyl.py"))
    source, prior = base["load_inputs"]()
    reference = json.loads((HERE / "ch39-five-step-overlap-weyl.json").read_bytes())
    assert reference["period"] == base["PERIOD"] == PERIOD
    assert reference["zero_index"] == 35 and reference["wilson_shift"] == "139/40"
    assert reference["wilson_gap_strict_lower"] == {"4": "0.065", "8": "0.075"}
    table = prior["representations"]["triality_parity_charge_dimension"]
    reps = [(name, w, q, dim // (1 + w))
            for name in ("Q", "uc", "dc", "L", "ec")
            for _, w, q, dim in (table[name],)]
    assert sorted(reps) == [("L", 1, -3, 1), ("Q", 1, 1, 3), ("dc", 0, 2, 3),
                            ("ec", 0, 6, 1), ("uc", 0, -4, 3)]
    return base, overlap, source["transport"](35), reps


def symbols(constant, hops, charge, base):
    turns = [*WITNESS, -sum(WITNESS)]
    pos = [[hop * (acb(0, 2)*arb.pi()*(n + arb(charge * t)/1024)/PERIOD).exp()
            for n in range(PERIOD)] for hop, t in zip(hops, turns)]
    neg = [[base["adj"](matrix) for matrix in row] for row in pos]
    for momentum in product(range(PERIOD), repeat=4):
        phases = base["phase_indices"](momentum)
        forward = [row[n] for row, n in zip(pos, phases)]
        backward = [row[n] for row, n in zip(neg, phases)]
        hamiltonian = constant + sum(a+b for a, b in zip(forward, backward))
        vertices = [acb(0, charge)*(a-b) for a, b in zip(forward, backward)]
        yield hamiltonian, vertices[0]-vertices[4], vertices[1]-vertices[4]


def curvature_block(data, eigvals, eigvecs, overlap):
    norm = overlap["norm"]
    values = list(map(arb, eigvals.tolist()))
    assert values[3] < 0 < values[4]
    g = min(-values[3], values[4])
    basis = acb_mat([[acb(z.real, z.imag) for z in row] for row in eigvecs.tolist()])
    inverse = basis.inv()
    h, va, vb = data
    epsilon = norm(inverse*h*basis - overlap["diagonal"](values))
    rho = 1 - epsilon/g
    assert rho > 0
    aa, bb = inverse*va*basis, inverse*vb*basis
    na, nb = norm(aa), norm(bb)
    # The gap and inertia survive the homotopy from the diagonal seed to H.
    estimate = acb(0, 1) * sum(
        (aa[i,j]*bb[j,i] - bb[i,j]*aa[j,i]) / (values[i]-values[j])**2
        for i in range(4, 8) for j in range(4))
    # Resolvent telescoping in the same similarity basis, using the infinity norm.
    error_q = epsilon/(2*g*rho)
    error_a = epsilon*na/(g**2*rho**2)
    error_b = epsilon*nb/(g**2*rho**2)
    bound_a, bound_b = na/(2*g*rho**2), nb/(2*g*rho**2)
    error = 16*(error_q*bound_a*bound_b + error_a*bound_b + na/(2*g)*error_b)
    ball = arb(0, error.upper())
    assert (estimate.imag+ball).contains(0)
    return estimate.real+ball, g-epsilon


def certified(constant, hops, charge, base, overlap):
    total, gap = arb(0), arb(10)
    blocks = symbols(constant, hops, charge, base)
    count = 0
    while batch := list(islice(blocks, 512)):
        values, vectors = np.linalg.eigh(np.array([
            overlap["midpoint_array"](data[0]) for data in batch]))
        for data, eigvals, eigvecs in zip(batch, values, vectors):
            value, lower = curvature_block(data, eigvals, eigvecs, overlap)
            total += value
            gap = min(gap, lower.lower())
            count += 1
    assert count == PERIOD**4
    return total, gap


def loop_check(constant, hops, doublets, overlap, expected):
    """Independently check orientation by positive-frame overlaps, in floating point."""
    c = np.array(overlap["midpoint_array"](constant))
    b = np.array([overlap["midpoint_array"](hop) for hop in hops])
    origin = (2*np.pi/(PERIOD*1024))*np.array(WITNESS)
    grid = np.array(list(product(range(PERIOD), repeat=4)))*(2*np.pi/PERIOD)
    estimates = []
    for h in (2.0**-15, 2.0**-16):
        corners = np.array([[-1,-1,0,0], [1,-1,0,0], [1,1,0,0], [-1,1,0,0]])*(h/2)
        phase = 0.0
        for _, _, charge, colors in doublets:
            for batch in np.array_split(grid, 32):
                frames = []
                for corner in corners:
                    p = batch + charge*(origin + corner)
                    lifted = np.column_stack((p, -p.sum(axis=1)))
                    links = np.exp(1j*lifted)[..., None, None]*b
                    hamiltonian = c + (links+links.swapaxes(-1,-2).conj()).sum(axis=1)
                    values, vectors = np.linalg.eigh(hamiltonian)
                    assert np.all((values[:,3] < 0) & (values[:,4] > 0))
                    frames.append(vectors[:,:,4:])
                cycle = np.ones(len(batch), dtype=complex)
                for before, after in zip(frames, frames[1:]+frames[:1]):
                    cycle *= np.linalg.det(after.swapaxes(-1,-2).conj() @ before)
                phase += colors*np.angle(cycle).sum()
        estimate = phase/h**2
        assert abs(estimate - float(expected.mid())) < 0.002
        estimates.append(round(estimate, 3))
    return estimates


def main():
    if not __debug__:
        raise SystemExit("Run without -O to enable the certificate checks.")
    ctx.prec = 128
    ctx.threads = 1
    base, overlap, (constant, hops), reps = load_inputs()
    cubic = [sum(colors*q**3 for _, w, q, colors in reps if w == weak) for weak in (0,1)]
    linear = [sum(colors*q for _, w, q, colors in reps if w == weak) for weak in (0,1)]
    assert cubic == [48, -24] and linear == [0, 0]
    assert cubic[0]+2*cubic[1] == 0
    # The gap bound uses the hopping norms and the ordered fifth link.
    max_shift = 4*6*(2*arb.pi()/PERIOD)*arb(26)/8192
    assert arb("0.065")-max_shift > arb(1)/32
    assert arb("0.075")-max_shift > arb(1)/32
    doublets = [rep for rep in reps if rep[1]]
    sums, gaps = {}, {}
    for name, _, charge, colors in doublets:
        value, gap = certified(constant, hops, charge, base, overlap)
        sums[name] = colors*value
        gaps[name] = int((1000*gap).floor().unique_fmpz())
    total = sum(sums.values())
    assert arb("2.03") < total < arb("2.04"), total
    # Bound the derivative of F in either angle, and the flux on the tiny square.
    dimension = PERIOD**4 * sum(4*(1+w)*colors for _, w, _, colors in reps)
    first = 24*32//2
    second = 144*32//2 + 24**2*32**2
    slope = dimension*(2*first**3 + 4*first*second)
    on_square = total + arb(0, arb(2*slope)/2**60)
    assert arb("2.02") < on_square < arb("2.05")
    loop = loop_check(constant, hops, doublets, overlap, total)
    print(json.dumps({
        "inputs": INPUTS,
        "transport_inputs": base["PINS"],
        "period": PERIOD,
        "zero_index": 35,
        "wilson_shift": "139/40",
        "block_counts": {name: PERIOD**4 for name, *_ in doublets},
        "flat_rectangle_turns_denominator": 8192,
        "flat_rectangle_turns_numerators": [[-1, 9], [-1, 17]],
        "witness_turns_denominator": 1024,
        "witness_turns_numerators": list(WITNESS),
        "strict_wilson_gap_lower_through_rectangle": "1/32",
        "doublet_wilson_gap_lower_at_witness_milliths": gaps,
        "linear_color_weights_singlet_doublet": linear,
        "cubic_color_weights_singlet_doublet": cubic,
        "angle_curvature_interval_denominator": SCALE,
        "angle_curvature_color_weighted": {
            **{name: base["interval"](value, SCALE) for name, value in sums.items()},
            "all_singlets": [0,0], "total": base["interval"](total, SCALE),
        },
        "small_square_side_in_link_angles": "1/2^60",
        "angle_curvature_partial_upper": slope,
        "small_square_curvature_bounds": ["2.02", "2.05"],
        "float_overlap_loop_phase_per_angle_area_rounded": loop,
    }, sort_keys=True, indent=2))


if __name__ == "__main__":
    main()
