"""Certify the native zero-36 unit-charge Wilson spectrum on the small-mass segment."""

from hashlib import sha256
from itertools import product
import json
import os
from pathlib import Path
from runpy import run_path
import sys

for variable in ("BLIS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS",
                 "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[variable] = "1"
sys.dont_write_bytecode = True

import numpy as np
from flint import acb, acb_mat, arb, ctx

ROOT = Path(__file__).resolve().parent
SOURCES = {
    "ch39-free-torus-magnetic-cover.py": "87e1eff9afe6c818519f0bec0bd58eb7bad1029a529b3e3eefb48404a68c44b5",
    "ch39-zero36-first-certified-box-winding.py": "568aed3d356558f727a1d7f93e6b60077c4771246d78e76aee49cec93930d3e8",
    "ch39-single-species-zero36-index.py": "a0602df26b5d6990e6fa53cf6ad4d4b51a1887c45fe607fea0e307f1ef0a48c6",
}
PERIOD = 13
HALF_DIM = 2 * PERIOD**4
CELL_DENOMINATOR = 4_000_000
INNER_TICKS = (28_800, 31_200)
MINIMUM_WINDOW_TICKS = (29_900, 30_040)


def emit(kind, **fields):
    print(json.dumps({"kind": kind, **fields}, sort_keys=True, allow_nan=False), flush=True)


def adjoint(matrix):
    return matrix.conjugate().transpose()


def numerical(matrix):
    return np.array(matrix.tolist(), dtype=complex)


def frobenius(matrix):
    squares = arb(0)
    for i, j in product(range(matrix.nrows()), range(matrix.ncols())):
        modulus = abs(matrix[i, j]).upper()
        squares += modulus * modulus
    return squares.sqrt().upper()


def row_norm(matrix):
    # Used only for Hermitian matrices, so this also bounds the spectral norm.
    return max(
        sum(abs(matrix[i, j]) for j in range(matrix.ncols())).upper()
        for i in range(matrix.nrows())
    )


def load_inputs():
    inputs = {}
    for name, digest in SOURCES.items():
        path = ROOT / name
        assert sha256(path.read_bytes()).hexdigest() == digest, name
        inputs[name] = run_path(str(path))
    cover, phase_replay, single = inputs.values()
    mag = cover["load_magnetic"]()
    ctx.prec, ctx.threads = 256, 1
    base, a, b = [(1 - arb(d) / 1734).acos() for d in (244, 724, 804)]
    turns, phase = phase_replay["counted_phase"](36, [(v - base) / (2 * arb.pi()) for v in (a, b)])
    addresses, sites = mag["closed"]["paths"]()
    edge_digest = cover["digest"](sorted([*x, j, p, q] for (x, j), (p, q) in addresses.items()))
    assert mag["N"] == PERIOD and edge_digest == cover["EDGE_SHA"]
    assert (len(addresses), len(sites)) == (425, 259)
    offset = {site: 4 * i for i, site in enumerate(sites)}
    links = [(offset[x], offset[mag["shift"](x, mag["STEPS"][j])], j, p, q)
             for (x, j), (p, q) in addresses.items()]
    # A nontrivial plaquette forces every covariantly constant scalar to vanish.
    for x in sites:
        j, k = 0, 1
        y = mag["shift"](x, mag["STEPS"][j])
        w = mag["shift"](x, mag["STEPS"][k])
        path = ((x, j, 1), (y, k, 1), (w, j, -1), (x, k, -1))
        p, q = (sum(sign * addresses.get((v, d), (0, 0))[l] for v, d, sign in path)
                for l in range(2))
        holonomy = p * turns[0] + q * turns[1]
        if holonomy.floor().is_exact() and holonomy > holonomy.floor():
            break
    else:
        raise AssertionError("No nontrivial plaquette found")
    emit("inputs", phase=phase, edge_sha256=edge_digest, sources_sha256=SOURCES,
         sites=len(sites), edges=len(links), winding=1, charge=1,
         plaquette={"origin": x, "directions": [j, k], "exponents": [p, q]})
    ctx.prec = 128
    gamma, hops = mag["spin_coefficients"]()
    n = 4 * len(sites)
    defect = single["magnetic_schur"](acb_mat(n, n), hops, links, turns)
    return cover, mag, sites, gamma, hops, defect


class FourierCompression:
    def __init__(self, mag, sites, gamma, hops):
        self.sites = sites
        self.gamma = gamma
        self.identity = acb_mat(np.eye(4, dtype=int).tolist())
        self.spin = [(hop - adjoint(hop)) * acb(0, 1) for hop in hops]
        self.roots = mag["powers"](mag["primitive13"](), PERIOD)
        self.transform = acb_mat([
            [self.roots[i * j % PERIOD] / PERIOD for j in range(PERIOD)]
            for i in range(PERIOD)
        ])

    def __call__(self, mass, energy, derivatives=False):
        """Compress the free Q resolvent and, at zero energy, its two quadratic products."""
        count = 14 if derivatives else 7
        assert not derivatives or energy == 0
        momenta = range(PERIOD)
        entries = [acb(0)] * count  # Q excludes the zero fiber.
        min_square = arb(100)
        for k in product(momenta, repeat=4):
            if not any(k):
                continue
            phases = [self.roots[j % PERIOD] for j in (*k, -sum(k))]
            b = 5 - mass - sum(v.real for v in phases)
            sines = [v.imag for v in phases]
            total = sum(sines)
            s2 = sum(s * s for s in sines) - total * total / 5
            square = b * b + s2 - energy * energy
            assert square > 0, (k, square)
            min_square = min(min_square, square.lower())
            inv = 1 / square
            entries.extend(v * inv for v in (b, *sines, energy))
            if derivatives:
                entries.extend(v * inv**2 for v in (b * b - s2, *(2 * b * s for s in sines)))
                entries.append(inv)
        for _ in range(4):
            data = self.transform * acb_mat(PERIOD, PERIOD**3 * count, entries)
            entries = [data[a, count * ((b * PERIOD + c) * PERIOD + d) + f]
                       for b, c, d, a in product(momenta, repeat=4) for f in range(count)]

        spin = (self.gamma, *self.spin, self.identity)

        def blocks(index):
            weights = entries[index:index + count]
            resolvent = sum((op * weight for op, weight in zip(spin, weights[:7], strict=True)),
                            acb_mat(4, 4))
            if not derivatives:
                return (resolvent,)
            derivative = sum((op * weight for op, weight in zip(spin[:6], weights[7:13], strict=True)),
                             acb_mat(4, 4))
            return resolvent, derivative, self.identity * weights[13]

        n = 4 * len(self.sites)
        matrices = tuple(acb_mat(n, n) for _ in range(3 if derivatives else 1))
        cache = {}
        for i, x in enumerate(self.sites):
            for j, y in enumerate(self.sites[:i + 1]):
                a, b, c, d = ((u - v) % PERIOD for u, v in zip(x, y, strict=True))
                index = count * (((a * PERIOD + b) * PERIOD + c) * PERIOD + d)
                if index not in cache:
                    cache[index] = blocks(index)
                for matrix, block in zip(matrices, cache[index], strict=True):
                    for s, t in product(range(4), repeat=2):
                        if i == j and s < t:
                            continue
                        value = block[s, t] if (i, s) != (j, t) else acb(block[s, t].real)
                        matrix[4 * i + s, 4 * j + t] = value
                        matrix[4 * j + t, 4 * i + s] = value.conjugate()
        return matrices, min_square


def certify_complement(cover, mag, compress, defect):
    # Each free nonzero fiber has two negative and two positive eigenvalues.
    center = arb(1) / 8
    edge = arb("0.45")
    for energy in (-edge, edge):
        (green,), square = compress(center, energy)
        inverse, error = mag["inverse_certificate"](green)
        gap = arb("0.5")
        assert error < gap
        free = cover["fixed_inertia"](inverse, gap)
        magnetic = cover["fixed_inertia"](inverse + defect, gap)
        assert free == magnetic == [518, 518]
        emit("complement_cut", mass="0.125", energy=energy.str(8),
             free_denominator_lower=str(square), free_schur_inertia=free,
             magnetic_schur_inertia=magnetic, schur_trial_gap_lower="0.5",
             inverse_error_upper=str(error.upper()), negative_count=HALF_DIM - 2)
    # Monotonicity in energy gives an empty closed interval at the center.
    # Weyl propagates this gap to the whole mass interval.
    return arb("0.325")


def anchor_model(compress, defect, mass, complement_gap):
    """Compute K, K' and certified response bounds at one exactly specified mass."""
    (green, derivative, square), _ = compress(mass, arb(0), derivatives=True)
    n = defect.nrows()
    gamma = compress.gamma
    constant = acb_mat([[int(i % 4 == j) for j in range(4)] for i in range(n)]) / PERIOD**2
    coupling = defect * constant
    candidate = np.linalg.solve(
        np.eye(n) + numerical(green) @ numerical(defect), numerical(green * coupling)
    )
    support = acb_mat(candidate.tolist())
    source = coupling - defect * support
    compressed_response = green * source
    error = frobenius(defect * (compressed_response - support)) / complement_gap
    assert error < arb("1e-12")
    response_gram = adjoint(source) * (square * source)
    proposal_norm = row_norm(response_gram).sqrt()
    response_squared = (proposal_norm + error)**2
    assert response_squared < arb("0.0065")
    response_sign = adjoint(source) * (derivative * source)
    value = -gamma * mass + adjoint(constant) * coupling - adjoint(coupling) * compressed_response
    slope = -gamma - response_sign
    value = (value + adjoint(value)) / 2
    slope = (slope + adjoint(slope)) / 2
    value_error = frobenius(coupling) * error
    slope_error = (2 * proposal_norm + error) * error
    # Certify the spectral bound by enclosing both sides of the spectrum.
    norm_cap = arb("0.00018") - value_error
    for sign in (-1, 1):
        positive_definite(compress.identity * norm_cap + value * sign)
    emit("anchor", mass="0.0075", response_error_upper=str(error.upper()),
         response_squared_upper="0.0065", effective_norm_upper="0.00018")
    return value, slope, value_error, slope_error


def positive_definite(matrix):
    _, vectors = np.linalg.eigh(numerical(matrix))
    basis = acb_mat(vectors.tolist())
    form = adjoint(basis) * matrix * basis
    for i in range(form.nrows()):
        assert form[i, i].real > sum(abs(form[i, j]) for j in range(form.ncols()) if j != i)


def certify_mass_interval(cover, compress, model, gap_q):
    value, slope, value_error, slope_error = model
    anchor = arb("0.0075")
    y2 = arb("0.0065")

    def error_at(delta):
        return value_error + abs(delta) * slope_error + y2 * delta * delta / gap_q

    def zero_slope_bound(distance):
        return y2 * (1 + distance / gap_q)**2

    def energy_shift_bound(distance, energy):
        # K(m,z)-K(m,0) is controlled by the response at (m,0).
        return energy * (1 + zero_slope_bound(distance) * (1 + energy / (gap_q - energy)))

    center_distance = arb(1) / 8 - anchor
    # Exact K(1/8,0) norm from -delta*gamma plus the response corrections.
    assert center_distance + arb("0.00018") + y2 * center_distance * (1 + center_distance / gap_q) < arb("0.13")
    emit("full_center_counts", mass="0.125",
         negative_counts={"-0.45": HALF_DIM-2, "-0.13": HALF_DIM-2,
                          "0.13": HALF_DIM+2, "0.45": HALF_DIM+2},
         global_cluster_inner_abs_upper="0.255", global_exterior_abs_lower="0.325")

    largest_distance = arb(1) / 4 - anchor
    outer_distance = arb("0.0003")
    perturbation_slope = y2 * (1 + largest_distance / gap_q)
    outer_gap = outer_distance * (1 - perturbation_slope) - arb("0.00018")
    overall_lower, localization_lower = arb("0.0000728"), arb("0.00007351")
    assert outer_gap > energy_shift_bound(largest_distance, localization_lower)
    # Away from the inner grid, K is a strictly smaller perturbation of -delta*gamma.
    assert outer_gap > 0

    start, stop = INNER_TICKS
    window_start, window_stop = MINIMUM_WINDOW_TICKS
    half_cell = arb(1) / (2 * CELL_DENOMINATOR)
    mass_motion = (1 + zero_slope_bound(outer_distance)) * half_cell
    for tick in range(start, stop):
        delta = arb(2 * tick + 1) / (2 * CELL_DENOMINATOR) - anchor
        target = localization_lower if tick < window_start or tick >= window_stop else overall_lower
        padding = error_at(delta) + mass_motion + energy_shift_bound(outer_distance, target)
        assert cover["fixed_inertia"](value + slope * delta, padding) == [2, 2], tick

    probe = arb("0.007493")
    delta = probe - anchor
    estimate = value + slope * delta
    levels, vectors = np.linalg.eigh(numerical(estimate))
    trial = acb_mat(vectors[:, [int(np.argmin(abs(levels)))]].tolist())
    trial_norm = (adjoint(trial) * trial)[0, 0].real.sqrt().lower()
    upper = frobenius(estimate * trial) / trial_norm + error_at(delta)
    assert upper < localization_lower
    emit("mass_segment", mass=["0", "0.25"], full_inertia=[HALF_DIM, HALF_DIM], index=0,
         cells=stop-start, cell_denominator=CELL_DENOMINATOR,
         inner_interval=["0.0072", "0.0078"], minimum_mass_window=["0.007475", "0.007510"],
         global_gap_lower="0.0000728", outside_window_gap_lower="0.00007351",
         probe_mass="0.007493", probe_gap_upper="0.00007351",
         probe_residual_upper=str(upper.upper()))


def main():
    if not __debug__:
        raise SystemExit("Replay requires Python assertions.")
    cover, mag, sites, gamma, hops, defect = load_inputs()
    compress = FourierCompression(mag, sites, gamma, hops)
    gap_q = certify_complement(cover, mag, compress, defect)
    model = anchor_model(compress, defect, arb("0.0075"), gap_q)
    certify_mass_interval(cover, compress, model, gap_q)


if __name__ == "__main__":
    main()
