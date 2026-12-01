"""Replay the two squared-tower zeros with all periodic three-torsion color lines."""

from argparse import ArgumentParser
from collections import Counter
from hashlib import sha256
from itertools import product
from pathlib import Path
from runpy import run_path
import os

for variable in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS",
                 "MKL_NUM_THREADS", "BLIS_NUM_THREADS"):
    os.environ[variable] = "1"

import numpy as np
from flint import acb_mat, arb, ctx


ROOT = Path(__file__).resolve().parent
SOURCE_HASHES = {
    "ch39-real34-flat-three-torsion-su3.py":
        "b8261a4dcac377772fd9d10b261878884dac3a650911cbb370eb2267f9fd8f9a",
    "ch39-squared-tower-five-representations.py":
        "f861ae447806dc8eb022a3c9002137934c32524bd8a970a9f0c256468356f397",
}
HEIGHT_CUTS = {78596: 1013899015734, 91038: 1155867069536}
POWERS = (1, -2)  # d^c, u^c, using the anti-triplet character as the label.
ZERO = (0, 0, 0, 0)
REPRESENTATIVES = ((1, 1, 1, 1), (2, 2, 2, 2))


def fixed_sources():
    for name, digest in SOURCE_HASHES.items():
        assert sha256((ROOT / name).read_bytes()).hexdigest() == digest, name
    flat = run_path(str(ROOT / "ch39-real34-flat-three-torsion-su3.py"))
    baseline = run_path(str(ROOT / "ch39-squared-tower-five-representations.py"))
    flat["verify_sources"]()
    flat["verify_scalar_interface"]()
    return flat, baseline


def heights(baseline):
    hardy_z = baseline["load"]("four-high-magnetic-targets")["hardy_z"]
    result = {}
    for number, tick in HEIGHT_CUTS.items():
        height, proof = baseline["height_certificate"](number, hardy_z)
        assert proof["cut_ticks"] == [tick, tick+1]
        result[number] = height
    return result


class FloatModel:
    def __init__(self, source):
        self.n = source["N"]
        self.steps = source["STEPS"]
        edges, sites = source["paths"]()
        assert len(sites) == 259 and len(edges) == 425
        self.grid = np.moveaxis(np.indices((self.n,)*4), 0, -1)
        self.lifts = (np.asarray(sites)+6) % self.n-6
        delta = self.lifts[:, None, :]-self.lifts[None, :, :]
        self.delta = tuple(np.moveaxis(delta, -1, 0))
        self.delta_mod = tuple(component % self.n for component in self.delta)
        self.size = 4*len(sites)
        lookup = {site: index for index, site in enumerate(sites)}
        records = []
        for (site, direction), address in edges.items():
            start = lookup[site]
            end = lookup[source["shift"](site, self.steps[direction])]
            assert tuple(self.lifts[end]-self.lifts[start]) == self.steps[direction]
            records.append((start, end, direction, *address))
        self.edges = records
        start, end, self.directions, p, q = np.asarray(records).T
        self.rows = 4*start[:, None, None] + np.arange(4)[None, :, None]
        self.cols = 4*end[:, None, None] + np.arange(4)[None, None, :]
        self.addresses = np.stack((p, q), axis=-1)
        assert len({frozenset((i, j)) for i, j, *_ in records}) == len(records)

        i2 = np.eye(2)
        pauli = np.asarray((((0, 1), (1, 0)), ((0, -1j), (1j, 0)), ((1, 0), (0, -1))))
        vertices = ((1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1), (0, 0, 0))
        self.g5 = np.diag([1, 1, -1, -1])
        self.hops = []
        for direction, vertex in enumerate(vertices):
            axis0 = (-1 if direction < 4 else 4)/(2*np.sqrt(5))
            upper = axis0*i2 + 0.5j*np.einsum("k,kab->ab", vertex, pauli)
            gamma = np.block([[np.zeros((2, 2)), upper],
                              [upper.conj().T, np.zeros((2, 2))]])
            self.hops.append(self.g5 @ (gamma-np.eye(4))/2)
        self.hops = np.asarray(self.hops)
        self.spin = 1j*(self.hops-self.hops.swapaxes(-2, -1).conj())

    def green(self, character):
        # Work on lifted sites with the flat phase gauged out of each local edge.
        four = 2*np.pi*(self.grid/self.n+np.asarray(character)/3)
        momenta = np.concatenate((four, -four.sum(axis=-1, keepdims=True)), axis=-1)
        scalar = (5-139/40)-np.cos(momenta).sum(axis=-1)
        sines = np.sin(momenta)
        h = scalar[..., None, None]*self.g5 + np.einsum("...j,jab->...ab", sines, self.spin)
        norm2 = scalar**2 + ((sines-sines.mean(axis=-1, keepdims=True))**2).sum(axis=-1)
        assert np.min(norm2) > 0
        table = np.fft.ifftn(h/norm2[..., None, None], axes=(0, 1, 2, 3))
        phase = np.exp(2j*np.pi/3*sum(a*d for a, d in zip(character, self.delta)))
        blocks = table[self.delta_mod]*phase[..., None, None]
        matrix = blocks.transpose(0, 2, 1, 3).reshape(self.size, self.size)
        assert np.max(np.abs(matrix-matrix.conj().T)) < 1e-12
        return (matrix+matrix.conj().T)/2

    def defect(self, angles, power):
        changes = np.expm1(1j*power*(self.addresses @ np.asarray(angles)))
        hops = self.hops[self.directions]*changes[:, None, None]
        matrix = np.zeros((self.size, self.size), dtype=complex)
        matrix[self.rows, self.cols] += hops
        matrix[self.cols, self.rows] += hops.conj()
        return matrix


def clock_angles(height):
    base, first, second = ((1-arb(chord)/1734).acos() for chord in (244, 724, 804))
    return (height*(first-base), height*(second-base))


def class_counts(characters, matches):
    classes = {
        tuple(sorted((a, b, tuple(-(x+y) % 3 for x, y in zip(a, b)))))
        for a, b in product(characters, repeat=2)
    }
    assert len(classes) == 1161
    return sorted(row for row in classes if all(a in matches for a in row))


def scan(model, characters, angles, emit):
    defects = {number: [model.defect(tuple(map(float, clocks)), k) for k in POWERS]
               for number, clocks in angles.items()}
    rows = {number: {} for number in angles}
    for character in characters:
        inv = np.linalg.inv(model.green(character))
        inv = (inv+inv.conj().T)/2
        free = np.linalg.eigvalsh(inv)
        assert np.count_nonzero(free < 0) == model.size//2
        for number, changes in defects.items():
            spectra = [np.linalg.eigvalsh(inv+v) for v in changes]
            pair = tuple(int(np.count_nonzero(s < 0))-model.size//2 for s in spectra)
            gaps = [float(np.min(np.abs(s))) for s in spectra]
            rows[number][character] = pair, gaps
            emit({"kind": "float_line", "zero": number, "character": character,
                  "indices_d_u": pair, "schur_gap_estimates_d_u": gaps})
    return rows


def summarize(characters, rows, emit, kind):
    for number, lines in rows.items():
        pairs = {a: result[0] for a, result in lines.items()}
        matches = sorted(a for a, pair in pairs.items() if pair == (3, 3))
        classes = class_counts(characters, matches)
        emit({"kind": kind, "zero": number, "characters": len(pairs),
              "histogram_d_u": sorted(Counter(pairs.values()).items()),
              "characters_with_both_three": matches, "classes_checked": 1161,
              "classes_with_both_three_on_every_line": classes,
              "min_schur_gap_d_u": list(map(min, zip(*(result[1] for result in lines.values()))))})


def scattering_reference(engine, source, green, base, base_error, angles):
    engine.angles = angles
    size = green.nrows()
    inertia, gap = source["BASE"]["prior"]["inertia_gap"](
        engine.ball_defect(base, -2, ZERO)
    )
    strict_gap = gap-base_error
    assert inertia == [size//2]*2 and strict_gap > arb(9)/100
    defect = engine.ball_defect(acb_mat(size, size), -2, ZERO)
    v, g = (np.array(matrix.tolist(), dtype=complex) for matrix in (defect, green))
    trial = np.linalg.solve(np.eye(size)+v@g, v)
    scale = source["SCALE"]
    numerators = tuple(np.rint(scale*component).astype(np.int64)
                       for component in (trial.real, trial.imag))
    assert all(int(abs(part).max()) < 2**53 for part in numerators)
    re, im = numerators
    rounded = acb_mat((re/scale+1j*(im/scale)).tolist())
    residual = source["BASE"]["inf_norm"](defect*(green*rounded)+rounded-defect)
    # (I+VG)^(-1) = I-V(G^(-1)+V)^(-1) at the zero character.
    error = (residual*(1 + source["BASE"]["inf_norm"](defect)*arb(size).sqrt()/strict_gap)).upper()
    assert error < arb(1)/1000
    return numerators, error, strict_gap, residual


def certify(source, characters, angles, emit, representatives_only):
    engine = source["Experiment"]()
    zero_blocks = engine.ball_blocks(ZERO)
    green = engine.ball_green(zero_blocks)
    base, base_error = engine.ball_base(green)
    base_inertia, base_gap = source["BASE"]["prior"]["inertia_gap"](base)
    assert base_gap > base_error and base_inertia == [green.nrows()//2]*2
    anchors = {}
    for number, clocks in angles.items():
        trial, error, gap, residual = scattering_reference(
            engine, source, green, base, base_error, clocks
        )
        anchors[number] = trial, error, source["scaled_row_norm"](trial)
        emit({"kind": "anchor", "zero": number, "character": ZERO, "power": -2,
              "index": 0, "schur_gap_lower": lower_text(gap),
              "inverse_compression_error_upper": upper_text(base_error),
              "scattering_residual_upper": upper_text(residual),
              "scattering_error_upper": upper_text(error)})

    size = green.nrows()
    del green, base
    delta_error = arb(2*size)/source["SCALE"]
    line_bounds = {number: {ZERO: arb(0)} for number in angles}
    for a in (*REPRESENTATIVES, *(a for a in characters if a not in (ZERO, *REPRESENTATIVES))):
        if representatives_only and a not in REPRESENTATIVES:
            break
        # ball_blocks also checks positivity of the free squared symbol at
        # all periodic momenta, including those shifted by this character.
        delta = engine.quantize_difference(engine.ball_blocks(a), zero_blocks)
        delta_norm = source["scaled_row_norm"](delta)
        for number, (trial, trial_error, trial_norm) in anchors.items():
            raw_bound, ratio = source["weighted_product_norm"](delta, trial, size)
            error = (ratio*(delta_error*trial_norm + (delta_norm+delta_error)*trial_error)).upper()
            bound = (raw_bound+error).upper()
            assert bound < 1, (number, a, bound)
            line_bounds[number][a] = bound
            emit({"kind": "certified_line", "zero": number, "character": a, "power": -2,
                  "index": 0, "contraction_upper": upper_text(bound),
                  "contraction_rounding_error_upper": upper_text(error)})

    for number, bounds in line_bounds.items():
        complete = set(bounds) == set(characters)
        assert complete or representatives_only
        classes_certified = class_counts(characters, set(bounds))
        assert len(classes_certified) == (1161 if complete else 4)
        emit({"kind": "proof_summary", "zero": number, "power": -2, "index": 0,
              "characters_certified": len(bounds), "classes_excluded": len(classes_certified),
              "max_contraction_upper": upper_text(max(bounds.values())),
              "full_u_inertia_negative_positive_zero": [171366, 171366, 0]})


def upper_text(value):
    return str(int((value.upper()*10**12).upper().ceil().unique_fmpz())) + "e-12"


def lower_text(value):
    return str(int((value.lower()*10**12).lower().floor().unique_fmpz())) + "e-12"


def main():
    if not __debug__:
        raise SystemExit("Replay requires Python assertions")
    parser = ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--scan", action="store_true", help="floating-point scan only")
    mode.add_argument("--representatives", action="store_true",
                      help="certify only the zero character and the two equal-axis twists")
    args = parser.parse_args()
    ctx.prec = 128
    ctx.threads = 1
    flat, baseline = fixed_sources()
    angles = {number: clock_angles(height) for number, height in heights(baseline).items()}
    characters = flat["CHARACTERS"]
    if args.scan:
        source = run_path(str(ROOT / "ch39-closed-five-link-three-clock38.py"))
        rows = scan(FloatModel(source), characters, angles, baseline["emit"])
        summarize(characters, rows, baseline["emit"], "float_summary")
    else:
        source = run_path(str(ROOT / "ch39-real34-center-color-holonomy.py"))
        certify(source, characters, angles, baseline["emit"], args.representatives)


if __name__ == "__main__":
    main()
