"""Certify both raw-mirror gauge meetings over the complete reference torus."""
from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from itertools import permutations, product
import json
import os
from pathlib import Path
from runpy import run_path
from subprocess import check_output
from tempfile import TemporaryDirectory

for variable in ("BLIS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS",
                 "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[variable] = "1"

from flint import acb, acb_mat, arb, ctx
import numpy as np

PIN = "6edf5566588be9ca9dcd5e777754fe4c7469c9df"
PREFIX = "experiments/ch39-omega-research/replay"
STEM = "ch39-two-target-reference-existence-domain"
PEER = "ch39-two-zero-paired-flow-reference-residual.py"
SPECTRAL_PEER = "ch39-two-zero-one-loop-reference-cancellation.py"
CHARGES = (1, -4, 6, 2, -3)
CLOCKS = (724, 804)
TARGETS = (99596, 4194321)
REFERENCE = 35
RANK_GRID = 16
STEPS = 1024
RECTANGLE = (("-.425", "-.40015"), ("28.06", "28.72"))
DETERMINANT_FLOORS = (550000, 94000, 110000, 24500, 540000)
SIGNED_FACES = ((0, 0, 1), (0, 1, -1), (1, 0, -1), (1, 1, 1))
ORIGIN = (0, 0)


def load_public(repo, scratch, name):
    path = scratch / name
    path.write_bytes(check_output(["git", "-C", str(repo), "show", f"{PIN}:{PREFIX}/{name}"]))
    return run_path(str(path))


def dot(a, b):
    return sum(x*y for x, y in zip(a, b, strict=True))


def interval(a, b):
    return arb(a).union(arb(b))


def hull(sequence):
    values = list(sequence)
    return interval(min(v.lower() for v in values), max(v.upper() for v in values))


def symmetric(x):
    return arb(0, abs(x).upper())


def accumulate(terms, exponent, value):
    terms[exponent] = terms.get(exponent, acb(0)) + value


def multiply(left, right):
    terms = {}
    for (a, b), c in left.items():
        for (d, e), f in right.items():
            accumulate(terms, (a+d, b+e), c*f)
    return terms


@lru_cache(maxsize=40000)
def unit(tick, n):
    # Exact rational turns modulo one. Adjacent closed cells share endpoints.
    return acb(0, 2*arb.pi()*arb(tick % n)/n).exp()


class LightPencil:
    """Static 9-site principal block and its two-variable Schur determinant."""

    def __init__(self, arcs, q):
        static = acb_mat(9, 9)
        for i in range(9):
            static[i, i] = arcs.potential[i]
        bonds = [[{} for _ in range(3)] for _ in range(6)]
        self.clock_edges = []
        for i, j, chord, geometric in arcs.edges:
            if i < 9:
                static[i, i] += 1
            if j >= 9:
                continue
            static[j, j] += 1
            value = -geometric**q
            if chord in CLOCKS:
                assert i < 6 <= j
                value *= arcs.coefficients[chord][q]
                exponent = (1, 0) if chord == CLOCKS[0] else (0, 1)
                bonds[i][j-6][exponent] = value
                self.clock_edges.append((i, j, exponent, value))
            else:
                static[i, j] = value
                static[j, i] = value.conjugate()
                if i < 6 <= j:
                    bonds[i][j-6][ORIGIN] = value
        self.static = static
        rows = Counter(i for i, _, _, _ in self.clock_edges)
        cols = Counter(j for _, j, _, _ in self.clock_edges)
        assert len(self.clock_edges) == 12 and all(abs(c) < 1 for _, _, _, c in self.clock_edges)
        self.motion = arb(max(rows.values())*max(cols.values())).sqrt()*arb.pi()

        first = acb_mat([[static[i, j] for j in range(6)] for i in range(6)])
        inverse = first.inv()
        schur = [[{ORIGIN: static[6+i, 6+j]} for j in range(3)] for i in range(3)]
        for i, j in product(range(3), repeat=2):
            for a, b in product(range(6), repeat=2):
                for (u, v), left in bonds[a][i].items():
                    for (x, y), right in bonds[b][j].items():
                        accumulate(schur[i][j], (x-u, y-v), -left.conjugate()*inverse[a,b]*right)
        terms = {}
        first_det = first.det()
        for perm in permutations(range(3)):
            sign = (-1)**sum(perm[i] > perm[j] for i in range(3) for j in range(i+1, 3))
            term = multiply(multiply(schur[0][perm[0]], schur[1][perm[1]]), schur[2][perm[2]])
            for exponent, value in term.items():
                accumulate(terms, exponent, sign*first_det*value)
        assert terms[ORIGIN].imag.contains(0)
        self.constant = terms[ORIGIN].real
        self.terms = []
        for (a, b), value in sorted(terms.items()):
            if (a, b) > ORIGIN:
                assert value.overlaps(terms[-a, -b].conjugate())
                self.terms.append((a, b, 2*value))
        self.second_remainder = sum(abs(c)*(abs(a)+abs(b))**2
                                    for a, b, c in self.terms)*(arb.pi()**2/2)

    def determinant_cell(self, i, j, n, q):
        """Center value, signed linear terms, and uniform quadratic remainder."""
        value, dx, dy = self.constant, arb(0), arb(0)
        for a, b, c in self.terms:
            z = c*unit(q*(a*(2*i+1)+b*(2*j+1)), 2*n)
            value += z.real
            dx -= a*z.imag
            dy -= b*z.imag
        radius = (abs(dx)+abs(dy))*arb.pi()*abs(q)/n + self.second_remainder*(arb(q)/n)**2
        return value+symmetric(radius)

    def at_center(self, i, j, n):
        matrix = acb_mat(self.static)
        x, y = unit(2*i+1, 2*n), unit(2*j+1, 2*n)
        for a, b, (u, _), coefficient in self.clock_edges:
            matrix[a,b] = coefficient*(x if u else y)
            matrix[b,a] = matrix[a,b].conjugate()
        return matrix

    def rank_bands(self, determinant_floor):
        lower, upper = None, None
        for i, j in product(range(RANK_GRID), repeat=2):
            matrix = self.at_center(i, j, RANK_GRID)
            data = [[complex(matrix[a,b]) for b in range(9)] for a in range(9)]
            eigs, vectors = np.linalg.eigh(np.array(data))
            basis = acb_mat(vectors.tolist())
            dual = basis.conjugate().transpose()
            gram = dual*basis-acb_mat([[int(a == b) for b in range(9)] for a in range(9)])
            values = [arb(float(x)) for x in eigs]
            diagonal = acb_mat([[values[a] if a == b else 0 for b in range(9)] for a in range(9)])
            residue = dual*matrix*basis-diagonal
            gram_error = max(sum(abs(gram[a,b]) for b in range(9)).upper() for a in range(9))
            diag_error = max(sum(abs(residue[a,b]) for b in range(9)).upper() for a in range(9))
            assert gram_error < 1
            error = (diag_error+gram_error*max(abs(x) for x in values))/(1-gram_error)
            assert error < arb("1e-9")
            radius = error+self.motion/RANK_GRID
            lows = [(x-radius).lower() for x in values]
            highs = [(x+radius).upper() for x in values]
            lower = lows if lower is None else [min(a,b) for a,b in zip(lower,lows,strict=True)]
            upper = highs if upper is None else [max(a,b) for a,b in zip(upper,highs,strict=True)]
        # All static ranks are already positive by the pinned spectral comparison.
        product_upper = arb(1)
        for value in upper[1:]:
            product_upper *= value
        lower[0] = max(lower[0], (determinant_floor/product_upper).lower())
        assert lower[0] > arb(".00007")
        assert all(x > 0 for x in lower)
        schur_loss, slope = arb(".00007"), arb("1.001")
        bands = [interval(((a-schur_loss)/slope).lower(), b) for a,b in zip(lower,upper,strict=True)]
        log_loss = -sum(((1-schur_loss/a)/slope).log() for a in lower)/2
        return bands, interval(-log_loss.upper(), 0)


def closed_cover(test, max_depth):
    stack = [(0, 0, 0)]
    counts = Counter()
    margins = None
    while stack:
        i, j, depth = stack.pop()
        proof = test(i, j, 2**depth)
        if proof is not None and all(v > 0 for v in proof):
            counts[depth] += 1
            endpoints = [v.lower() for v in proof]
            margins = endpoints if margins is None else [min(a,b) for a,b in zip(margins,endpoints,strict=True)]
            continue
        if depth == max_depth:
            raise ArithmeticError(f"Unresolved closed cell {(i,j,depth)} with bounds {proof}")
        stack.extend((2*i+a, 2*j+b, depth+1) for a,b in product(range(2), repeat=2))
    area = sum(Fraction(count, 4**depth) for depth,count in counts.items())
    assert area == 1 and margins is not None
    return {"closed_cells": sum(counts.values()), "by_depth": dict(sorted(counts.items())),
            "normalized_area": str(area), "uncovered_area": "0"}, margins


def to_logs(energies):
    return [[value.log()/2-arb(32).log() for value in row] for row in energies]


def face_certificate(seed, model, peer, integrator, reference, bands, targets):
    flow = model.gauge
    p1, p2 = flow.rows
    rows = (tuple(a-arb(".025")*b for a,b in zip(p1,p2,strict=True)), p2)
    rectangle = tuple(tuple(arb(v) for v in faces) for faces in RECTANGLE)
    prepared = []
    for number in TARGETS:
        target = targets[number]
        baseline, _ = model.raw["threshold_table"](flow, reference, target)
        wide, thresholds = model.raw["threshold_table"](flow, bands, target)
        differences = [[a-b for a,b in zip(span,start,strict=True)]
                       for span,start in zip(bands,reference,strict=True)]
        for axis, side, sign in SIGNED_FACES:
            row = rows[axis]
            varying = 1-axis
            parts = 8 if (axis, side) == (0, 1) else 1
            lo, hi = rectangle[varying]
            for k in range(parts):
                inputs = [None, None]
                inputs[axis] = rectangle[axis][side]
                inputs[varying] = interval(lo+(hi-lo)*k/parts, lo+(hi-lo)*(k+1)/parts)
                center = [v.mid() for v in inputs]
                center[axis] = rectangle[axis][side]
                endpoint = seed["validated_endpoint"](integrator, baseline, center, arb(1))
                data = peer["profile"](model, wide, *inputs, STEPS)
                # Ask the public adjoint for its whole 18-event suffix, then
                # apply the actual copy weights to the returned corrections.
                changes, _, ds, dL = peer["adjoint"](
                    flow, row, [[] for _ in CHARGES],
                    [a+b for a,b in zip(bands,target,strict=True)], data)
                beta = [dot(row,b) for b in flow.b]
                w = inputs[0]
                gradient = (0, 5/(1+5*w), -5/(1-5*w), -1/(1-w)-4/(1+4*w), 0)
                dw = dot(gradient, [117*b+sum(v[:9])+12*sum(v[9:]) for b,v in zip(beta,changes,strict=True)])
                reference_rho = [v[:9] for v in changes]
                rho_mid = [hull(v).mid() for v in reference_rho]
                coeff = [a+b for a,b in zip(beta,rho_mid,strict=True)]
                remainder = sum(dot([r-c for r in v], d)
                                for v,c,d in zip(reference_rho,rho_mid,differences,strict=True))
                assert ds > 0
                local = dot(row,endpoint)+(dw,dL)[varying]*(inputs[varying]-center[varying])
                local += interval(-ds.upper(),0)+remainder
                prepared.append({
                    "target": number, "axis": ("w", "L")[axis], "side": ("lower", "upper")[side],
                    "varying_axis_part": [k,parts],
                    "sign": sign, "base": local, "coefficients": coeff, "row": row,
                    "thresholds": thresholds, "inverse_coupling_floor": data[4],
                    "strength_derivative_e12": seed["bounds"](ds),
                })
    return prepared


def replay(repo, scratch):
    peer = load_public(repo, scratch, PEER)
    spectral = load_public(repo, scratch, SPECTRAL_PEER)
    seed, forecast, model = peer["public_model"](repo, scratch)
    assert tuple(model.raw["CHARGES"]) == CHARGES
    arcs = model.arcs
    native = spectral["NativeArcs"]()
    assert all(a.overlaps(b) for a, b in zip(native.potential, arcs.potential, strict=True))
    assert native.weights.keys() == arcs.weights.keys()
    assert all(value.overlaps(arcs.weights[d]) for d, value in native.weights.items())
    for (i, j, d, link), (a, b, c, other) in zip(native.edges, arcs.edges, strict=True):
        assert (i, j, d) == (a, b, c) and link.overlaps(other)
    for d, by_charge in arcs.coefficients.items():
        assert all((native.mirrors[d]**q).real.overlaps(by_charge[q]) for q in CHARGES)
    # Recheck the public comparison of all nine arc ranks with the static block.
    _, _, comparison = native.check_all_phases()
    static = [LightPencil(arcs, q) for q in CHARGES]
    spectral_data = []
    mass_bands = []
    corrections = []
    for pencil, floor in zip(static, DETERMINANT_FLOORS, strict=True):
        cover, margins = closed_cover(
            lambda i,j,n: [pencil.determinant_cell(i,j,n,1)-floor], 12)
        bands, correction = pencil.rank_bands(floor)
        spectral_data.append({
            **cover, "determinant_floor": floor, "margin_e12": seed["bounds"](margins[0])[0],
            "arc_energy_bands_e12": [seed["bounds"](v) for v in bands],
            "log_product_correction_e12": seed["bounds"](correction),
        })
        mass_bands.append(bands)
        corrections.append(correction)
    heights, logs = {}, {}
    for n in (REFERENCE, *TARGETS):
        height, heights[n] = seed["certify_zero"](n, forecast["theta"])
        logs[n] = to_logs(seed["spectra"](model,height))

    rectangle = tuple(interval(*axis) for axis in RECTANGLE)
    assert model.inside_window(rectangle)
    endpoint = run_path(str(scratch/"ch39-raw-mirror-zero-height-entry.py"))["Experiment"]
    integrator = object.__new__(endpoint)
    integrator.gauge, integrator.point = model.gauge, model.point
    a,b,c,d = [arb(v) for v in model.feedback["CKM"]]
    integrator.mixing_ball = acb_mat(model.load("flavour-symmetry-gap")["ckm"](a.sin(),b.sin(),c.sin(),d))
    faces = face_certificate(seed,model,peer,integrator,logs[REFERENCE],to_logs(mass_bands),logs)
    legend = seed["bounds"]
    reference_offsets = [9*arb(32).log()+sum(v) for v in logs[REFERENCE]]

    def check_cell(i,j,n):
        differences = []
        for pencil,q,floor,offset,correction in zip(
                static,CHARGES,DETERMINANT_FLOORS,reference_offsets,corrections,strict=True):
            bound = pencil.determinant_cell(i,j,n,q)
            positivity = max(arb(floor),bound.lower())
            upper = bound.upper()
            assert upper >= positivity
            differences.append(interval(positivity,upper).log()/2-offset+correction)
        return [face["sign"]*(face["base"]+dot(face["coefficients"],differences)) for face in faces]

    cover, margins = closed_cover(check_cell, 13)
    for f,margin in zip(faces,margins,strict=True):
        f["strict_sign_margin_lower_e12"] = legend(margin)[0]
        f["base_e12"] = legend(f.pop("base"))
        f["coefficients_e12"] = [legend(v) for v in f.pop("coefficients")]
        f["row_e12"] = [legend(v) for v in f.pop("row")]
        f["inverse_coupling_floor_e12"] = legend(f.pop("inverse_coupling_floor"))[0]
    axis_margins = [[legend(arb(lo)-orig_lo)[0], legend(orig_hi-arb(hi))[0]]
                    for (lo,hi),(orig_lo,orig_hi) in zip(RECTANGLE,model.true_faces,strict=True)]
    assert all(x > 0 for pair in axis_margins for x in pair)
    # Reproduce the pinned full-window secant determinant check. This extends
    # uniqueness from the inner rectangle to every point of the closed window.
    broad = peer["global_reference"](arcs, CHARGES, model.raw["HEAVY_TEST"])
    uniqueness = peer["evidence"](seed, model, broad, *(logs[n] for n in TARGETS))
    assert uniqueness["maximum_root_count_per_target_per_reference_per_strength"] == 1
    uniqueness_fields = (
        "mean_jacobian_determinant_e12", "root_L_first_minus_second_e12",
        "root_w_second_minus_first_e12", "root_Q_first_over_second_e12",
    )
    return {
        "format": STEM+"/v1", "public_commit": PIN, "strength": [0,1],
        "target_copies": 12, "reference_copies": 1,
        "closed_window": [["-9/20","-2/5"],["12 log(10)","13 log(10)"]],
        "inner_rectangle": RECTANGLE, "closed_window_face_root_distance_lower_e12": axis_margins,
        "reference_cover": cover, "torus_coordinate": "squared clock turns modulo 1",
        "original_torus_lifts_per_cell": 4, "static_determinant_covers_by_charge": dict(zip(CHARGES,spectral_data)),
        "spectral_comparison": comparison, "reference_rank_grid_per_axis": RANK_GRID,
        "flow_steps_per_segment": STEPS, "height_witnesses": heights,
        "faces": faces, "minimum_strict_face_margin_lower_e12": min(
            f["strict_sign_margin_lower_e12"] for f in faces),
        "root_count_each_target_per_reference_per_strength": 1,
        "public_full_window_secant": {k: uniqueness[k] for k in uniqueness_fields},
    }


def main():
    if not __debug__:
        raise SystemExit("Replay requires Python assertions.")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--repository", type=Path, default=Path(__file__).resolve().parents[3])
    parser.add_argument("--scratch", type=Path, default=Path(".cache"))
    args = parser.parse_args()
    ctx.prec, ctx.threads = 160, 1
    with TemporaryDirectory(prefix=STEM+"-", dir=args.scratch) as directory:
        result = replay(args.repository, Path(directory))
    print(json.dumps(result, sort_keys=True, separators=(",",":"), allow_nan=False))


if __name__ == "__main__":
    main()
