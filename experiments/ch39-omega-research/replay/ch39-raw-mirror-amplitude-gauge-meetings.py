"""Replay the fixed thirteen-tower comparison with raw mirror transmission."""

from argparse import ArgumentParser
from collections import Counter
from hashlib import sha256
from fractions import Fraction
import json
import os
from pathlib import Path
from runpy import run_path

for name in ("BLIS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS",
             "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[name] = "1"

from flint import acb, acb_mat, arb, ctx
import numpy as np


ROOT = Path(__file__).resolve().parent
CHARGES = (1, -4, 6, 2, -3)
INDICES = (78596, 91038, 99596)
MIRRORS = {724: (30, 1), 804: (69, 2)}
SOURCES = {
    "uniform-square-three-meeting-energies": "75f4bfc052755a945c8857a3adbca2c692d42a980892cb0a19d38226b36881bb",
    "squared-tower-five-representations": "f861ae447806dc8eb022a3c9002137934c32524bd8a970a9f0c256468356f397",
    "all-strength-gauge-root-continuation": "c62f320033114cf22f5e206c8549b021f40a841f90b170919b1f9b9f4a21dfc7",
}
SCALE = 10**12
HEAVY_TEST = 20000
LOCAL_LIMITS = (("-.414", "-.401"), ("28.16", "28.52"))


def load(name):
    path = ROOT / f"ch39-{name}.py"
    assert sha256(path.read_bytes()).hexdigest() == SOURCES[name], name
    return run_path(str(path))


def emit(record):
    print(json.dumps(record, ensure_ascii=False, sort_keys=True, allow_nan=False), flush=True)


def bounds(values, scale=SCALE):
    return [[int((v*scale).lower().floor().unique_fmpz()),
             int((v*scale).upper().ceil().unique_fmpz())] for v in values]


def mirror_coefficients():
    result = {}
    for chord, (a, b) in MIRRORS.items():
        unit = acb(a, arb(3).sqrt()*b)/arb(a*a+3*b*b).sqrt()
        result[chord] = {q: (unit**q).real for q in CHARGES}
        for q in CHARGES:
            c = result[chord][q]
            assert 0 < c < 1
            assert c.overlaps((unit**(-q)).real)
    return result


class ArcSpectrum:
    def __init__(self, model, inertia):
        self.model = model
        self.edges = model["edges"]
        self.potential = model["V"]
        self.n = len(model["sites"])
        assert self.n == 19
        assert len({(i, j) for i, j, _, _ in self.edges}) == len(self.edges)
        self.weights = {d: model["rho"]*model["theta"](d) for _, _, d, _ in self.edges}
        poles = {d: arb.pi()**2/w for d, w in self.weights.items()}
        self.first_pole = poles[804]
        assert self.first_pole > HEAVY_TEST and all(
            self.first_pole < v for d, v in poles.items() if d != 804)
        self.inertia = inertia
        self.i, self.j, self.chords = np.array([(i, j, d) for i, j, d, _ in self.edges]).T
        self.float_weights = np.array([float(self.weights[d]) for d in self.chords])
        self.float_potential = np.array(self.potential, dtype=float)
        self.coefficients = mirror_coefficients()

    def links(self, height, charge, *, raw):
        squared = {d: z**2 for d, z in self.model["phases"](height).items()}
        assert set(squared) == set(MIRRORS)
        return [(g*squared.get(d, 1))**charge
                * (self.coefficients[d][charge] if raw and d in MIRRORS else 1)
                for _, _, d, g in self.edges]

    def float_levels(self, links):
        transport = np.array(links, dtype=complex)

        def count(energy):
            if energy == 0:
                on = off = np.ones_like(self.float_weights)
            else:
                angle = np.sqrt(energy*self.float_weights)
                on, off = angle/np.tan(angle), angle/np.sin(angle)
            diag = self.float_potential-energy + np.bincount(self.i, on, minlength=self.n)
            diag += np.bincount(self.j, on, minlength=self.n)
            pencil = np.diag(diag).astype(complex)
            pencil[self.i, self.j] = -off*transport
            pencil[self.j, self.i] = pencil[self.i, self.j].conj()
            return np.count_nonzero(np.linalg.eigvalsh(pencil) < 0)

        assert count(0) == 0 and count(16) == count(HEAVY_TEST) == 9
        levels = []
        for rank in range(9):
            lo, hi = 0.0, 16.0
            for _ in range(45):
                mid = (lo+hi)/2
                if count(mid) <= rank:
                    lo = mid
                else:
                    hi = mid
            levels.append((lo+hi)/2)
        return levels

    def count(self, energy, links):
        coeff = {}
        for chord, weight in self.weights.items():
            if energy == 0:
                coeff[chord] = arb(1), arb(1)
            else:
                angle = (energy*weight).sqrt()
                assert 0 < angle < arb.pi()
                off = angle/angle.sin()
                coeff[chord] = off*angle.cos(), off
        pencil = acb_mat(self.n, self.n)
        for i, potential in enumerate(self.potential):
            pencil[i, i] = potential-energy
        for (i, j, chord, _), link in zip(self.edges, links, strict=True):
            on, off = coeff[chord]
            pencil[i, i] += on
            pencil[j, j] += on
            pencil[i, j] = -off*link
            pencil[j, i] = pencil[i, j].conjugate()
        return self.inertia(pencil, [1]*self.n, arb(0))

    def certify_levels(self, links, candidates):
        assert self.count(arb(0), links) == 0
        assert self.count(arb(HEAVY_TEST), links) == 9
        levels = []
        for rank, candidate in enumerate(candidates):
            center = arb(candidate)
            radius = arb("1e-8")
            lo, hi = (center-radius).mid(), (center+radius).mid()
            assert (self.count(lo, links), self.count(hi, links)) == (rank, rank+1), (rank, candidate)
            while hi-lo > arb("2e-12"):
                mid = ((lo+hi)/2).mid()
                if self.count(mid, links) == rank:
                    lo = mid
                else:
                    hi = mid
            level = lo.union(hi)
            assert 0 < level < 16 and (not levels or levels[-1] < level)
            levels.append(level)
        return levels

    def first_pole_modes(self):
        # The two distinct endpoint phases on a pole edge force both trace
        # values to zero. The endpoint flux columns of that pair span C^2.
        pole_edges = [(i, j) for i, j, d, _ in self.edges if d == 804]
        forced = {v for edge in pole_edges for v in edge}
        free = set(range(self.n))-forced
        margins = {i: self.potential[i]-self.first_pole for i in free}
        for i, j, chord, geometric in self.edges:
            if i not in free and j not in free:
                continue
            angle = (self.first_pole*self.weights[chord]).sqrt()
            assert 0 < angle < arb.pi()
            off = angle/angle.sin()
            diag = off*angle.cos()
            radius = off*max(abs(geometric**q).upper() for q in CHARGES)
            for a, b in ((i, j), (j, i)):
                if a in free:
                    margins[a] += diag
                    if b in free:
                        margins[a] -= radius
        margin = min(v.lower() for v in margins.values())
        assert margin > 0
        return {"first_dirichlet_pole_e9": bounds([self.first_pole], 10**9)[0],
                "pole_chord": 804, "doubled_arcs_at_pole": 2*len(pole_edges),
                "zero_trace_vertices": len(forced),
                "remaining_trace_diagonal_dominance_lower": bounds([margin], 1)[0][0],
                "first_pole_eigenvalue_multiplicity_per_charge": 2*len(pole_edges)-len(forced)}


def float_root(gauge, point, mixing, reference, target, strength):
    b0, m0, b, m = (np.array(v, dtype=float) for v in (gauge.b0, gauge.m0, gauge.b, gauge.m))
    c, d = (np.array(gauge.flow["sm"][key], dtype=float) for key in ("C", "D"))
    d *= strength/(32*np.pi**3)
    projection = np.array(gauge.rows, dtype=float)
    unit = np.eye(3)
    initial = np.array([np.diag(q*q) for q in np.array(point["YUKAWA"], dtype=float).reshape(3, 3)],
                       dtype=complex)
    initial[1] = mixing @ initial[1] @ mixing.conj().T
    masses = [np.log(np.array(spectra))/2-np.log(32) for spectra in (reference, target)]

    def endpoint(p):
        w, length = p
        shifts = np.log(np.abs([1, 1+5*w, 1-5*w, (1-w)/(1+4*w), 1]))
        events = sorted((length+entry+shift, species, copies)
                        for table, copies in zip(masses, (1, 12), strict=True)
                        for species, (row, shift) in enumerate(zip(table, shifts, strict=True))
                        for entry in row)
        inverse = np.array(gauge.source, dtype=float)
        flavor = initial.copy()
        beta, matrix = b0.copy(), m0.copy()

        def rate(a, h):
            inv = 1/a
            traces = h.trace(axis1=1, axis2=2).real
            delta = np.array([h[0]-h[1], h[1]-h[0], h[2]])
            common = 3*(traces[0]+traces[1])+traces[2]-4*np.pi*(c@inv)
            left = (1.5*delta+common[:, None, None]*unit) @ h
            return -beta-matrix@inv+d@traces, (left+left.conj().transpose(0, 2, 1))/(16*np.pi**2)

        time = 0.0
        for end, species, copies in [*events, (length, 0, 0)]:
            steps = max(1, int(np.ceil((end-time)/0.25)))
            dt = (end-time)/steps
            for _ in range(steps):
                a1, h1 = rate(inverse, flavor)
                a2, h2 = rate(inverse+dt*a1/2, flavor+dt*h1/2)
                a3, h3 = rate(inverse+dt*a2/2, flavor+dt*h2/2)
                a4, h4 = rate(inverse+dt*a3, flavor+dt*h3)
                inverse += dt*(a1+2*a2+2*a3+a4)/6
                flavor += dt*(h1+2*h2+2*h3+h4)/6
            beta += copies*b[species]
            matrix += copies*m[species]
            time = end
        return projection@inverse, inverse

    p = np.array([-.425, 28.6])
    delta = (np.array([1e-5, 0]), np.array([0, 1e-4]))
    for _ in range(6):
        residual, _ = endpoint(p)
        jac = np.column_stack([(endpoint(p+dp)[0]-residual)/sum(dp) for dp in delta])
        p -= np.linalg.solve(jac, residual)
    residual, a = endpoint(p)
    return {"strength": strength, "parameters": p.tolist(), "residual": residual.tolist(),
            "inverse_alpha": a.tolist(), "energy_1e15_GeV": float(np.exp(p[1])*1e-12),
            "inside_window": bool(-0.45 <= p[0] <= -0.4 and 12*np.log(10) <= p[1] <= 13*np.log(10))}


def threshold_table(gauge, reference, target):
    table = [ref+12*row for ref, row in zip(reference, target, strict=True)]
    assert len(table) == 5 and all(len(row) == 117 for row in table)
    shifts = gauge.flow["mass_shifts"](gauge.window[0])
    times = [entry+shift for row, shift in zip(table, shifts, strict=True) for entry in row]
    high = [gauge.charged["high"]+shift for shift in shifts]
    earliest = min(x.lower() for x in times)
    latest = max(x.upper() for x in times)
    heavy = min(x.lower() for x in high)
    assert earliest > -8 and latest < 0 < heavy
    return table, {"per_charge": [len(row) for row in table],
                   "light_relative_time_e12": bounds([earliest.union(latest)])[0],
                   "heavy_relative_time_lower_e12": bounds([heavy])[0][0]}


def constrain_roots(box, image_for, strength, *, rounds):
    history = []
    for _ in range(rounds):
        image, record = image_for(box, strength)
        history.append(record)
        for axis, (current, mapped) in enumerate(zip(box, image, strict=True)):
            if not current.overlaps(mapped):
                gap = max(current.lower()-mapped.upper(), mapped.lower()-current.upper())
                assert gap > 0
                return None, {"separation_axis": ("w", "L")[axis],
                              "separation_lower_e12": bounds([gap])[0][0],
                              "images": history}
        box = tuple(v.intersection(u) for v, u in zip(box, image, strict=True))
    return box, {"all_roots_e12": bounds(box), "images": history}


def coupling(gauge, feedback, point, table, box, strength):
    pure = gauge.taylor(table, None, *box)
    normalization, _, floor = feedback["normalized_feedback"](
        gauge, point, table, None, box, [], strength)
    a, b, c = [p+strength*f for p, f in zip(pure, normalization, strict=True)]
    common = a.intersection(b).intersection(c)
    assert common > 0
    return {
        "parameters_e12": bounds(box),
        "energy_1e15_GeV_e12": bounds([box[1].exp()/SCALE])[0],
        "inverse_alpha_e12": bounds([common])[0],
        "g_e12": bounds([(4*arb.pi()/common).sqrt()])[0],
        "minimum_inverse_alpha_lower_e12": floor,
    }


def inside_local(box):
    return all(arb(lo) < v < arb(hi) for (lo, hi), v in zip(LOCAL_LIMITS, box, strict=True))


def localize(outer, image_for, strength):
    pending = [(outer, 0)]
    widths = tuple(arb(hi)-arb(lo) for lo, hi in LOCAL_LIMITS)
    retained = []
    visited = excluded = 0
    while pending:
        box, depth = pending.pop()
        visited += 1
        mapped, _ = constrain_roots(box, image_for, strength, rounds=2)
        if mapped is None:
            excluded += 1
            continue
        if inside_local(mapped):
            retained.append(mapped)
            continue
        assert depth < 12, bounds(mapped)
        axis = max(range(2), key=lambda i: mapped[i].rad()/widths[i])
        coordinate = mapped[axis]
        for half in (coordinate.lower().union(coordinate.mid()),
                     coordinate.mid().union(coordinate.upper())):
            child = list(mapped)
            child[axis] = half
            pending.append((tuple(child), depth+1))
    assert retained
    cover = tuple(min(v.lower() for v in axis).union(max(v.upper() for v in axis))
                  for axis in zip(*retained, strict=True))
    assert inside_local(cover)
    return cover, {"visited": visited, "excluded": excluded, "retained": len(retained),
                   "all_roots_e12": bounds(cover)}


def local_certificate(gauge, refined, point, continuation, table, image_for):
    local = tuple(arb(lo).union(arb(hi)) for lo, hi in LOCAL_LIMITS)
    strength = arb(0).union(1)
    jac = gauge.enclosure(table, None, *local, 64)
    inverse = refined["preconditioner"](jac)
    assert inverse is not None
    rows = [tuple(sum(x*y for x, y in zip(row, col, strict=True))
                  for col in zip(*gauge.rows, strict=True)) for row in inverse]
    image, record = image_for(local, strength)
    # Compare against the stated rational faces, independent of ball rounding.
    margins = [[a-int(Fraction(lo)*SCALE), int(Fraction(hi)*SCALE)-b]
               for (lo, hi), (a, b) in zip(LOCAL_LIMITS, bounds(image), strict=True)]
    assert min(v for pair in margins for v in pair) > 0, margins
    assert -arb(9)/20 < local[0] < -arb(2)/5 and 12*gauge.log10 < local[1] < 13*gauge.log10

    profile = continuation["make_profile"](gauge, point, table, None, *local)
    (a, b), (c, d) = [continuation["adjoint_row"](gauge, row, local[0], profile)[0]
                          for row in rows]
    weight = 16
    contraction = max((abs(1-a)+weight*abs(b)).upper(), (abs(1-d)+abs(c)/weight).upper())
    assert contraction < 1, bounds([contraction])
    return {"exact_box": LOCAL_LIMITS, "strict_inward_margins_e12": margins,
            "map": record, "contraction_upper_e12": bounds([contraction])[0][1],
            "parameter_weight_ratio_L_to_w": weight,
            "preconditioned_derivatives_e12": [bounds(row) for row in ((a, b), (c, d))]}


def main():
    if not __debug__:
        raise SystemExit("Replay requires assertions.")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--screen-only", action="store_true")
    args = parser.parse_args()
    ctx.prec, ctx.threads = 160, 1
    control = load("uniform-square-three-meeting-energies")
    zero_replay = load("squared-tower-five-representations")
    replica = control["checked"]("one-doubled-replica-full-feedback")
    free = control["checked"]("free-reference-chiral-gauge")
    refined = control["checked"]("refined-340-gauge")
    feedback = control["checked"]("light-yukawa-full-magnetic-rectangles")
    point = control["checked"]("light-yukawa-magnetic-targets")
    heights = control["checked"]("four-high-magnetic-targets")
    ckm = control["checked"]("flavour-symmetry-gap")["ckm"]
    model = free["same"]["load_model"]()
    gauge = replica["fixed_table_flow"](refined, free)
    feedback["check_inputs"](gauge, point, ckm)
    assert gauge.charged["charges"] == CHARGES and gauge.charged["high"].overlaps(
        arb(HEAVY_TEST).log()/2-arb(32).log())
    native = gauge.charged["equal"]["native"]
    inertia = native["six"]["spectrum"].__globals__["finite"]["negative_inertia"]
    arcs = ArcSpectrum(model, inertia)
    angles = tuple(map(arb, feedback["CKM"]))
    mixing = np.array([[complex(x) for x in row]
                       for row in ckm(*(a.sin() for a in angles[:3]), angles[3])])
    numbers = (35, *INDICES)
    guesses = {n: acb.zeta_zero(n).imag for n in numbers}
    floating = {n: [arcs.float_levels(arcs.links(guesses[n], q, raw=True))
                    for q in CHARGES] for n in numbers}
    emit({"stage": "float_thresholds", "charge_order": CHARGES,
          "per_tower_eigenvalues": floating})
    roots = {n: [float_root(gauge, point, mixing, floating[35], floating[n], s)
                 for s in (0, 0.5, 1)] for n in INDICES}
    emit({"stage": "float_roots", "targets": roots})
    if args.screen_only:
        return
    continuation = load("all-strength-gauge-root-continuation")
    heights_by_index, levels = {}, {}
    emit({"stage": "arc", "engine": "Arb/FLINT", "precision_bits": 160,
          "coefficients_e12": {d: bounds(row.values()) for d, row in arcs.coefficients.items()},
          "edges_per_chord": dict(Counter(arcs.chords.tolist())),
          "first_pole": arcs.first_pole_modes(),
          "heavy_probe_energy": HEAVY_TEST})
    for n in numbers:
        height, zero_record = zero_replay["height_certificate"](n, heights["hardy_z"])
        heights_by_index[n] = height
        spectrum = [arcs.certify_levels(arcs.links(height, q, raw=True), candidates)
                    for q, candidates in zip(CHARGES, floating[n], strict=True)]
        levels[n] = [[v.log()/2-arb(32).log() for v in row] for row in spectrum]
        assert max(v.rad() for row in levels[n] for v in row) < arb("1e-9")
        emit({"stage": "zero_and_spectrum", "index": n, "zero": zero_record,
              "inertia_at_0_and_20000": [[0, 9]]*5,
              "light_eigenvalues_e12": [bounds(row) for row in spectrum],
              "log_mass_e12": [bounds(row) for row in levels[n]]})

    control_reference = control["doubled_spectra"](model, gauge, heights_by_index[35])
    strength = arb(0).union(1)
    for entry in control["BOXES"]:
        n = entry[0]
        table, threshold_proof = threshold_table(gauge, levels[35], levels[n])

        def image_for(box, t):
            return feedback["parameter_image"](gauge, refined, point, table, None, None, box, t)

        outer, coverage = constrain_roots(gauge.window, image_for, strength, rounds=5)
        report = {"stage": "raw_gauge", "index": n, "strength_interval": [0, 1],
                  "thresholds": threshold_proof, "closed_window": coverage}
        if outer is None:
            report["count_per_strength"] = 0
        else:
            outer, localization = localize(outer, image_for, strength)
            report["closed_window"]["localization"] = localization
            report["local_certificate"] = local_certificate(
                gauge, refined, point, continuation, table, image_for)
            endpoint, history = constrain_roots(outer, image_for, arb(1), rounds=4)
            assert endpoint is not None
            report.update(count_per_strength=1, all_strengths=coupling(
                gauge, feedback, point, table, outer, strength), full_feedback=coupling(
                gauge, feedback, point, table, endpoint, arb(1)), full_feedback_refinement=history)
        emit(report)
        original = control["evaluate"](*entry, control_reference, model, gauge, refined,
                                       feedback, point, replica, heights)
        comparison = {"stage": "comparison", "index": n, "normalized": original}
        if outer is not None:
            lo, hi = report["full_feedback"]["energy_1e15_GeV_e12"]
            original_lo, original_hi = original["energy_in_1e15_GeV_e12"]
            assert hi < original_lo
            comparison["normalized_minus_raw_energy_1e15_GeV_e12"] = [original_lo-hi, original_hi-lo]
            comparison["raw_over_normalized_energy_e12"] = bounds(
                [arb(lo).union(hi)/arb(original_lo).union(original_hi)])[0]
        emit(comparison)


if __name__ == "__main__":
    main()
