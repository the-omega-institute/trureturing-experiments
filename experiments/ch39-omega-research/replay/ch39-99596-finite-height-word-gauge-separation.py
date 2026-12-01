"""Replay integer height words for the original raw-mirror gauge model."""

from fractions import Fraction
from functools import lru_cache
from hashlib import sha256
from pathlib import Path
from runpy import run_path

ROOT = Path(__file__).resolve().parent
CENTER, REFERENCE = 99596, 35
SOURCES = {
    "raw-mirror-neighboring-zeros-and-primes": "4dbecc124ea4d3a7ca9f0abe692356d118728a3252d90d942cf28f209b23149d",
    "raw-mirror-gauge-density-at-99596": "131c493679be65f80b275ce64375897588751684494d41b3860665d4e9c96382",
}


def load(name):
    path = ROOT / f"ch39-{name}.py"
    assert sha256(path.read_bytes()).hexdigest() == SOURCES[name], name
    return run_path(str(path))


comparison = load("raw-mirror-neighboring-zeros-and-primes")
from flint import acb, acb_mat, arb, ctx, fmpz
import numpy as np


def interval(lo, hi):
    return arb(lo.numerator)/lo.denominator if lo == hi else interval(lo, lo).union(interval(hi, hi))


def height_inputs(checked, raw):
    reps = raw["load"]("squared-tower-five-representations")
    hardy = checked("four-high-magnetic-targets")["hardy_z"]
    density = load("raw-mirror-gauge-density-at-99596")
    heights, records = {}, {}
    for n in (CENTER, REFERENCE):
        heights[n], records[n] = reps["height_certificate"](n, hardy)
        record = records[n]
        assert (record["cut_ticks"], record["counts"], record["hardy_z_signs"]) == density["ZERO_GUARDS"][n]
    secant = run_path(str(comparison["checked_path"]("catalog-prime-secant-gauge-count")))
    comparison["checked_path"]("prime-sum-third-thousand-forecast")
    with ctx.workprec(256):
        secant["init_heights"]()
        smooth = secant["midpoint"](CENTER)
        log_t = arb(65536).log()
        cutoff = (log_t/log_t.log()**2).exp()
        assert 65536 < smooth < 131072 and 6 < cutoff < 7
        primes = [p for p in range(2, int(cutoff.floor().unique_fmpz())+1) if fmpz(p).is_prime()]
        assert primes == [2, 3, 5]
        derivative = (acb(arb(1)/4, smooth/2).digamma().real-arb.pi().log())/2
        assert derivative > 0
        prime = smooth + sum((smooth*log_p).sin()*weight
                             for log_p, weight in map(secant["weight"], primes))/derivative
    return dict(actual=heights[CENTER], smooth=smooth, prime=prime,
                reference=heights[REFERENCE]), records, cutoff


def word(height, bits):
    return int((2**bits*height+arb(1)/2).floor().unique_fmpz())


def cell(integer, bits):
    return Fraction(2*integer-1, 2**(bits+1)), Fraction(2*integer+1, 2**(bits+1))


class Experiment:
    def __init__(self):
        ctx.prec, ctx.threads = 160, 1
        raw = run_path(str(comparison["checked_path"]("raw-mirror-amplitude-gauge-meetings")))
        checked = raw["load"]("uniform-square-three-meeting-energies")["checked"]
        refined = checked("refined-340-gauge")
        free = checked("free-reference-chiral-gauge")
        feedback = checked("light-yukawa-full-magnetic-rectangles")
        point = checked("light-yukawa-magnetic-targets")
        gauge = checked("one-doubled-replica-full-feedback")["fixed_table_flow"](refined, free)
        feedback["check_inputs"](gauge, point, checked("flavour-symmetry-gap")["ckm"])
        model = free["same"]["load_model"]()
        native = gauge.charged["equal"]["native"]
        inertia = native["six"]["spectrum"].__globals__["finite"]["negative_inertia"]
        self.arcs = raw["ArcSpectrum"](model, inertia)
        self.slopes = {d: model["theta"](d)-model["theta"](244) for d in raw["MIRRORS"]}
        self.raw, self.gauge, self.refined, self.feedback, self.point = raw, gauge, refined, feedback, point
        self.heights, self.zeros, self.cutoff = height_inputs(checked, raw)
        assert gauge.charged["charges"] == raw["CHARGES"]
        assert gauge.charged["high"].overlaps(arb(raw["HEAVY_TEST"]).log()/2-arb(32).log())

    def pencil_count(self, energy, charge, center_links, height_delta):
        """Prove inertia of the height-dependent pencil by two definite subspaces."""
        arcs = self.arcs
        center = acb_mat(arcs.n, arcs.n)
        gradient = acb_mat(arcs.n, arcs.n)
        off = {}
        on = {}
        for chord, weight in arcs.weights.items():
            arg = (energy*weight).sqrt()
            assert 0 < arg < arb.pi()
            off[chord] = arg/arg.sin()
            on[chord] = off[chord]*arg.cos()
        for i, v in enumerate(arcs.potential):
            center[i,i] = v-energy
        remainder = [arb(0)]*arcs.n
        for (i,j,d,_), link in zip(arcs.edges, center_links, strict=True):
            x = -off[d]*link
            center[i,i] += on[d]
            center[j,j] += on[d]
            center[i,j], center[j,i] = x, x.conjugate()
            if d in self.slopes:
                rate = 2*charge*self.slopes[d]
                dx = x*acb(0, rate)
                gradient[i,j], gradient[j,i] = dx, dx.conjugate()
                error = abs(x)*(rate*height_delta).abs_upper()**2/2
                remainder[i] += error
                remainder[j] += error
        error = max(v.upper() for v in remainder)
        eigenvalues, vectors = np.linalg.eigh(
            np.array([[complex(center[i,j]) for j in range(arcs.n)] for i in range(arcs.n)]))
        negative = int(np.count_nonzero(eigenvalues < 0))
        if np.any(eigenvalues == 0):
            return None
        scaled = vectors / np.sqrt(np.abs(eigenvalues))
        for start, stop, sign in ((0, negative, -1), (negative, arcs.n, 1)):
            if start == stop:
                continue
            basis = acb_mat([[acb(complex(v)) for v in row] for row in scaled[:,start:stop]])
            adjoint = basis.conjugate().transpose()
            base = adjoint*center*basis
            slope = adjoint*gradient*basis
            gram = adjoint*basis
            # Each entry of B*R B is bounded by ||R|| times the two column norms.
            norms = [gram[i,i].real.upper().sqrt() for i in range(stop-start)]
            for i, col_norm in enumerate(norms):
                diagonal = sign*(base[i,i]+slope[i,i]*height_delta).real - error*col_norm**2
                off_sum = sum(abs(base[i,j]+slope[i,j]*height_delta)+error*col_norm*norm
                              for j,norm in enumerate(norms) if i != j)
                if not diagonal > off_sum:
                    return None
        return negative

    @lru_cache(maxsize=None)
    def spectra(self, height_ends):
        height = interval(*height_ends)
        height_delta = height-height.mid()
        levels, records = [], []
        for charge in self.raw["CHARGES"]:
            center = self.arcs.links(height.mid(), charge, raw=True)
            links = self.arcs.links(height, charge, raw=True)
            inertia = [self.arcs.count(arb(e), links) for e in (0, self.raw["HEAVY_TEST"])]
            assert inertia == [0, 9], (charge, inertia)
            candidates = self.arcs.float_levels(center)

            def probe(rank, candidate, side):
                # Each side may bracket a cluster. Count bounds still isolate
                # the specified ordered rank, including at a coincidence.
                radius = max(float(height.rad())/16, 1e-6)
                for _ in range(17):
                    trial = candidate+side*radius
                    if 0 < trial < 16:
                        count = self.pencil_count(arb(trial), charge, center, height_delta)
                        if count is not None and (count <= rank if side < 0 else count > rank):
                            return trial, count
                    radius *= 2
                raise ArithmeticError(f"Missing spectral probe for {height_ends}, {charge}, {rank+1}, {side}")

            row, probes = [], []
            for rank, candidate in enumerate(candidates):
                left, below = probe(rank, candidate, -1)
                right, above = probe(rank, candidate, 1)
                level = arb(left).union(right)
                assert 0 < level < 16
                row.append(level)
                probes.append({"energy": [str(Fraction(left)), str(Fraction(right))],
                               "negative_inertia": [below, above]})
            logs = [energy.log()/2-arb(32).log() for energy in row]
            levels.append(logs)
            records.append({"charge": charge, "negative_inertia_at_0_and_20000": inertia,
                            "light_squared_levels_e12": self.raw["bounds"](row),
                            "log_mass_e12": self.raw["bounds"](logs),
                            "inertia_probes_by_ordered_rank": probes})
        return levels, records

    def angles(self, ends):
        return {d: self.raw["bounds"]([interval(*ends)*v])[0] for d,v in self.slopes.items()}

    def prove(self, height, ref, expected, strength_ends, reference_pieces=1):
        target, target_spectra = self.spectra(height)
        reference_tiles = [self.spectra(tile) for tile in subdivide(ref, reference_pieces)]
        reference = [
            [min(v.lower() for v in same_rank).union(max(v.upper() for v in same_rank))
             for same_rank in zip(*same_charge, strict=True)]
            for same_charge in zip(*(masses for masses, _ in reference_tiles), strict=True)
        ]
        table, thresholds = self.raw["threshold_table"](self.gauge, reference, target)
        heavy_floor = arb(self.raw["HEAVY_TEST"]).log()/2 - arb(32).log()
        shifts = self.gauge.flow["mass_shifts"](self.gauge.window[0])
        assert all(heavy_floor+shift > 0 for shift in shifts)
        strength = interval(*strength_ends)

        def image_for(box, t):
            return self.feedback["parameter_image"](
                self.gauge, self.refined, self.point, table, None, None, box, t)

        box = self.gauge.window
        if expected:
            local = self.local_box(target, reference, strength, digitized=reference_pieces > 1)
            image, record = image_for(tuple(interval(*axes) for axes in local), strength)
            margins = [[a-int(lo*10**12), int(hi*10**12)-b]
                       for (lo,hi),(a,b) in zip(local, self.raw["bounds"](image), strict=True)]
            if min(v for pair in margins for v in pair) <= 0:
                raise ArithmeticError(f"Brouwer face test failed {margins}")
            proof = {"exact_parameter_box": [[str(lo),str(hi)] for lo,hi in local],
                     "inward_margins_e12": margins, "image": record}
        else:
            remaining, proof = self.raw["constrain_roots"](box, image_for, strength, rounds=12)
            if remaining is not None:
                raise ArithmeticError(f"Necessary images did not separate {proof['all_roots_e12']}")
            assert proof["separation_lower_e12"] > 0
        return {"root_exists": expected, "target_height": list(map(str,height)),
                "reference_height": list(map(str,ref)), "strength": list(map(str,strength_ends)),
                "target_angles_unwrapped_rad_e12": self.angles(height),
                "target_spectra": target_spectra, "reference_spectral_tiles": reference_pieces,
                "thresholds": thresholds, "parameter_proof": proof}


    def local_box(self, target, reference, strength, *, digitized):
        # Select a rational trial box by a cheap numerical pure-flow solve.
        # The ensuing Arb test is the only test that accepts an existence box.
        target, reference = (
            np.array([[[float(v.mid()) for v in row] for row in table]])
            for table in (target, reference)
        )

        def residual(p):
            return self.gauge.approximate(target, reference, *p.reshape(2, 1))[0]

        p = np.array([-.406, 28.33])
        step = np.eye(2)*[1e-5, 1e-4]
        for _ in range(3):
            value = residual(p)
            jacobian = np.column_stack([(residual(p+d)-value)/sum(d) for d in step])
            p -= np.linalg.solve(jacobian, value)
        p += float(strength.mid())*np.array([.00058, -.0112])
        center = [Fraction(int(round(v*10**6)), 10**6) for v in p]
        w, length = center
        w_radius = Fraction(27 if digitized else 22, 10000)
        length_radius = Fraction(43, 1000)
        local = [(w-w_radius, min(w+w_radius, Fraction("-0.400000001"))),
                 (length-length_radius, length+length_radius)]
        assert -Fraction(9,20) < local[0][0] < local[0][1] < -Fraction(2,5)
        assert 12*self.gauge.log10 < interval(*local[1]) < 13*self.gauge.log10
        return local


def subdivide(ends, count):
    lo, hi = ends
    cuts = [lo+(hi-lo)*i/count for i in range(count+1)]
    return list(zip(cuts, cuts[1:]))


def cover(experiment, interval_to_cover, refs, positive, strength, emit, group, reference_pieces=1):
    pending = [(tile, 5) for tile in reversed(subdivide(interval_to_cover, 32))]
    result = []
    while pending:
        tile, depth = pending.pop()
        try:
            proof = experiment.prove(tile, refs, positive, strength, reference_pieces)
        except (AssertionError, ArithmeticError) as error:
            if depth == 10:
                raise ArithmeticError(f"Unresolved {group}: {tile} at reference {refs}") from error
            pending.extend((child, depth+1) for child in reversed(subdivide(tile, 2)))
            continue
        result.append(proof)
        emit({"stage": "cover_leaf", "group": group, **proof})
    pieces = [tuple(map(Fraction, part["target_height"])) for part in result]
    assert pieces[0][0] == interval_to_cover[0] and pieces[-1][1] == interval_to_cover[1]
    assert all(left[1] == right[0] for left, right in zip(pieces, pieces[1:]))
    if positive:
        margin = min(v for part in result for pair in part["parameter_proof"]["inward_margins_e12"]
                     for v in pair)
    else:
        margin = min(part["parameter_proof"]["separation_lower_e12"] for part in result)
    assert margin > 0
    return {"target_segments": len(result), "strict_margin_lower_e12": margin}


def main():
    e = Experiment()
    emit, bounds = e.raw["emit"], e.raw["bounds"]
    fixed = tuple(Fraction(k,2**24) for k in e.zeros[REFERENCE]["cut_ticks"])
    words = [{mode: word(h, b) for mode, h in e.heights.items()} for b in range(5)]
    target = {mode: cell(words[4][mode], 4) for mode in comparison["MODES"]}
    assert words[4]["actual"] != words[4]["smooth"] == words[4]["prime"]
    assert arb("0.09075013891336") < e.heights["actual"]-e.heights["smooth"] < arb("0.09075013891338")
    assert arb("-0.00765945898210") < e.heights["prime"]-e.heights["smooth"] < arb("-0.00765945898208")
    strength = (Fraction(0), Fraction(1))
    emit({"stage": "inputs", "height_bounds_e12": {mode: bounds([h])[0] for mode,h in e.heights.items()},
          "height_offsets_e12": bounds([e.heights[key]-e.heights["smooth"] for key in ("actual","prime")]),
          "word_rows_b0_to_b4": words, "zero_certificates": e.zeros,
          "reference_guard": list(map(str, fixed)), "prime_cutoff_e12": bounds([e.cutoff])[0],
          "parameter_window_exact": ["[-9/20,-2/5]", "[12 log 10,13 log 10]"],
          "parameter_window_outward_e12": bounds(e.gauge.window),
          "mirror_coefficients_e12": {d: bounds(row.values()) for d,row in e.arcs.coefficients.items()},
          "slopes_radians_e12": {d: bounds([v])[0] for d,v in e.slopes.items()},
          "first_dirichlet_pole_lower_e12": bounds([e.arcs.first_pole])[0][0],
          "sha256": SOURCES})
    emit({"stage": "fixed_reference_spectra", "reference_height": list(map(str,fixed)),
          "angles_unwrapped_rad_e12": e.angles(fixed), "spectra": e.spectra(fixed)[1]})
    witness_cell = cell(words[3]["actual"], 3)
    witnesses = [(Fraction("74650.438"), False), (Fraction("74650.49"), True)]
    for height, expected in witnesses:
        assert witness_cell[0] < height < witness_cell[1]
        assert word(interval(height,height),3) == words[3]["actual"]
        emit({"stage": "b3_strict_witness",
              **e.prove((height,height), fixed, expected, strength)})
    for b in range(3):
        assert words[b]["actual"] == words[b]["smooth"] == words[b]["prime"]
        assert all(word(interval(h,h),b) == words[b]["actual"] for h,_ in witnesses)
    summary = {}
    for mode, positive in (("actual", True), ("smooth_and_prime", False)):
        cell_ends = target["actual" if positive else "smooth"]
        summary[mode] = cover(e, cell_ends, fixed, positive, strength, emit, mode)
    emit({"stage": "fixed_summary", "minimum_b": 4, "strength": [0,1], "cover": summary})

    digitized = cell(words[4]["reference"], 4)
    assert digitized[0] < fixed[0] < fixed[1] < digitized[1]
    reference_tiles = subdivide(digitized, 16)
    assert reference_tiles[0][0] == digitized[0] and reference_tiles[-1][1] == digitized[1]
    assert all(left[1] == right[0] for left, right in zip(reference_tiles, reference_tiles[1:]))
    for tile in reference_tiles:
        emit({"stage": "word_reference_spectra", "reference_height": list(map(str,tile)),
              "angles_unwrapped_rad_e12": e.angles(tile), "spectra": e.spectra(tile)[1]})
    summary = {
        "actual": [cover(e, target["actual"], ref, True, strength, emit,
                         f"word_actual_{i+1}", reference_pieces=4)
                   for i, ref in enumerate(subdivide(digitized, 4))],
        "smooth_and_prime": cover(e, target["smooth"], digitized, False, strength, emit,
                                  "word_smooth_and_prime", reference_pieces=16),
    }
    emit({"stage": "word_reference_summary", "minimum_b": 4, "strength": [0, 1],
          "reference_height": list(map(str, digitized)), "cover": summary})


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Replay requires assertions.")
    main()
