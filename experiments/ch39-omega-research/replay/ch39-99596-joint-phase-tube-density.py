"""Certify a positive-area raw-mirror crossing region at fixed actual reference 35."""

from collections import Counter, defaultdict
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
from runpy import run_path
import os
import sys

for variable in ("BLIS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS",
                 "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[variable] = "1"
sys.dont_write_bytecode = True

from flint import acb, acb_mat, arb, ctx
import numpy as np


ROOT = Path(__file__).resolve().parent
COMMIT = "c174b03b1c2f1867a9133181c8a1d6aec83cf72c"
SOURCES = {
    "ch39-99596-whole-height-magnetic-gap.py": "ee12db625011a1b0be1aa2aa190ad88d3efaf1e2657154c95cefbefd512819cf",
    "ch39-99596-whole-height-magnetic-gap.md": "b652b2d9792ed5198848b6b30314722817bdccf16e013adce998e702ea8ad464",
    "ch39-raw-mirror-gauge-density-at-99596.py": "131c493679be65f80b275ce64375897588751684494d41b3860665d4e9c96382",
    "ch39-raw-mirror-gauge-density-at-99596.md": "46c9f4f83babe82dc215daf5a5dc104f6f266a9b0f4dd5bbc5cc4e9cd57b4171",
    "ch39-raw-mirror-zero-height-entry.md": "e2524d6c7ceec992a95b2f88d45c239514bc197f0dbcebdcb3fe06b1bb4a89d5",
    "ch39-six-magnetic-box-frequency.md": "de3cc5336eaeef2f8443e80aef6c3f33a46272d40d319ece6e26c9782579cf84",
    "ch39-dilated-zero-phase-independence.md": "0ce557a438eed6721e33bbbd47111fbff5c41fc5a6c737174e93345657d45bd2",
}
LEFT = Fraction("0.251469")
RIGHT = Fraction("0.252956")
SLOPE = Fraction(11351, 10000)
ANCHOR = Fraction("0.743079600")
WIDTH = Fraction(19, 2**22)
CHORDS = (724, 804)
TICKS = 10**12


def ball(value):
    return arb(value.numerator)/value.denominator


def interval(left, right):
    return ball(left).union(ball(right))


def axis(x):
    return ANCHOR+SLOPE*(x-Fraction(1, 4))


def lower_ticks(value):
    return int((value*TICKS).lower().floor().unique_fmpz())


def upper_ticks(value):
    return int((value*TICKS).upper().ceil().unique_fmpz())


def height_geometry(gap, density):
    smooth, drift, omega = gap["height_path"](ROOT)
    turns = [w/(2*arb.pi()) for w in omega]
    lifts = [int((smooth*w).floor().unique_fmpz()) for w in turns]
    start = [smooth*w-k for w, k in zip(turns, lifts, strict=True)]
    speeds = [drift*w for w in turns]
    assert all(0 < x and x+v < 1 and v > 0 for x, v in zip(start, speeds, strict=True))
    parameters, deviations = [], []
    for x in (LEFT, RIGHT):
        s = (ball(x)-start[0])/speeds[0]
        assert arb(3)/4 < s < 1
        parameters.append(s)
        deviations.append(ball(axis(x))-(start[1]+s*speeds[1]))
    assert parameters[0] < parameters[1]
    drift_error = max(abs(d).upper() for d in deviations)
    assert drift_error < ball(WIDTH)
    assert ball(WIDTH)+drift_error < arb(5)/2**20
    assert 0 < LEFT < RIGHT < 1 and 0 < axis(LEFT)-WIDTH < axis(RIGHT)+WIDTH < 1

    old = density["BOXES"][99596]
    divisor = density["DIVISOR"]
    assert RIGHT < Fraction(old[0][0], divisor)
    old_area = Fraction((old[0][1]-old[0][0])*(old[1][1]-old[1][0]), divisor**2)
    assert old_area == Fraction(9, 2**48)
    area = (RIGHT-LEFT)*2*WIDTH
    gap["emit"]("geometry", x_interval=[str(LEFT), str(RIGHT)],
                y_at_x_quarter=str(ANCHOR), slope=str(SLOPE), vertical_half_width=str(WIDTH),
                orbit_s_e12=[[lower_ticks(s), upper_ticks(s)] for s in parameters], line_error_upper_e12=upper_ticks(drift_error),
                phase_lifts=lifts, area=str(area), old_box=old, old_box_denominator=divisor,
                old_box_area=str(old_area), disjoint_from_old_box=True)
    return (smooth, drift, omega), area, old_area


class GaugeReplay:
    def __init__(self, density):
        self.raw = raw = density["load"]("raw-mirror-amplitude-gauge-meetings")
        control = raw["load"]("uniform-square-three-meeting-energies")["checked"]
        reps = raw["load"]("squared-tower-five-representations")
        self.refined = control("refined-340-gauge")
        self.feedback = control("light-yukawa-full-magnetic-rectangles")
        self.point = control("light-yukawa-magnetic-targets")
        free = control("free-reference-chiral-gauge")
        self.gauge = control("one-doubled-replica-full-feedback")["fixed_table_flow"](
            self.refined, free)
        self.feedback["check_inputs"](self.gauge, self.point, control("flavour-symmetry-gap")["ckm"])
        assert self.gauge.charged["charges"] == raw["CHARGES"]
        assert self.gauge.charged["high"].overlaps(arb(raw["HEAVY_TEST"]).log()/2-arb(32).log())
        native = self.gauge.charged["equal"]["native"]
        inertia = native["six"]["spectrum"].__globals__["finite"]["negative_inertia"]
        self.arcs = raw["ArcSpectrum"](free["same"]["load_model"](), inertia)
        reference, guard = reps["height_certificate"](35, control("four-high-magnetic-targets")["hardy_z"])
        assert (guard["cut_ticks"], guard["counts"], guard["hardy_z_signs"]) == density["ZERO_GUARDS"][35]
        self.reference = []
        self.reference_spectra = []
        for q in raw["CHARGES"]:
            links = self.arcs.links(reference, q, raw=True)
            levels = self.arcs.certify_levels(links, self.arcs.float_levels(links))
            self.reference_spectra.append(raw["bounds"](levels))
            self.reference.append([v.log()/2-arb(32).log() for v in levels])
        raw["emit"]({"stage": "reference", "zero": guard, "charge_order": raw["CHARGES"],
                     "light_energies_e12": self.reference_spectra,
                     "first_dirichlet_pole_e12": raw["bounds"]([self.arcs.first_pole])[0]})

    def links(self, x, y, charge):
        phases = {d: acb(0, 4*arb.pi()*v).exp() for d, v in zip(CHORDS, (x, y), strict=True)}
        return [(g*phases[d])**charge*self.arcs.coefficients[d][charge] if d in phases else g**charge
                for _, _, d, g in self.arcs.edges]

    def count_tile(self, energy, links, charge, dx, dy):
        """Prove ordered inertia with a first-order pencil and a uniform remainder."""
        arcs = self.arcs
        size = arcs.n
        center = acb_mat(size, size)
        along = acb_mat(size, size)
        across = acb_mat(size, size)
        coefficients = {}
        for chord, weight in arcs.weights.items():
            angle = (energy*weight).sqrt()
            assert 0 < angle < arb.pi()
            gain = angle/angle.sin()
            coefficients[chord] = gain*angle.cos(), gain
        for i, v in enumerate(arcs.potential):
            center[i, i] = v-energy
        remainder = [arb(0) for _ in range(size)]
        rate = 4*arb.pi()*charge
        phase_motion = (rate*ball(SLOPE), rate)
        for (i, j, d, _), link in zip(arcs.edges, links, strict=True):
            on, off = coefficients[d]
            center[i, i] += on
            center[j, j] += on
            edge = -off*link
            center[i, j], center[j, i] = edge, edge.conjugate()
            if d in CHORDS:
                speed = rate if d == 724 else phase_motion[0]
                transverse = 0 if d == 724 else phase_motion[1]
                for matrix, velocity in ((along, speed), (across, transverse)):
                    value = edge*acb(0, velocity)
                    matrix[i, j], matrix[j, i] = value, value.conjugate()
                error = abs(edge)*(speed*dx+transverse*dy).abs_upper()**2/2
                remainder[i] += error
                remainder[j] += error
        error = max(v.upper() for v in remainder)
        values, vectors = np.linalg.eigh(np.array(center.tolist(), dtype=complex))
        if np.any(values == 0):
            return None
        negative = int(np.count_nonzero(values < 0))
        scaled = vectors/np.sqrt(abs(values))
        for start, stop, sign in ((0, negative, -1), (negative, size, 1)):
            if start == stop:
                continue
            basis = acb_mat(scaled[:, start:stop].tolist())
            adjoint = basis.conjugate().transpose()
            base = adjoint*center*basis
            tangent = adjoint*along*basis
            transverse = adjoint*across*basis
            gram = adjoint*basis
            norms = [gram[i, i].real.upper().sqrt() for i in range(stop-start)]
            for i, norm in enumerate(norms):
                diagonal = sign*(base[i, i]+tangent[i, i]*dx+transverse[i, i]*dy).real-error*norm**2
                off_sum = sum(abs(base[i, j]+tangent[i, j]*dx+transverse[i, j]*dy)+error*norm*other
                              for j, other in enumerate(norms) if j != i)
                if not diagonal > off_sum:
                    return None
        return negative

    def tile_spectra(self, left, right):
        mid = (left+right)/2
        dx = interval(left-mid, right-mid)
        dy = interval(-WIDTH, WIDTH)
        x = ball(mid)
        y = ball(axis(mid))
        tables, proofs = [], []
        for q in self.raw["CHARGES"]:
            links = self.links(x, y, q)
            wide = self.links(x+dx, y+ball(SLOPE)*dx+dy, q)
            inertia = [self.arcs.count(arb(e), wide) for e in (0, self.raw["HEAVY_TEST"])]
            assert inertia == [0, 9]
            levels, probes = [], []
            for rank, candidate in enumerate(self.arcs.float_levels(links)):
                ends, counts = [], []
                for side in (-1, 1):
                    radius = 2e-6
                    for _ in range(17):
                        trial = candidate+side*radius
                        if 0 < trial < 16:
                            count = self.count_tile(arb(trial), links, q, dx, dy)
                            if count is not None and (count <= rank if side < 0 else count > rank):
                                ends.append(Fraction(trial))
                                counts.append(count)
                                break
                        radius *= 2
                    else:
                        raise ArithmeticError(f"Uncertified arc probe: {left}, {right}, {q}, {rank+1}, {side}")
                level = interval(*ends)
                assert 0 < level < 16
                levels.append(level)
                probes.append({"energy": list(map(str, ends)), "negative_inertia": counts})
            tables.append([e.log()/2-arb(32).log() for e in levels])
            proofs.append({"charge": q, "edge_probe_inertia": inertia,
                           "light_energies_e12": self.raw["bounds"](levels),
                           "rank_probes": probes})
        return tables, proofs

    def prove(self, left, right):
        target, spectra = self.tile_spectra(left, right)
        table, thresholds = self.raw["threshold_table"](self.gauge, self.reference, target)
        heavy = arb(self.raw["HEAVY_TEST"]).log()/2-arb(32).log()
        assert all(heavy+shift > 0 for shift in self.gauge.flow["mass_shifts"](self.gauge.window[0]))
        target_mid, reference_mid = (np.array([[[float(v.mid()) for v in row] for row in dataset]])
                                     for dataset in (target, self.reference))
        p = np.array([-.405, 28.31])
        step = np.eye(2)*[1e-5, 1e-4]
        for _ in range(3):
            value = self.gauge.approximate(target_mid, reference_mid, *p.reshape(2, 1))[0]
            jac = np.column_stack([(self.gauge.approximate(target_mid, reference_mid,
                                   *(p+d).reshape(2, 1))[0]-value)/sum(d) for d in step])
            p -= np.linalg.solve(jac, value)
        p += np.array([.00029, -.0056])
        w, length = (Fraction(round(float(v)*10**6), 10**6) for v in p)
        ends = ((w-Fraction(".0022"), min(w+Fraction(".0022"), Fraction("-.400000001"))),
                (length-Fraction(".043"), length+Fraction(".043")))
        assert -Fraction(9, 20) < ends[0][0] < ends[0][1] < -Fraction(2, 5)
        box = tuple(interval(*axis_ends) for axis_ends in ends)
        assert 12*self.gauge.log10 < box[1] < 13*self.gauge.log10
        _, image = self.feedback["parameter_image"](
            self.gauge, self.refined, self.point, table, None, None, box, interval(Fraction(0), Fraction(1)))
        margins = [[a-int(lo*TICKS), int(hi*TICKS)-b] for (lo, hi), (a, b)
                   in zip(ends, image["all_strengths_image_e12"], strict=True)]
        if min(v for row in margins for v in row) <= 0:
            raise ArithmeticError(f"Brouwer face test failed: {margins}")
        assert image["minimum_inverse_alpha_lower_e12"] > 3*TICKS
        return {"stage": "gauge_tile", "x": [str(left), str(right)], "spectra": spectra,
                "thresholds": thresholds, "feedback": [0, 1],
                "parameter_box_exact": [list(map(str, pair)) for pair in ends],
                "inward_margins_e12": margins, "parameter_image": image}


def gauge_cover(replay):
    leaves = []

    def visit(left, right, depth):
        try:
            proof = replay.prove(left, right)
        except ArithmeticError as error:
            if depth == 9:
                raise ArithmeticError(f"Uncertified gauge tile: {left}, {right}") from error
            mid = (left+right)/2
            visit(left, mid, depth+1)
            visit(mid, right, depth+1)
            return
        replay.raw["emit"](proof)
        leaves.append((left, right, min(v for row in proof["inward_margins_e12"] for v in row)))

    visit(LEFT, RIGHT, 0)
    assert leaves[0][0] == LEFT and leaves[-1][1] == RIGHT
    assert all(a[1] == b[0] for a, b in zip(leaves, leaves[1:]))
    return len(leaves), min(leaf[2] for leaf in leaves)


def set_magnetic_line(kernel, power):
    base = (LEFT, axis(LEFT))
    dx = RIGHT-LEFT
    direction = (dx, SLOPE*dx)
    speeds, curvatures = defaultdict(arb), defaultdict(arb)
    kernel.affine = {}
    for i, j, step, p, q in kernel.links:
        k = step, p, q
        a = 2*arb.pi()*power*ball(p*base[0]+q*base[1])
        v = 2*arb.pi()*power*ball(p*direction[0]+q*direction[1])
        kernel.affine[k] = a, v
        for site in (i, j):
            speeds[site] += abs(v)
            curvatures[site] += v**2
    return max(v.upper() for v in speeds.values()), max(v.upper() for v in curvatures.values())


def third_power_cell(kernel, gap, left, right, speed, curvature, transverse):
    radius = ball((right-left)/2)
    a, derivative, codes, vectors, error = kernel.center(ball((left+right)/2), with_derivative=True)
    order = np.argsort(abs(codes), kind="stable")
    low, next_low = map(int, order[:2])
    center_gap = arb(abs(int(codes[low])))/kernel.grid-error
    negative = int(np.count_nonzero(codes < 0))
    assert center_gap > 0
    assert negative == 520 and codes[low] > 0
    column = acb_mat(vectors[:, low:low+1].tolist())
    adjoint = column.conjugate().transpose()
    norm2 = (adjoint*column)[0, 0].real
    assert norm2 > 0
    action = a*column
    diagonal = (adjoint*action)[0, 0].real/norm2
    coupling = gap["column_norm"](action-column*diagonal)/norm2.sqrt()
    velocity = derivative*column
    slope = (adjoint*velocity)[0, 0].real/norm2
    other_gap = arb(abs(int(codes[next_low])))/kernel.grid-error-coupling
    assert other_gap > abs(diagonal)
    motion = radius*speed+kernel.inverse_error+transverse
    high = other_gap-motion
    if not high > 0:
        return None
    remainder = curvature*radius**2/2
    cross = (coupling+radius*gap["column_norm"](velocity-column*slope)/norm2.sqrt()
             +remainder+kernel.inverse_error+transverse)
    low_margin = diagonal-radius*abs(slope)-remainder-kernel.inverse_error-transverse-cross**2/high
    if not low_margin > 0:
        return None
    bound = min(low_margin.lower(), high.lower())/(1+cross/high)**2
    return lower_ticks(bound)


def magnetic_cover(gap, path):
    kernel = gap["Kernel"](ROOT, path)
    degree, vertical = Counter(), Counter()
    for i, j, _, p, q in kernel.links:
        for site in (i, j):
            degree[site] += abs(p)+abs(q)
            vertical[site] += abs(q)
    assert max(degree.values()) == 18 and max(vertical.values()) == 7
    arbitrary_radius = Fraction(5, 2**20)
    motion = 2*arb.pi()*max(degree.values())*ball(arbitrary_radius)
    first = arb(gap["GAP_LOWER_E9"])/10**9-motion
    assert first > 0 and gap["GAP_LOWER_E9"] == 628000
    gap["emit"]("unit_power", row_degree=18, arbitrary_radius_turns=str(arbitrary_radius),
                path_schur_gap_strict_lower_e12=628000000,
                motion_upper_e12=upper_ticks(motion), tube_schur_gap_lower_e12=lower_ticks(first),
                schur_inertia=[521, 515], index=3)

    transverse = 2*arb.pi()*7*ball(WIDTH)
    speed, _ = set_magnetic_line(kernel, 2)
    _, _, codes, _, error = kernel.center(arb(1)/2)
    assert int(np.count_nonzero(codes < 0)) == 518
    second = arb(int(min(abs(codes))))/kernel.grid-error-speed/2-2*transverse
    assert second > 0
    gap["emit"]("second_power", vertical_row_degree=7, index=0,
                schur_gap_lower_e12=lower_ticks(second), schur_inertia=[518, 518])

    speed, curvature = set_magnetic_line(kernel, 3)
    cells = []

    def visit(left, right, depth):
        bound = third_power_cell(kernel, gap, left, right, speed, curvature, 3*transverse)
        if bound is None or bound <= 0:
            assert depth < 7, (left, right)
            middle = (left+right)/2
            visit(left, middle, depth+1)
            visit(middle, right, depth+1)
            return
        cells.append((left, right, bound))
        gap["emit"]("third_power_tile", segment_fraction=[str(left), str(right)], index=2,
                    schur_inertia=[520, 516], schur_gap_lower_e12=bound)
    for i in range(32):
        visit(Fraction(i, 32), Fraction(i+1, 32), 5)
    assert cells[0][0] == 0 and cells[-1][1] == 1
    assert all(a[1] == b[0] for a, b in zip(cells, cells[1:]))
    area = sum((b-a)*(RIGHT-LEFT)*2*WIDTH for a, b, _ in cells)
    return len(cells), area, min(cell[2] for cell in cells)


def main():
    if not __debug__:
        raise SystemExit("Replay requires assertions.")
    for name, digest in SOURCES.items():
        assert sha256((ROOT/name).read_bytes()).hexdigest() == digest, name
    gap = run_path(str(ROOT/"ch39-99596-whole-height-magnetic-gap.py"))
    density = run_path(str(ROOT/"ch39-raw-mirror-gauge-density-at-99596.py"))
    ctx.prec, ctx.threads = 160, 1
    gap["emit"]("sources", published_commit=COMMIT, source_sha256=SOURCES)
    path, area, old_area = height_geometry(gap, density)
    count, margin = gauge_cover(GaugeReplay(density))
    gap["emit"]("gauge_cover", gauge_tiles=count, inward_margin_lower_e12=margin,
                uniform_feedback=[0, 1], reference_zero=35)
    ctx.prec = 128
    magnetic_count, triple_area, third_gap = magnetic_cover(gap, path)
    assert area == triple_area > 1000*old_area
    gap["emit"]("conclusion", reference_zero=35, feedback=[0, 1], gauge_root="exists in original window",
                tube_F1_equals_3_Haar_area=str(area),
                tube_F1_equals_3_plus_X_Haar_and_numbered_lower_bound=str(area+old_area),
                triple_tube_Haar_area=str(triple_area),
                triple_tube_plus_X_Haar_and_numbered_lower_bound=str(triple_area+old_area),
                triple_gain_factor_including_X=str((triple_area+old_area)/old_area),
                third_power_tiles=magnetic_count, third_power_min_gap_lower_e12=third_gap)


if __name__ == "__main__":
    main()
