"""Certify the two source-angle derivatives and directional magnetic thresholds."""

from argparse import ArgumentParser
from fractions import Fraction
from functools import cache
from hashlib import sha256
from itertools import product
from pathlib import Path
import runpy
import sys

HEIGHT_SHA = "23f530d3fe5766255d0d5a2af69590ec4c57b7861ca10d03fcdf92526e5e2e94"
HEIGHT_SOURCE = Path(__file__).with_name("ch39-zero36-magnetic-height-crossings.py")
assert sha256(HEIGHT_SOURCE.read_bytes()).hexdigest() == HEIGHT_SHA
height = runpy.run_path(str(HEIGHT_SOURCE))

import numpy as np
from flint import acb, acb_mat, arb, ctx

Q = Fraction
ball = height["ball"]
emit = height["emit"]
INV = height["INVERSE_ERROR"]
X = (1, 0)
Y = (0, 1)
NEG_Y = (0, -1)
CENTER = tuple(map(Q, ("0.4981685986", "0.5111860380")))
RECTANGLE = ((Q("0.4981685736"), Q("0.4981686236")),
             (Q("0.5111859830"), Q("0.5111860930")))
ONE_CLOCK = ((X, Q("0.00000163567"), Q("0.00000163571")),
             (NEG_Y, Q("0.00000201286"), Q("0.00000201292")))
HEIGHT_ROOT = tuple(map(Q, ("114.320478189", "114.320478194")))
HEIGHT_REVERSE_START = Q("114.31996363")
GAUGE_RECTANGLE = ((Q("0.4981500"), Q("0.4981688")),
                   (Q("0.5111641"), Q("0.5111868")))


def norm(vector):
    return sum((abs(z).upper()**2 for z in vector.entries()), arb(0)).sqrt().upper()


def interval(lo, hi):
    return ball(lo).union(ball(hi))


def symmetric(radius):
    return arb(0, radius.upper())


def ticks(value, scale=10**12):
    return [int((value.lower()*scale).floor().unique_fmpz()),
            int((value.upper()*scale).ceil().unique_fmpz())]


def add_motion(point, direction, step):
    return tuple(x+v*step for x, v in zip(point, direction, strict=True))


def rational_center(point):
    # Only a proposal. The whole difference from point is included below.
    return tuple(Q(int((x*10**14).lower().floor().unique_fmpz()), 10**14) for x in point)


def centered_motion(center, point, direction, lo, hi):
    offset = tuple(x-ball(c) for x, c in zip(point, center, strict=True))
    return ((offset, arb(1)), (direction, interval(lo, hi)))


class Projection:
    """One fixed orthogonal splitting anchored at a rational source-angle point."""

    def __init__(self, kernel, center):
        self.kernel = kernel
        self.center = center
        self.scale = 300*arb.pi()
        matrix = kernel.base*1
        proposal = kernel.base_numeric.copy()
        self.hops = {}
        touched = set()
        for i, j, edge, p, q in kernel.links:
            phase = acb(0, self.scale*ball(p*center[0]+q*center[1])).exp()
            hop = kernel.hops[edge]*phase
            self.hops[i, j, edge] = hop
            block = kernel.hops[edge]*(phase-1)
            numeric = np.array(block.tolist(), dtype=complex)
            proposal[i:i+4,j:j+4] += numeric
            proposal[j:j+4,i:i+4] += numeric.conj().T
            for a, b in product(range(4), repeat=2):
                matrix[i+a,j+b] += block[a,b]
                matrix[j+b,i+a] += block[a,b].conjugate()
                touched.update(((i+a,j+b), (j+b,i+a)))
        real, imag = height["quantize"](proposal)
        grid = height["GRID"]
        assert np.array_equal(real, real.T) and np.array_equal(imag, -imag.T)
        for i, j in touched:
            entry = acb(arb(int(real[i,j]))/grid, arb(int(imag[i,j]))/grid)
            assert abs(matrix[i,j]-entry) < arb(2)/grid

        values, vectors, error = height["center_spectrum"](proposal, kernel.entry_error)
        active = int(np.argmin(abs(values)))
        self.column = acb_mat(vectors[:,active:active+1].tolist())
        self.adjoint = self.column.conjugate().transpose()
        self.norm2 = (self.adjoint*self.column)[0,0].real
        action = matrix*self.column
        self.value, self.residual = self.scalar_and_cross(action)
        self.residual += ball(INV)

        # Removing the off-diagonal block shifts ordered eigenvalues by
        # at most its norm. The scalar is the lone central eigenvalue.
        other = min(abs(int(v)) for i, v in enumerate(values) if i != active)
        self.gap = arb(other)/grid-error-self.residual
        assert self.gap > abs(self.value)+ball(INV)
        self.negative = int(np.count_nonzero(values < 0))-int(values[active] < 0)
        assert self.negative == 520
        self.error = error
        self.edge_action = []
        for i, j, edge, p, q in kernel.links:
            hop = self.hops[i, j, edge]
            left = acb_mat([[self.column[i+a,0]] for a in range(4)])
            right = acb_mat([[self.column[j+a,0]] for a in range(4)])
            forward = hop*right
            backward = hop.conjugate().transpose()*left
            weight = 2*abs((left.conjugate().transpose()*forward)[0,0])/self.norm2
            self.edge_action.append((i, j, p, q, forward, backward, weight))

    def scalar_and_cross(self, action):
        scalar = (self.adjoint*action)[0,0].real/self.norm2
        return scalar, norm(action-self.column*scalar)/self.norm2.sqrt()

    def rates(self, direction):
        return tuple(self.scale*(p*direction[0]+q*direction[1])
                     for _, _, p, q, *_ in self.edge_action)

    def derivative(self, rates):
        action = acb_mat(self.kernel.n, 1)
        for (i, j, _, _, fwd, back, _), rate in zip(self.edge_action, rates, strict=True):
            factor = acb(0, rate)
            for a in range(4):
                action[i+a,0] += factor*fwd[a,0]
                action[j+a,0] -= factor*back[a,0]
        return self.scalar_and_cross(action)

    def enclose(self, motions, directions=()):
        motion_rates = [(self.rates(v), step) for v, step in motions]
        variation = [arb(0) for _ in range(self.kernel.n//4)]
        remainder = variation.copy()
        scalar_remainder = arb(0)
        delta = []
        for index, (i, j, _, _, _, _, weight) in enumerate(self.edge_action):
            size = abs(sum(rates[index]*step for rates, step in motion_rates)).upper()
            delta.append(size)
            for site in (i//4, j//4):
                variation[site] += size
                remainder[site] += size**2/2
            scalar_remainder += weight*size**2/2

        shift = max(row.upper() for row in variation)
        gap = self.gap-shift
        if not gap > 0:
            return None
        a, b = self.value, self.residual
        for rates, step in motion_rates:
            speed, cross = self.derivative(rates)
            a += speed*step
            b += cross*abs(step).upper()
        b += max(row.upper() for row in remainder)
        correction = b**2/gap
        f = a+symmetric(ball(INV)+scalar_remainder+correction)

        slopes = []
        for direction in directions:
            rates = self.rates(direction)
            speed, cross = self.derivative(rates)
            derivative_rows = [arb(0) for _ in variation]
            mixed_rows = derivative_rows.copy()
            scalar_motion = arb(0)
            for (i, j, _, _, _, _, weight), rate, size in zip(
                    self.edge_action, rates, delta, strict=True):
                for site in (i//4, j//4):
                    derivative_rows[site] += abs(rate)
                    mixed_rows[site] += abs(rate)*size
                scalar_motion += weight*abs(rate)*size
            operator = max(row.upper() for row in derivative_rows)
            mixed = max(row.upper() for row in mixed_rows)
            rho = b/gap
            slopes.append(speed+symmetric(scalar_motion+2*rho*(cross+mixed)+rho**2*operator))
        return f, slopes, gap, b, shift, scalar_remainder, correction


def report_bounds(result):
    f, slopes, gap, cross, shift, scalar_remainder, correction = result
    return dict(f_e12=ticks(f), slopes_e12=[ticks(slope) for slope in slopes],
                complement_gap_e12_lower=ticks(gap)[0],
                cross_e12_upper=ticks(cross)[1], shift_e12_upper=ticks(shift)[1],
                scalar_remainder_e12_upper=ticks(scalar_remainder)[1],
                schur_correction_e12_upper=ticks(correction)[1])


def chart(anchor, center, rectangle, directions):
    projection = anchor(center)
    offsets = tuple((X if j == 0 else Y, interval(lo-c, hi-c))
                    for j, ((lo, hi), c) in enumerate(zip(rectangle, center, strict=True)))
    result = projection.enclose(offsets, directions)
    assert result is not None, "chart complement"
    assert result[1][0] > 0 > result[1][1], report_bounds(result)
    signs = []
    for y in rectangle[1]:
        f = projection.enclose((offsets[0], (Y, ball(y-center[1]))))[0]
        signs.append(f)
    assert signs[0] > 0 > signs[1], [ticks(s) for s in signs]
    emit("chart", rectangle=[[str(lo), str(hi)] for lo, hi in rectangle],
         tangent_slope_e12=ticks(-result[1][0]/result[1][1]),
         faces_e12=[ticks(s) for s in signs], center_residual_e12_upper=ticks(projection.residual)[1],
         spectral_error_e12_upper=ticks(projection.error)[1],
         complement_inertia=[projection.negative, projection.kernel.n-1-projection.negative],
         **report_bounds(result))
    return projection


def certify_height(projection, slopes, lifts):
    base = tuple(-arb(n) for n in lifts)
    # Express c-to-path motion around a nearby height to preserve cancellation.
    center_height = Q("114.3204782")
    point = add_motion(base, slopes, ball(center_height))
    lo, hi = height["SUCCESS_END"], height["FAIL_LEFT"]
    for axis, (left, right) in enumerate(RECTANGLE):
        path = add_motion(base, slopes, interval(lo, hi))[axis]
        assert ball(left) < path < ball(right)

    def at(left, right):
        motions = centered_motion(projection.center, point, slopes,
                                  left-center_height, right-center_height)
        return projection.enclose(motions, (slopes,))

    whole = at(lo, hi)
    assert whole is not None and whole[1][0] > 0, report_bounds(whole)
    a, b = HEIGHT_ROOT
    assert lo < a < b < hi
    left, right = at(a, a), at(b, b)
    assert left[0] < 0 < right[0], (report_bounds(left), report_bounds(right))
    normal = projection.enclose(centered_motion(
        projection.center, point, slopes, a-center_height, b-center_height), (X,Y))[1]
    emit("height", normal_e12=[ticks(v) for v in normal], slope_at_root_e12=ticks(-normal[0]/normal[1]),
         height_bracket=[str(a), str(b)], faces_e12=[ticks(left[0]), ticks(right[0])],
         path_chart=[str(lo), str(hi)], **report_bounds(whole))


def inspect_line(anchor, actual, direction, left, right, derivatives):
    middle = ball((left+right)/2)
    center = rational_center(add_motion(actual, direction, middle))
    projection = anchor(center)
    # Recenter the small interval before bounding its phase variation.
    point = add_motion(actual, direction, middle)
    motions = centered_motion(center, point, direction,
                              left-(left+right)/2, right-(left+right)/2)
    return projection.enclose(motions, (direction,) if derivatives else ())


def monotone_line(anchor, actual, direction, lo, hi):
    directional_slopes = []
    pending = [(lo, hi)]
    while pending:
        a, b = pending.pop()
        result = inspect_line(anchor, actual, direction, a, b, True)
        if result is not None and result[1][0] > 0:
            directional_slopes.append(ticks(result[1][0]))
            continue
        assert b-a > Q("0.00000005"), (direction, a, b)
        midpoint = (a+b)/2
        pending.extend(((midpoint,b), (a,midpoint)))
    return directional_slopes


def certify_clock(anchor, actual, direction, lo, hi):
    left, right = (inspect_line(anchor, actual, direction, x, x, False) for x in (lo, hi))
    assert left[0] < 0 < right[0], (report_bounds(left), report_bounds(right))
    # Symmetric prefix covers all signed perturbations of smaller magnitude.
    directional_slopes = monotone_line(anchor, actual, direction, -hi, hi)
    emit("clock", direction=list(direction), displacement_bracket=[str(lo), str(hi)],
         faces_e12=[ticks(left[0]), ticks(right[0])], monotone_cells=len(directional_slopes),
         derivative_e12=[min(a for a, _ in directional_slopes),
                         max(b for _, b in directional_slopes)])


def certify_connection(anchor, actual):
    # Piecewise linear guide from near the vertical-axis root to the critical chart.
    knots = [tuple(map(Q, point)) for point in
             (("0.4981517235", "0.5111648701"),
              ("0.49815335928", "0.51116688313"), CENTER)]
    width = Q("0.00000068")
    assert ball(knots[0][0]) < actual[0] < ball(knots[1][0])

    def edge_box(left, right, sign):
        x0, y0 = left
        x1, y1 = right
        slope = (y1-y0)/(x1-x0)
        pending = [(x0, x1)]
        signed_margins = []
        while pending:
            a, b = pending.pop()
            middle = (a+b)/2
            radius = (b-a)/2
            if radius <= Q("0.00000024"):
                center = (middle, y0+slope*(middle-x0)+sign*width)
                result = anchor(center).enclose((((1, ball(slope)), interval(-radius, radius)),))
                if result is not None and -sign*result[0] > 0:
                    signed_margins.append(ticks(-sign*result[0])[0])
                    continue
            assert radius > Q("0.00000005"), (sign, a, b)
            pending.extend(((middle,b), (a,middle)))
        return signed_margins

    for x, y in knots:
        for point, (lo, hi) in zip((x, y-width), GAUGE_RECTANGLE, strict=True):
            assert lo < point < hi
        assert y+width < GAUGE_RECTANGLE[1][1]

    # Every point of the strip on y=x36[1] lies in this horizontal prefix.
    y = actual[1]
    assert ball(knots[0][1]+width) < y < ball(knots[-1][1]-width)
    a, b = Q("0.0000009"), Q("0.0000023")

    def guide(x):
        left, right = knots[:2] if x < ball(knots[1][0]) else knots[1:]
        return ball(left[1])+ball((right[1]-left[1])/(right[0]-left[0]))*(x-ball(left[0]))

    assert guide(actual[0]+ball(a))+ball(width) < y
    assert y < guide(actual[0]+ball(b))-ball(width)
    x, _, x_hi = ONE_CLOCK[0]
    y_dir, _, y_hi = ONE_CLOCK[1]
    extra_x = monotone_line(anchor, actual, x, x_hi, b)
    vertical_end = Q("0.0000027")
    assert y-ball(vertical_end) < guide(actual[0])-ball(width)
    assert guide(actual[0])+ball(width) < y+ball(y_hi)
    extra_y = monotone_line(anchor, actual, y_dir, y_hi, vertical_end)
    right_slice = monotone_line(anchor, tuple(map(ball, CENTER)), NEG_Y, -width, width)

    # The ordered eigenvalue is continuous across all local splittings.
    # Its sign is the sign of f wherever the complement has 520 negative modes.
    margins = [m for a, b in zip(knots, knots[1:]) for sign in (-1,1)
               for m in edge_box(a, b, sign)]
    assert min(margins) > 0
    emit("connection", guide=[[str(x), str(y)] for x,y in knots], half_width=str(width),
         edge_cells=len(margins), minimum_edge_sign_e12=min(margins),
         extra_slice_cells=[len(extra_x), len(extra_y), len(right_slice)])


def certify_reverse_height(kernel, gamma):
    # This range contains the reflected bracket and meets the published prefix.
    left, right = HEIGHT_REVERSE_START, height["START"]
    assert ball(left) < 2*gamma-ball(HEIGHT_ROOT[1]) < ball(right) < gamma
    evidence = height["certify_window"](kernel, 2, left, right, 3, Q("0.00003"))
    emit("reverse_height", left=str(left), right=str(right), **evidence)


def gauge_target(gauge, model, rectangle):
    phases, distances = {}, {}
    for chord, (lo, hi) in zip((724, 804), rectangle, strict=True):
        phases[chord] = acb(0, 2*arb.pi()*ball((lo+hi)/2)).exp()
        distances[chord] = arb.pi()*ball(hi-lo)

    levels = gauge.charged["arc"]["light_levels"]
    tower = []
    for charge in gauge.charged["charges"]:
        rows = [arb(0) for _ in model["sites"]]
        for i, j, chord, link in model["edges"]:
            if chord not in distances:
                continue
            u = (13*model["rho"]*model["theta"](chord)).sqrt()
            assert 0 < u < arb.pi()
            motion = u/u.sin()*abs(link**charge)*abs(charge)*distances[chord]
            rows[i] += motion
            rows[j] += motion
        radius = max(v.upper() for v in rows)
        energies = levels(model, phases, charge=charge, scan=(0, 16), heavy_bound=arb(20000),
                          radius_text="1e-12")
        assert len(energies) == 9
        enclosed = [energy+symmetric(radius) for energy in energies]
        assert all(0 < v < 13 for v in enclosed)
        tower.append([v.log()/2-arb(32).log() for v in enclosed])
    return tower


def certify_gauge(baseline, reference_height, slopes):
    continuation = runpy.run_path(str(baseline/"ch39-all-strength-gauge-root-continuation.py"))
    load = continuation["load"]
    free = load("free-reference-chiral-gauge")
    refined = load("refined-340-gauge")
    light = load("light-yukawa-magnetic-targets")
    control = load("light-yukawa-full-magnetic-rectangles")
    model = free["same"]["load_model"]()
    gauge = refined["GaugeFlow"](free)
    clocks, _ = load("complete-height-magnetic-box-census")["shell_clocks"]()
    reference, ref_box = continuation["neighbor"]["tower_rectangle"](gauge, model, clocks, 35, 2**16)
    for angle, (left, right) in zip(height["turns"](reference_height, slopes),
                                   ref_box["endpoints"], strict=True):
        assert arb(left)/ref_box["denominator"] < angle < arb(right)/ref_box["denominator"]

    limits = [(arb("-.435"), arb("-.427")), (arb("28.51"), arb("28.76"))]
    w, length = [lo.union(hi) for lo, hi in limits]
    dot = continuation["dot"]
    def certify_cell(cell):
        target = gauge_target(gauge, model, cell)
        image, _ = control["parameter_image"](gauge, refined, light, target, reference,
                                                None, (w, length), arb(0).union(1))
        margins = [[ticks(v.lower()-lo.upper())[0], ticks(hi.lower()-v.upper())[0]]
                   for (lo, hi), v in zip(limits, image, strict=True)]
        assert all(m > 0 for row in margins for m in row), (cell, margins)
        inverse = refined["preconditioner"](gauge.enclosure(target, reference, w, length, 64))
        assert inverse is not None
        rows = [[dot(v, col) for col in zip(*gauge.rows, strict=True)] for v in inverse]
        profile = continuation["make_profile"](gauge, light, target, reference, w, length)
        jacobian = [continuation["adjoint_row"](gauge, v, w, profile)[0] for v in rows]
        error = [[int(i == j)-v for j, v in enumerate(row)] for i, row in enumerate(jacobian)]
        contraction = max((abs(error[0][0])+16*abs(error[0][1])).upper(),
                          (abs(error[1][0])/16+abs(error[1][1])).upper())
        assert contraction < 1, contraction
        return margins, ticks(contraction)[1]

    subdivisions = [((lo, (lo+hi)/2), ((lo+hi)/2, hi)) for lo, hi in GAUGE_RECTANGLE]
    evidence = [certify_cell(cell) for cell in product(*subdivisions)]
    margins = [[min(m[i][j] for m, _ in evidence) for j in range(2)] for i in range(2)]
    contraction = max(r for _, r in evidence)
    emit("gauge", rectangle=[[str(lo), str(hi)] for lo, hi in GAUGE_RECTANGLE],
         reference_box=ref_box, parameter_box=[["-0.435","-0.427"], ["28.51","28.76"]],
         strength=[0,1], cells=len(evidence), inward_margins_e12=margins, contraction_upper_e12=contraction)


def main():
    if not __debug__:
        raise SystemExit("Replay requires Python assertions.")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("baseline", type=Path, help="Source directory of the fixed fcb5c88f ZIP")
    args = parser.parse_args()
    baseline = args.baseline.resolve()
    for name, expected in height["SOURCES"].items():
        assert sha256((baseline/name).read_bytes()).hexdigest() == expected, name

    sys.path.insert(0, str(baseline))
    ctx.prec, ctx.threads = 160, 1
    clocks = runpy.run_path(str(baseline/"ch39-free-reference-real-zero-candidates.py"))
    slopes = clocks["arb_slopes"]()
    gamma, reference = map(height["zero_height"], (36, 35))
    lifts = tuple((gamma*s).floor().unique_fmpz() for s in slopes)
    actual = tuple(gamma*s-n for s, n in zip(slopes, lifts, strict=True))
    for direction, _, hi in ONE_CLOCK:
        endpoints = add_motion(actual, direction, interval(-hi, hi))
        assert all(ball(a) < x < ball(b) for x, (a, b) in zip(endpoints, GAUGE_RECTANGLE, strict=True))
    assert all(a < lo < hi < b for (lo, hi), (a, b) in zip(RECTANGLE, GAUGE_RECTANGLE, strict=True))
    emit("input", actual_turns=[x.str(24) for x in actual], clock_slopes=[s.str(24) for s in slopes],
         magnetic_multiplier=150, gauge_multiplier=1, actual_height=gamma.str(28),
         height_displacement_e12=ticks(interval(*HEIGHT_ROOT)-gamma))
    certify_gauge(baseline, reference, slopes)
    with ctx.workprec(128):
        kernel = height["HeightKernel"](baseline, slopes)

        @cache
        def anchor(center):
            return Projection(kernel, center)

        projection = chart(anchor, CENTER, RECTANGLE, (X, Y))
        certify_height(projection, slopes, lifts)
        certify_reverse_height(kernel, gamma)
        for direction, lo, hi in ONE_CLOCK:
            certify_clock(anchor, actual, direction, lo, hi)
        certify_connection(anchor, actual)


if __name__ == "__main__":
    main()
