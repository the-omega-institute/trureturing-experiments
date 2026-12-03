"""Enclose the joint Haar density of five raw returns, signed angle and flavor."""
from collections.abc import Callable
from dataclasses import dataclass
from fractions import Fraction as F
from hashlib import sha256
import json
from math import ceil, floor, gcd
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx


HERE = Path(__file__).resolve().parent
ORDINAL = 2852211511
M, N = 23330, -121565
EPSILON = F(1, 50000)
BAND = F(93405, 10**12), F(93423, 10**12)
CLOCK_GRID = 10**30
ARC_GRID = 10**21
DERIVATIVE_GRID = 10**20
VALUE_GRID = 10**28
CHARACTER_SOURCE = "ch39-two-gauge-zeros-minimal-flavor-character.py"
RAW_SOURCE = "ch39-raw-return-alias-density.py"
RAW_DATA = "ch39-raw-return-alias-density.json"
COVER_DATA = "ch39-raw-moment-zero-id.json"
Point = tuple[F, F]
Polygon = list[Point]
HASHES = {
    CHARACTER_SOURCE: "c20b1a436e6e927c8fc5d32f2e672f2e052ca84cbb831744b3a073d3a4484dbf",
    RAW_SOURCE: "32ae22fba1f1629ebbef7f6232d7af8ddd618786b0d1a2f0f4047eb54ceef43b",
    RAW_DATA: "39b6f3b3c72c0bce060ea388c54a60019b0a7fec10b3a30e89430c14c7759895",
    COVER_DATA: "eccc659b233277047e0b0f2dc09338b0de87f0160615094dc6a7149ed3ed6254",
    "ch39-shell-clock-transfer-map.py": "e2736f45ce7d220bcc43fdf770791ac601570376481b792aecce6a9e964329a9",
    "ch39-cp-ensemble-test.py": "04f380027091e79ddef3c9f29520f7abbba7f16c28f41608d0555fe1e5027d22",
    "ch39-two-fixed-mass-actual-zeros.py": "674c5728b57fd65c313c098069693a6f127e72a6e6bf361a91399182f95868e6",
}


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def ball(x):
    return arb(x.numerator) / x.denominator


def enclose(x, grid):
    scaled = x * grid
    return (F(int(scaled.lower().floor().unique_fmpz()), grid),
            F(int(scaled.upper().ceil().unique_fmpz()), grid))


def fixed(x, places):
    tick = int(x * 10**places)
    sign = "-" if tick < 0 else ""
    whole, tail = divmod(abs(tick), 10**places)
    return f"{sign}{whole}.{tail:0{places}d}"


def display(bounds, places):
    lo, hi = bounds
    grid = 10**places
    return [fixed(F(floor(lo * grid), grid), places), fixed(F(ceil(hi * grid), grid), places)]


def invert_probability(probability, target, bracket):
    lo, hi = bracket
    require(probability(ball(lo))[0] > target > probability(ball(hi))[0],
            "root bracket for decreasing probability")
    for _ in range(70):
        mid = (lo + hi) / 2
        value = probability(ball(mid))[0]
        require(value > target or value < target, "undecided inverse sign")
        if value > target:
            lo = mid
        else:
            hi = mid
    return lo, hi


def flavor_arcs(character, first, difference, tau):
    probability, signed_j, reference, a, b = character["flavor_model"]()
    character["verify_angular_window"](probability, reference, a, b)
    clocks = character["coordinate_boxes"]()
    candidates = character["candidates"](clocks)
    require(candidates == [(M, n) for n in range(-121567, -121564)] and gcd(M, N) == 5,
            "published least-norm character")
    u0, j0 = probability(reference)[0], signed_j(reference)
    tol = arb(1)/1000
    require(u0 > 0 and j0 > 0, "signed positive CKM reference")
    reference_turn = M*first + N*difference
    reference_turn -= reference_turn.floor()
    for _, u_ticks, d_ticks in clocks:
        scale = character["SCALE"]
        u = arb(u_ticks)/scale + arb(0, arb(character["FIRST_ERROR"]))
        d = arb(d_ticks)/scale + arb(0, arb(character["DIFFERENCE_ERROR"]))
        angle = tau*(M*u+N*d)
        c = a*angle.cos() + b*angle.sin()
        require(abs(probability(c)[0]/u0 - 1) < tol and abs(signed_j(c)/j0 - 1) < tol,
                "selected character passes for both published zeros")

    bracket = enclose(reference + arb(0, arb("0.00002")), 10**22)
    c_lower = invert_probability(probability, (1 + tol)*u0, bracket)
    c_upper = invert_probability(probability, (1 - tol)*u0, bracket)
    c_domain = ball(c_lower[0]).union(ball(c_upper[1]))
    require(c_lower[1] < c_upper[0], "nonempty coordinate interval")
    # Bound signed J by its derivative along the segment from the reference.
    cp = run_path(str(HERE / "ch39-cp-ensemble-test.py"))
    data = cp["two"]["spectral_data"]()
    polys = cp["cp_data"](data, cp["flavor"]["reference_matrix"]())
    require(c_domain.contains(reference) and cp["cp_value"](reference, polys).overlaps(j0),
            "reference inside window")
    distance = max(abs(ball(lo) - reference).upper() for lo in (c_lower[0], c_upper[1]))
    slope = abs(cp["cp_value"](c_domain, polys, jet=True)[1]).upper()
    cp_error = enclose(distance*slope/j0, 10**12)[1]
    require(cp_error < F(1, 1000), "signed-J tolerance throughout the full probability window")

    amplitude = (a*a + b*b).sqrt()
    shift = (b/a).atan() / tau
    require(a > 0 and -amplitude < c_domain < amplitude < 1, "two inverse-cosine branches")

    def phase(c):
        return (ball(c)/amplitude).acos() / tau

    # acos is decreasing, so use opposite coordinate endpoints when enclosing it.
    near = phase(c_upper[1]).union(phase(c_upper[0]))
    far = phase(c_lower[1]).union(phase(c_lower[0]))
    endpoint_balls = ((shift + near, shift + far), (1 + shift - far, 1 + shift - near))
    endpoints = [tuple(enclose(x, ARC_GRID) for x in arc) for arc in endpoint_balls]
    inner = [(left[1], right[0]) for left, right in endpoints]
    outer = [(left[0], right[1]) for left, right in endpoints]
    require(0 < outer[0][0] < inner[0][0] < inner[0][1] < outer[0][1] <
            outer[1][0] < inner[1][0] < inner[1][1] < outer[1][1] < 1,
            "separated inverse arcs inside a period")
    require(any(ball(lo) < reference_turn < ball(hi) for lo, hi in inner),
            "exact reference lies inside certified flavor arc")

    # Check the positive six-face branch directly against the published Yukawa matrix.
    flavor = cp["flavor"]
    singlet, coordinate = flavor["singlet_at"]({724: acb(0, tau*reference_turn).exp(), 804: acb(1)})
    entries, _, direct_j = cp["matrix_readings"](flavor["reference_matrix"](), singlet)
    require(singlet.imag > 0 and direct_j > 0 and
            entries[6].overlaps(probability(coordinate)[0]) and direct_j.overlaps(signed_j(coordinate)),
            "positive six-face Yukawa branch")
    metadata = {
        "reference_phase": display(enclose(reference_turn, CLOCK_GRID), 30),
        "c_endpoints": [display(bounds, 27) for bounds in (c_lower, c_upper)],
        "inner_arcs": [display(pair, 21) for pair in inner],
        "outer_arcs": [display(pair, 21) for pair in outer],
        "relative_signed_J_error_upper_on_arcs": fixed(cp_error, 12),
    }
    return inner, outer, reference_turn, metadata


def reading_changes(coefficients, p, q, tau):
    up, uv, ud = (acb(0, tau*v).exp() - 1 for v in (p, p-q, q))
    return [2*(a*up + b*uv + c*ud).real for a, b, c in coefficients]


def localize(coefficients, radius, cutoff, tau):
    def visit(p0, p1, q0, q1):
        if -radius <= p0 <= p1 <= radius and -radius <= q0 <= q1 <= radius:
            return 1
        p, q = ball(p0).union(ball(p1)), ball(q0).union(ball(q1))
        if any(abs(change) > ball(cutoff) for change in reading_changes(coefficients, p, q, tau)):
            return 1
        require(max(p1-p0, q1-q0) > F(1, 2**40), "global torus cover did not close")
        if p1-p0 >= q1-q0:
            mid = (p0+p1)/2
            return visit(p0, mid, q0, q1) + visit(mid, p1, q0, q1)
        mid = (q0+q1)/2
        return visit(p0, p1, q0, mid) + visit(p0, p1, mid, q1)

    return visit(-F(1, 2), F(1, 2), -F(1, 2), F(1, 2))


@dataclass(frozen=True)
class Geometry:
    clip: Callable[[Polygon, F, F, F], Polygon]
    area: Callable[[Polygon], F]
    coefficients: tuple[tuple[acb, acb, acb], ...]
    curvature: F
    tau: arb
    inner_arcs: list[Point]
    outer_arcs: list[Point]
    phase: Point

    def slab(self, poly, axis, lo, hi):
        a, b = (1, 0) if axis == 0 else (0, 1)
        return self.clip(self.clip(poly, -a, -b, -lo), a, b, hi)

    def slabs(self, poly, axis, count):
        if not poly:
            return
        lo = min(v[axis] for v in poly)
        hi = max(v[axis] for v in poly)
        step = (hi-lo)/count
        for i in range(count):
            region = self.slab(poly, axis, lo+i*step, lo+(i+1)*step)
            if region:
                yield region

    def taylor(self, poly, approximate):
        xmin, xmax = min(x for x, _ in poly), max(x for x, _ in poly)
        ymin, ymax = min(y for _, y in poly), max(y for _, y in poly)
        x0, y0 = (xmin+xmax)/2, (ymin+ymax)/2
        h = max(xmax-xmin, ymax-ymin)/2
        error = self.curvature*h*h + 2*h/DERIVATIVE_GRID + F(1, VALUE_GRID)
        require(error < EPSILON, "Taylor error exceeds station tolerance")
        factors = [acb(0, self.tau*ball(v)).exp() for v in (x0, x0-y0, y0)]
        lower, upper = poly, poly
        for coefficients in self.coefficients:
            a, b, c = [z*f for z, f in zip(coefficients, factors, strict=True)]
            value = approximate(2*(a+b+c-sum(coefficients)).real, VALUE_GRID)
            dx = approximate(-2*self.tau*(a+b).imag, DERIVATIVE_GRID)
            dy = approximate(-2*self.tau*(c-b).imag, DERIVATIVE_GRID)
            intercept = value-dx*x0-dy*y0
            lower = self.cut_station(lower, dx, dy, intercept, EPSILON-error)
            upper = self.cut_station(upper, dx, dy, intercept, EPSILON+error)
        return lower, upper, error

    def cut_station(self, poly, dx, dy, intercept, width):
        return self.clip(self.clip(poly, dx, dy, width-intercept), -dx, -dy, width+intercept)

    def flavor_area(self, poly, outer):
        if not poly:
            return F(0)
        intercept_lo, intercept_hi = self.phase
        lifts = [M*x + N*y for x, y in poly]
        total = F(0)
        for lo, hi in self.outer_arcs if outer else self.inner_arcs:
            if outer:
                lo, hi = lo-intercept_hi, hi-intercept_lo
            else:
                lo, hi = lo-intercept_lo, hi-intercept_hi
            require(0 < hi-lo < F(1, 2), "nonempty flavor slab narrower than one period")
            for lift in range(ceil(min(lifts)-hi), floor(max(lifts)-lo)+1):
                region = self.clip(self.clip(poly, -M, -N, -lo-lift), M, N, hi+lift)
                total += self.area(region)
        return total

    def integrate(self, regions, approximate):
        alias_lo, alias_hi, joint_lo, joint_hi, max_error = [F(0)]*5
        # A running sum can acquire large denominators because all vertices are rational.
        # Round each area outwards before addition, at a grid far below any displayed scale.
        grid = 10**46
        for poly in regions:
            inner, outer, error = self.taylor(poly, approximate)
            alias_lo += F(floor(self.area(inner)*grid), grid)
            alias_hi += F(ceil(self.area(outer)*grid), grid)
            joint_lo += F(floor(self.flavor_area(inner, False)*grid), grid)
            joint_hi += F(ceil(self.flavor_area(outer, True)*grid), grid)
            max_error = max(max_error, error)
        require(0 <= joint_lo <= joint_hi < alias_lo <= alias_hi, "ordered areas")
        return (alias_lo, alias_hi), (joint_lo, joint_hi), max_error


def angle_slabs(geometry, candidate, band, reference_bounds, approximate):
    lo, hi = band
    d_lo, d_hi = reference_bounds
    inner = geometry.slab(candidate, 1, lo-d_lo, hi-d_hi)
    outer = geometry.slab(candidate, 1, lo-d_hi, hi-d_lo)
    lower_area, lower_joint, e_inner = geometry.integrate(geometry.slabs(inner, 0, 32), approximate)
    upper_area, upper_joint, e_outer = geometry.integrate(geometry.slabs(outer, 0, 32), approximate)
    return ((lower_area[0], upper_area[1]), (lower_joint[0], upper_joint[1]),
            max(e_inner, e_outer))


def verify_band_numerator(geometry, candidate, difference_bounds, positive, negative):
    d_lo, d_hi = difference_bounds
    phase_lo, phase_hi = geometry.phase
    arc0, arc1 = geometry.outer_arcs

    def phase_range(q_lo, q_hi):
        region = geometry.slab(candidate, 1, q_lo, q_hi)
        lifts = [M*p + N*q for p, q in region]
        return phase_lo + min(lifts), phase_hi + max(lifts)

    q_lo, q_hi = BAND[0]-d_hi, BAND[1]-d_lo
    f_lo, f_hi = phase_range(q_lo, q_hi)
    require(arc0[1] < f_lo < arc1[0] < arc1[1] < f_hi < 1+arc0[0],
            "positive band meets exactly one possible lifted arc")
    p_lo = (arc1[0]-phase_hi-max(N*q_lo, N*q_hi))/M
    p_hi = (arc1[1]-phase_lo-min(N*q_lo, N*q_hi))/M
    readings = reading_changes(geometry.coefficients, ball(p_lo).union(ball(p_hi)),
                               ball(q_lo).union(ball(q_hi)), geometry.tau)
    maximum = max(abs(value).upper() for value in readings)
    require(maximum < ball(EPSILON), "whole lifted flavor arc passes all five stations")
    width = BAND[1]-BAND[0]
    arc_lo, arc_hi = geometry.inner_arcs[1]
    exact_area_bounds = (width*(arc_hi-arc_lo)/M, width*(arc1[1]-arc1[0])/M)
    require(positive[0] <= exact_area_bounds[0] <= exact_area_bounds[1] <= positive[1],
            "positive-area fiber formula agrees with clipping")

    f_lo, f_hi = phase_range(-BAND[1]-d_hi, -BAND[0]-d_lo)
    require(arc1[1] < f_lo <= f_hi < 1+arc0[0] and negative == (0, 0),
            "entire negative-band candidate misses both flavor arcs")
    return {"positive_band_area_from_single_arc": display(exact_area_bounds, 43),
            "max_absolute_raw_difference_on_positive_arc_upper":
                fixed(enclose(maximum, 10**17)[1], 17),
            "negative_band_flavor_empty": True}


def ratio(numerator, denominator):
    return numerator[0]/denominator[1], numerator[1]/denominator[0]


def report(result):
    alias, joint, maximum_error = result
    return {
        "alias_density": display(alias, 34),
        "alias_and_flavor_density": display(joint, 34),
        "flavor_fraction_among_aliases": display(ratio(joint, alias), 16),
        "max_local_Taylor_error": display((maximum_error, maximum_error), 28),
    }


def certificate():
    require(__debug__, "run without -O to retain the published checks")
    for name, expected in HASHES.items():
        require(sha256((HERE / name).read_bytes()).hexdigest() == expected, name)
    ctx.prec, ctx.cap, ctx.threads = 256, 3, 1
    raw = run_path(str(HERE / RAW_SOURCE))
    character = run_path(str(HERE / CHARACTER_SOURCE))
    ctx.prec, ctx.cap, ctx.threads = 256, 3, 1
    raw_data = json.loads((HERE / RAW_DATA).read_bytes())
    cover_data = json.loads((HERE / COVER_DATA).read_bytes())
    require(raw_data["ordinal"] == cover_data["ordinal"] == ORDINAL, "reference ordinal")
    require(tuple(map(F, raw_data["angle_band_nanoturns"])) ==
            tuple(q*10**9 for q in BAND), "published gauge angle band")
    tau = 2*arb.pi()
    height = acb.zeta_zero(ORDINAL).imag
    theta244, theta724, theta804 = ((1-arb(k)/1734).acos() for k in (244, 724, 804))
    first = height*(theta724-theta244)/tau
    difference = height*(theta724-theta804)/tau
    first -= first.floor()
    difference -= (difference+arb(1)/2).floor()
    require(ball(BAND[0]) < difference < ball(BAND[1]), "reference in positive gauge band")
    first_bounds = enclose(first, CLOCK_GRID)
    difference_bounds = enclose(difference, CLOCK_GRID)

    inner, outer, phase, flavor = flavor_arcs(character, first, difference, tau)
    native = raw["native"]["coefficients"](arb(0), arb(0))
    require(tuple(native) == (0, 6, 9, 11, 14) and list(native) == raw_data["sites"], "station order")
    u, v, d = [acb(0, tau*w).exp() for w in (first, first-difference, difference)]
    coefficients = tuple((a*u, b*v, c*d) for a, b, c in native.values())
    radius, cutoff = (F(cover_data[k]) for k in ("retained_phase_radius", "raw_search_radius"))
    leaves = localize(coefficients, radius, cutoff, tau)
    require(leaves == cover_data["torus_cover_leaves"] and EPSILON <= cutoff, "published torus cover")
    curvature = F(raw_data["absolute_remainder_quadratic_coefficient"])
    require(all(tau**2*(abs(a)+4*abs(b)+abs(c)) < ball(curvature) for a, b, c in coefficients),
            "published Taylor curvature")
    approximate = raw["approx"]
    gradients = [
        (approximate(-2*tau*(a+b).imag, DERIVATIVE_GRID),
         approximate(-2*tau*(c-b).imag, DERIVATIVE_GRID))
        for a, b, c in coefficients
    ]
    for _ in range(3):
        error = curvature*radius**2 + 2*radius/DERIVATIVE_GRID
        poly = raw["polygon"](gradients, EPSILON+error, radius)
        radius = F(ceil(max(abs(q) for vertex in poly for q in vertex)*10**15), 10**15)
    candidate = raw["polygon"](gradients, EPSILON+curvature*radius**2 + 2*radius/DERIVATIVE_GRID, radius)
    require(all(ball(F(5, 1000)) < first+ball(x) < ball(F(495, 1000))
                or ball(F(505, 1000)) < first+ball(x) < ball(F(995, 1000))
                for x, _ in candidate), "stable gauge background")
    geom = Geometry(raw["clip"], raw["area"], coefficients, curvature, tau,
                    inner, outer, enclose(phase, CLOCK_GRID))

    raw_regions = (cell for slab in geom.slabs(candidate, 1, 192)
                   for cell in geom.slabs(slab, 0, 4))
    all_aliases = geom.integrate(raw_regions, approximate)
    positive = angle_slabs(geom, candidate, BAND, difference_bounds, approximate)
    negative = angle_slabs(geom, candidate, (-BAND[1], -BAND[0]), difference_bounds, approximate)
    absolute = (tuple(a+b for a, b in zip(positive[0], negative[0], strict=True)),
                tuple(a+b for a, b in zip(positive[1], negative[1], strict=True)),
                max(positive[2], negative[2]))
    previous = raw_data["statistics"][str(EPSILON)]
    for field, bounds in (("density", all_aliases[0]), ("in_angle_band_density", absolute[0])):
        old_lo, old_hi = map(arb, previous[field])
        require(old_lo < ball(bounds[0]) < ball(bounds[1]) < old_hi,
                f"refinement of public raw area: {field}")

    # For every q, a p interval of width 1/M covers exactly one f period.
    # Exact polygon clipping across a slanted period must recover the arc lengths.
    band_width = BAND[1]-BAND[0]
    period = [(F(0), F(0)), (F(1, M), F(0)), (F(1, M), band_width), (F(0), band_width)]
    phase_width = geom.phase[1]-geom.phase[0]
    for arcs, outside in ((inner, False), (outer, True)):
        arc_length = sum(hi-lo for lo, hi in arcs)
        count = len(arcs)
        expected = arc_length + (count if outside else -count)*phase_width
        require(geom.flavor_area(period, outside) == expected*band_width/M,
                "degree-M fixed-d fiber test")
    unconditional = tuple(sum(hi-lo for lo, hi in arcs) for arcs in (inner, outer))
    require(0 < ratio(all_aliases[1], all_aliases[0])[0] and
            ratio(all_aliases[1], all_aliases[0])[1] < unconditional[0] <= unconditional[1] <
            ratio(positive[1], positive[0])[0], "conditional fractions bracket the unconditional test")
    band_check = verify_band_numerator(geom, candidate, difference_bounds, positive[1], negative[1])
    return {
        "ordinal": ORDINAL,
        "stations": list(native),
        "per_record_error": "0.00001",
        "true_raw_Linf_tolerance": "0.00002",
        "signed_positive_band_nanoturns": ["93.405", "93.423"],
        "band_width_turns": fixed(band_width, 12),
        "character": [M, N],
        "reference_first_clock_turns": display(first_bounds, 30),
        "reference_signed_difference_turns": display(difference_bounds, 30),
        "flavor": flavor,
        "torus_cover_leaves": leaves,
        "rounding_grids": {"derivative": DERIVATIVE_GRID, "value": VALUE_GRID, "area": 10**46},
        "unconditional_flavor_fraction": display(unconditional, 21),
        "independent_band_numerator_check": band_check,
        "all_aliases": report(all_aliases),
        "positive_band_aliases": report(positive),
        "negative_band_aliases": report(negative),
        "absolute_band_aliases": report(absolute),
    }


if __name__ == "__main__":
    print(json.dumps(certificate(), indent=2))
