#!/usr/bin/env python3
"""Certify the fixed-connection 609-route vacua of the mass/CP phase branches."""

from fractions import Fraction as F
from functools import cache
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

from flint import arb, ctx


SOURCES = {
    "ch39-finite-routed-wilson-trace.py":
        "172df6849f70abccbaf823113bfd0e31db5d6df22e68b6914c7eeaf5e3f218d9",
    "ch39-two-prime-mass-cp-routing.py":
        "f126e8f2044199bbc62aa2d0d60f7c69a8af9436605c71b1edc26a2595ccb4e4",
}
ROOTS = {
    "ideal": (F("6.89926"), F("6.89928")),
    "high": (F("6.87357"), F("6.87362")),
    "low": (F("0.0000817165"), F("0.0000817168")),
}
NEAR_END = F("17.25")
COMMON = F("26.65176")
CURVATURE_EDGES = tuple(map(F, ("6.85", "6.875", "6.9", "6.925", "6.95")))
EXTERIOR_EDGES = (
    tuple(map(F, ("0", "3", "5", "6", "6.5", "6.72", "6.81", "6.85"))),
    tuple(map(F, ("6.95", "7", "7.09", "7.25", "7.6", "8.25", "9.5", "12", "17.25"))),
)


def require(condition, label):
    if not condition:
        raise ArithmeticError(label)


def ball(value):
    value = F(value)
    return arb(value.numerator) / value.denominator


def endpoints(value, places):
    scale = 10**places
    return [int(bound.unique_fmpz()) for bound in
            ((value.lower() * scale).lower().floor(), (value.upper() * scale).upper().ceil())]


def load(name):
    path = Path(__file__).resolve().with_name(name)
    require(sha256(path.read_bytes()).hexdigest() == SOURCES[name], f"source digest: {name}")
    return run_path(str(path))


def mass_branches(mass):
    h = (1 - mass["RHO"]) / (1 + mass["RHO"])
    require(mass["RHO"] == F(1, 2500) and mass["J"] == F(3, 100000), "model mass and signed CP")
    coefficients = mass["polynomial"](h)
    boxes = mass["isolate"](coefficients)
    denominator = mass["ROOT_DENOMINATOR"]
    intervals = tuple(tuple(F(point, denominator) for point in box) for box in boxes)
    require(intervals[0][1] < -1, "unphysical cubic root")
    branches = {}
    for label, (a, b) in zip(("low", "high"), intervals[1:], strict=True):
        require(-1 < a < b < (3*h - 1)/2, "strict positive-weight domain")
        c = ball(a).union(ball(b))
        radius = ((1+c)/2).sqrt()
        phase = c.acos() / (2*arb.pi())
        # Compute the two signed witnesses from the Gram eigenvalue ratio and CP.
        q = (1 + 2*c)/3
        beta = ((ball(h)**2 - q**2)/(1 - q**2)).sqrt()
        sine = (1 - c**2).sqrt()
        require(0 < beta < 1 and (beta*sine/(6*(2+c)*ball(h))).contains(ball(mass["J"])),
                "both signs of the phase admit positive weights for positive J")
        branches[label] = c, radius, phase
    require(0 < branches["low"][1] < branches["high"][1] < 1, "radius ordering")
    return branches, coefficients, boxes


class Potential:
    def __init__(self, routed, stiffness, radius):
        self.routed = routed
        self.stiffness = stiffness
        self.k_lower, self.k_upper = map(ball, routed["STIFFNESS"])
        self.lam = ball(routed["LAMBDA"])
        self.scale = (self.lam * 10**9)**2
        self.radius = radius
        self.marks = routed["SENDERS"] * routed["RECEIVERS"]
        self.n = routed["SENDERS"] * self.marks
        require((self.marks, self.n) == (609, 12789), "full original finite trace")

    def tilt(self, angle):
        return self.radius * self.routed["tilt"](angle)

    @cache
    def moments(self, angle, curvature=False):
        return self.routed["trace"](self.marks, self.tilt(angle), curvature=curvature)

    def slope(self, angle):
        t = ball(angle) / 10**9
        response = self.moments(angle)[1]
        return self.stiffness*t - 2*arb.pi()*self.lam*self.radius*(arb.pi()*t).cos()*response

    def trial(self, angle):
        # Energy in units of 10^-18 M_KK^4, per source.
        return self.stiffness * ball(angle)**2/2 - self.scale*self.moments(angle)[0]

    def convex_near_high(self):
        floors = []
        points = tuple(self.moments(a, True) for a in CURVATURE_EDGES)
        for a, b, (_, ra, va), (_, rb, vb) in zip(
            CURVATURE_EDGES[:-1], CURVATURE_EDGES[1:], points[:-1], points[1:], strict=True
        ):
            half_change = (rb - ra)/2
            require(half_change > 0, "positive Gibbs response variation")
            variance = (max(va.upper(), vb.upper()) + self.n*half_change**2) * (
                self.n*(self.tilt(b)-self.tilt(a))*half_change/2).exp()
            floors.append((self.k_lower - (2*arb.pi()*self.radius)**2*variance).lower())
        return min(floors)

    def convex_near_low(self):
        # The random total average Y stays in [-1/2,1] for every route.
        return (self.k_lower - (2*arb.pi()*self.radius)**2 * (9*self.n)/16).lower()

    def exterior_high(self, trial):
        chord_error = ball("1e-14")
        require(2*self.radius*(arb.pi()*ball(NEAR_END)/10**9)**3/(6*self.lam) < chord_error,
                "uniform sine deviation on each exterior chord")
        require(EXTERIOR_EDGES[0][0] == 0 and EXTERIOR_EDGES[1][-1] == NEAR_END and
                EXTERIOR_EDGES[0][-1] == CURVATURE_EDGES[0] and
                EXTERIOR_EDGES[1][0] == CURVATURE_EDGES[-1], "closed cover")

        @cache
        def log_trace(angle):
            return arb(0) if angle == 0 else self.moments(angle)[0]

        margins = []
        def exclude(a, b, depth=0):
            ya, yb = ball(a), ball(b)
            ka, kb = log_trace(a), log_trace(b)
            slope = self.scale*(kb-ka)/(yb-ya)
            intercept = self.scale*(ka + chord_error) - slope*ya
            vertex = slope/self.k_lower
            if vertex < ya or vertex > yb:
                y = ya if vertex < ya else yb
                lower = self.k_lower*y**2/2 - slope*y - intercept
            else:
                lower = -slope**2/(2*self.k_lower) - intercept
            if lower > trial:
                margins.append((lower - trial).lower())
                return
            require(depth < 8, f"unresolved strict exterior energy exclusion on [{a}, {b}]")
            midpoint = (a+b)/2
            exclude(a, midpoint, depth+1)
            exclude(midpoint, b, depth+1)

        for edges in EXTERIOR_EDGES:
            for a, b in zip(edges[:-1], edges[1:], strict=True):
                exclude(a,b)
        return margins

    def certify(self, branch):
        left, right = ROOTS[branch]
        convex_zone = (F(0), self.routed["INNER"]*10**9) if branch == "low" else (
            CURVATURE_EDGES[0], CURVATURE_EDGES[-1])
        require(convex_zone[0] < left < right < convex_zone[1], "root lies inside convex zone")
        curvature = self.convex_near_low() if branch == "low" else self.convex_near_high()
        require(curvature > 0, f"positive curvature on {branch} zone")
        slopes = self.slope(left), self.slope(right)
        require(slopes[0] < 0 < slopes[1], f"{branch}: strict root signs {slopes}")
        middle = (left + right)/2
        trial = self.trial(middle)
        require(trial < 0, f"{branch}: negative trial energy")
        # Monotone H' bounds the energy drop from the midpoint to any minimizer.
        drop = ball((right-left)/2)*10**9*max(v.abs_upper() for v in slopes)
        energy = trial + (-drop).union(arb(0))
        margins = [] if branch == "low" else self.exterior_high(trial)
        require(self.k_lower * ball(NEAR_END)/10**9 > 2*arb.pi()*self.lam*self.radius and
                ball("4.2566196")*ball(self.routed["INNER"]) > 2*arb.pi()*self.lam*self.radius and
                ball(".0081858")*ball(self.routed["OUTER"]) > 2*arb.pi()*self.lam*self.radius,
                "restoring derivative and far-zone positive energy")
        output = {
            "angle_nanoturns": [str(float(x)) for x in (left, right)],
            "curvature_zone_nanoturns": [str(float(x)) for x in convex_zone],
            "curvature_floor_ticks_1e6": endpoints(curvature, 6)[0],
            "endpoint_derivative_ticks_1e20": [endpoints(v, 20) for v in slopes],
            "exterior_chord_count": len(margins),
            "exterior_min_energy_margin_ticks_1e25": endpoints(min(margins), 7)[0] if margins else None,
            "vacuum_energy_ticks_1e30": endpoints(energy, 12),
        }
        print(f"{branch}: angle={output['angle_nanoturns']}, H*10^18={energy.str(18)}", flush=True)
        return output, energy


def certify_flow(routed):
    previous = routed["load"]("ch39-berend-c3-minimum-count-temperature.py")
    count = routed["load"](previous["SOURCE"])
    wall = routed["load"]("ch39-c5-wall-angle-all-scale.py")
    _, low = count["sources"]()
    wall["make_flow"]()  # Check scalar tails, shifted stable gaps and the integer-wall gap.
    flow = count["make_flow"](low)
    top = routed["TOP"]
    high = ROOTS["high"]
    low_angle = tuple(x/10**9 for x in ROOTS["low"])
    tol = ball(routed["TOL"])
    require(top == previous["TOP"] == wall["TOP"] and routed["TOL"] == previous["TOL"] and
            routed["TOL"] == wall["THRESHOLD"] and (flow.kk, flow.mu0) == (2*10**16, 1000),
            "same matter, gauge inputs and physical scale")
    require(routed["GAUGE_WINDOW"][0] < high[0] < high[1] < routed["GAUGE_WINDOW"][1] and
            0 < low_angle[0] < low_angle[1] < low["RADIUS"], "checked angular tower domains")
    require((arb(10**13)/flow.mu0).log() < ball(COMMON) < flow.end, "common time inside window")
    top_edges = [top[0]+k*(top[1]-top[0])/8 for k in range(9)]
    rows = []
    for a, b in zip(top_edges[:-1], top_edges[1:], strict=True):
        root, gap, spread = previous["integrate"](flow, high, (a, b),
                                                 find_root=True, fixed_time=COMMON)
        require(abs(gap) < tol and spread is not None and spread < tol, "high branch all-top pass")
        rows.append((root, gap, spread))
    low_flow = low["make_flow"](*(low["load"](low[key]) for key in ("PRIOR", "FIXED", "GROUP")))
    cut, failure = low_flow.certify(*low_angle)
    require(cut is not None, f"low branch full-window exclusion: {failure}")
    time, floor = cut
    require(floor > ball(low["REPORTED_FLOOR"]) > tol, "low branch full-window strict floor")
    print(f"gauge: max high common spread < {max(row[2] for row in rows).str(14)}; "
          f"low full-window spread > {floor.str(14)}", flush=True)
    return {
        "top_band": [str(float(x)) for x in top],
        "window_GeV": [10**13, 10**15],
        "common_time": str(float(COMMON)),
        "common_scale_GeV": endpoints(flow.mu0*ball(COMMON).exp(), 0),
        "high_top_cells": [{
            "top_interval": [str(float(x)) for x in (a, b)],
            "optimal_time_ticks_1e8": endpoints(root, 8),
            "optimal_signed_gap_ticks_1e8": endpoints(gap, 8),
            "common_spread_ceiling_ticks_1e8": int(endpoints(spread, 8)[1]),
        } for a, b, (root, gap, spread) in zip(top_edges[:-1], top_edges[1:], rows, strict=True)],
        "low_cut_time": str(float(time.mid())),
        "low_spread_floor_ticks_1e8": endpoints(floor, 8)[0],
    }


def screen_new(mass, phase, left, right):
    delta = (1-arb(804)/1734).acos() - (1-arb(724)/1734).acos()
    rate = arb("1.5").log()/delta
    speed = delta/(2*arb.pi())
    height = mass["HEIGHT_LIMIT"]
    word = mass["WORD"]
    kmax = mass["integer"]((height*speed+right).floor())
    center, half_width = (left+right)/2, (right-left)/2
    rate_word = mass["nearest_word"](rate)
    radius = mass["integer"]((word*(rate*half_width + phase.rad() +
                                   ball(F(kmax+1,2*word)))).upper().ceil())
    rows = []
    for sign_d in (-1,1):
        for sign_p in (-1,1):
            offset = mass["nearest_word"](-sign_d*rate*center-sign_p*phase.mid())
            count = mass["circle_count"](kmax+1, rate_word, offset, radius)
            rows.append([sign_d, sign_p, offset, radius, count])
    return {"height_limit": height, "windings_inclusive": [0,kmax], "word_modulus": word,
            "rate_word": rate_word, "row_fields": ["angle_sign","phase_sign","offset","radius","count"],
            "rows": rows}


def main():
    ctx.prec, ctx.threads = 192, 1
    routed, mass = (load(name) for name in SOURCES)
    branches, coefficients, boxes = mass_branches(mass)
    stiffness = routed["matter_bounds"]()
    routed["check_one_mark"]()
    results, energies = {}, {}
    for label, radius in (("ideal", arb(1)), ("high", branches["high"][1]),
                          ("low", branches["low"][1])):
        potential = Potential(routed, stiffness, radius)
        results[label], energies[label] = potential.certify(label)
    old_box = routed["ANGLES"]
    require(ROOTS["high"][1] < old_box[0] < old_box[1] < CURVATURE_EDGES[-1],
            "original ideal root box lies to the right of the new root")
    for label, (c, radius, phase) in branches.items():
        angles = tuple(ball(x)/10**9 for x in ROOTS[label])
        results[label]["c_ticks_1e24"] = endpoints(c, 24)
        results[label]["r_ticks_1e21"] = endpoints(radius, 21)
        results[label]["phase_abs_turns_ticks_1e21"] = endpoints(phase, 21)
        results[label]["new_angle_height_screen"] = screen_new(mass, phase, *angles)

    energy_differences = {}
    for larger, smaller in (("high", "ideal"), ("low", "ideal"), ("low", "high")):
        difference = energies[larger] - energies[smaller]
        require(difference > 0, "strict vacuum energy ordering")
        energy_differences[f"{larger}_minus_{smaller}"] = endpoints(difference, 12)
    report = {
        "primitive_polynomial_ascending": coefficients,
        "cosine_ticks_1e24": boxes,
        "branches": results,
        "differences_in_vacuum_energies_ticks_1e30": energy_differences,
        "gauge": certify_flow(routed),
    }
    Path(__file__).with_suffix(".json").write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(json.dumps(report, indent=2, sort_keys=True), flush=True)


if __name__ == "__main__":
    main()
