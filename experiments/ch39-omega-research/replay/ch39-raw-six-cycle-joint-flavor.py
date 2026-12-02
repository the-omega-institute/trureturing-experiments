"""Arb certificate for a six-edge raw Wilson loop on the 19-site shell."""

from collections import Counter
from contextlib import redirect_stdout
from dataclasses import dataclass
from hashlib import sha256
from itertools import permutations
import json
from pathlib import Path
from runpy import run_path
import sys

from flint import acb, arb, ctx

HERE = Path(__file__).resolve().parent
CYCLE = (0, 7, 2, 9, 12, 13)
ANGLE_BOUNDS = (".02380213024", ".02383476954")
SOURCES = {
    "ch39-arc-relative-determinant.py": "cc2bf7bac23a83d664c5e67c74ccc696ee489912a90ba901c946e4cf1e08059b",
    "ch39-two-fixed-mass-actual-zeros.py": "674c5728b57fd65c313c098069693a6f127e72a6e6bf361a91399182f95868e6",
    "ch39-two-gauge-zeros-minimal-flavor-character.py": "c20b1a436e6e927c8fc5d32f2e672f2e052ca84cbb831744b3a073d3a4484dbf",
    "ch39-chiral-neutral-flavor-phase.py": "891e3439f4b50c84180c2c351ab48601f9fc9692e9c203252cc10ae4c820ba12",
}


@dataclass(frozen=True)
class Clock:
    ordinal: int
    first: arb
    difference: arb


def require(condition, label):
    if not condition:
        raise ArithmeticError(label)


def check_inputs():
    for name, digest in SOURCES.items():
        require(sha256((HERE / name).read_bytes()).hexdigest() == digest, name)


def enclosure(value, digits):
    """Return integer endpoints in units of 10**(-digits)."""
    scaled = value * 10**digits
    return [int(scaled.lower().floor().unique_fmpz()),
            int(scaled.upper().ceil().unique_fmpz())]


def strict_spread(state):
    first, second = state[3:5]
    return max(abs(value).upper() for value in (first, second, first + second))


def clocks_and_gauge(geometry, tau):
    name = "ch39-two-fixed-mass-actual-zeros.py"
    reference = run_path(str(HERE / name))
    for name, digest in reference["DIGESTS"].items():
        reference["check_source"](name, digest)
    body = run_path(str(HERE / reference["BODY"]))
    top = body["top"]
    source_name = "ch39-adjacent-fixed-kk-coupled-two-loop-threshold-flow.py"
    source = body["checked_source"](source_name, top["prior"]["SOURCES"][source_name])
    family = [field[:3] for field in reference["FIELDS"][:5]]
    sectors = ((source["SM_BETA"], source["SM_MATRIX"]),
               *(body["scalar_coefficients"](row[:3], row[3], source) for row in reference["FIELDS"]),
               *(source["dirac_group"]((rep,)) for rep in family))
    old_name = "ch39-periodic-scalars-zero-wilson-crossing.py"
    gap_name = "ch39-small-wilson-angle-excludes-all-common-matching-windows.py"
    old = body["checked_source"](old_name, top["prior"]["SOURCES"][old_name])
    gap = body["checked_source"](gap_name, top["prior"]["SOURCES"][gap_name])
    for name, digest in gap["SOURCE_HASHES"].items():
        gap["verify_source"](name, digest)
    half_root, direction_norm, _, trace_five = gap["exposure_constants"]()
    displacement = 6 * direction_norm * arb("9.35e-8")
    require((half_root - displacement)**2 > arb(".11998") and displacement < half_root,
            "shifted Dirac gap")
    require((1 - displacement)**2 > arb(".99") and displacement < 1, "shifted scalar gap")
    heat = (arb(2 * 10**13) * (-arb("26.906")).exp())**2
    require(heat > 5, "heat trace time")
    tails = old["flat_tail"](arb(".99") * heat), trace_five * (-arb(".11998") * (heat - 5)).exp()
    flow_class = reference["make_flow_class"](top, sectors, *top["top_coefficients"](source), *tails)
    ctx.prec, ctx.cap = 256, 3

    pure = (
        (991831665, 3269801, ("369001755.9375", "369001755.953125"),
         (".05990852854026309", ".05990852854026310"), ("9.18359228730e-8", "9.18359228732e-8"), ".0599"),
        (1939980794, 6164177, ("695636259.5", "695636259.5078125"),
         (".38231537279099352", ".38231537279099353"), ("-9.19088329782e-8", "-9.19088329780e-8"), ".1176"),
    )
    gauges, clocks = [], []
    for index, (ordinal, lift, endpoints, first_bounds, diff_bounds, stability) in enumerate(
            (*pure, *reference["ZEROS"])):
        left, right = map(arb, endpoints)
        require(left.is_exact() and right.is_exact(), "exact dyadic height cuts")
        counts = [t.zeta_nzeros() for t in (left, right)]
        require(all(a.is_exact() and a == b for a, b in zip(counts, (ordinal-1, ordinal), strict=True)),
                f"total counts at {ordinal}")
        signs = [reference["hardy_sign"](t) for t in (left, right)]
        require(signs[0] == -signs[1], f"Hardy sign change at {ordinal}")
        cut_bounds = enclosure(left, 10)[0], enclosure(right, 10)[1]
        for _ in range(86):
            mid = (left + right)/2
            require(mid.is_exact(), "exact height bisection")
            if reference["hardy_sign"](mid) == signs[0]:
                left = mid
            else:
                right = mid
        height = left.union(right)
        phase = height * geometry["a"] / tau
        integer = phase.floor().unique_fmpz()
        require(integer is not None, "first-clock floor")
        u = phase - int(integer)
        d = lift - height * ((geometry["b"] - geometry["a"]) / tau)
        require(arb(first_bounds[0]) < u < arb(first_bounds[1]) and
                arb(diff_bounds[0]) < d < arb(diff_bounds[1]), f"clock boxes at {ordinal}")
        require(abs(d) < arb("9.35e-8") and
                all(abs(u - wall) > arb(stability) for wall in (arb(0), arb(1)/2, arb(1))),
                f"nearest difference lift and stable first clock at {ordinal}")
        clocks.append(Clock(ordinal, u, d))
        pure_gauge = index < len(pure)
        end = arb("26.9053541" if pure_gauge else reference["STOP"])
        require(end < arb("26.906"), "maximum time for tower bounds")
        y_top = arb(".8616") if pure_gauge else arb(".8573").union(arb(".8659"))
        flow = flow_class(d, y_top)
        if pure_gauge:
            flow.c = (arb(0),) * len(flow.c)
        state = (*flow.initial_gauge, flow.initial_gauge[0]-flow.initial_gauge[1],
                 flow.initial_gauge[1]-flow.initial_gauge[2], flow.initial_top)
        time, step = arb(0), arb(1)/128
        steps = int((end/step).lower().floor().unique_fmpz())
        for _ in range(steps):
            state = flow.advance(time, step, state)
            time += step
        require(0 < end-time < step, "final Taylor step")
        state = flow.advance(time, end-time, state)
        spread = strict_spread(state)
        minimum = min(value.lower() for value in state[:3])
        require(minimum > 10 and spread < arb(".001"),
                f"gauge match at {ordinal}, A_i>{minimum}, spread<{spread}")
        gauges.append({
            "ordinal": ordinal, "case": "pure gauge" if pure_gauge else "full top band",
            "height_cuts_e10": cut_bounds, "hardy_signs": signs, "zero_counts": [ordinal-1, ordinal],
            "height_e23": enclosure(height, 23), "first_clock_e23": enclosure(u, 23),
            "difference_clock_e30": enclosure(d, 30), "difference_lift": lift,
            "log_scale": "26.9053541" if pure_gauge else reference["STOP"],
            "scale_gev": enclosure(reference["M0"]*end.exp(), 0),
            "inverse_coupling_e9": [enclosure(value, 9) for value in state[:3]],
            "spread_upper_e9": enclosure(spread, 9)[1],
        })
    return clocks, gauges


def directed_graph(geometry, tau):
    labels, arcs = geometry["sites"], {}
    neighbors = [[] for _ in labels]
    for i, j, chord, unit in geometry["edges"]:
        sign = int(chord == 200)
        positive_real = (-1 if sign else 1) * unit
        require(positive_real.real > 0, "pole factor has an unambiguous lift")
        phase = positive_real.arg()/tau + arb(sign)/2
        require(abs(acb(0, tau*phase).exp() - unit) < arb("1e-53"), "lifted raw edge phase")
        a, b = int(chord == 724), int(chord == 804)
        arcs[i, j] = a, b, phase, unit
        arcs[j, i] = -a, -b, -phase, unit.conjugate()
        neighbors[i].append(j)
        neighbors[j].append(i)
    require(len(labels) == 19 and len(arcs) == 270, "19-site shell graph")
    return labels, arcs, neighbors


def loop(arcs, cycle):
    edges = [arcs[i, j] for i, j in zip(cycle, cycle[1:]+cycle[:1], strict=True)]
    first, second, phase = (sum(edge[k] for edge in edges) for k in range(3))
    holonomy = acb(1)
    for _, _, _, unit in edges:
        holonomy *= unit
    return first, second, phase, holonomy


def simple_cycles(neighbors):
    def extend(path):
        start, end = path[0], path[-1]
        if len(path) >= 3 and start in neighbors[end] and path[1] < end:
            yield path
        if len(path) < 5:
            for vertex in neighbors[end]:
                if vertex > start and vertex not in path:
                    yield from extend((*path, vertex))

    for vertex in range(len(neighbors)):
        yield from extend((vertex,))


def lift_distance(phase, outer):
    # Near half-turn ties use a shifted floor. One tested lift suffices:
    # the entire residual is in (-3/4, 3/4), and outer is below 1/4.
    lift = (phase + arb(1)/2).floor().unique_fmpz()
    if lift is None:
        lift = (phase + arb(1)/4).floor().unique_fmpz()
    require(lift is not None, "unique floor for the selected shift")
    distance = abs(phase - int(lift))
    require(distance < arb(3)/4 and outer < arb(1)/4, "unique possible allowed lift")
    return distance


def exclude_short_loops(arcs, neighbors, clocks):
    low, high = map(arb, ANGLE_BOUNDS)
    totals = Counter()
    margins = [arb(1)] * len(clocks)
    for i, j in arcs:
        require(i != j, "no one-edge closed walk")
        if i < j:
            a, b, phase, raw = loop(arcs, (i, j))
            require((a, b) == (0, 0) and phase.contains(0) and raw.contains(1), "inverse arcs")
            totals[2, "constant"] += 1
    require(0 < low, "zero phase fails the necessary angle window")
    for cycle in simple_cycles(neighbors):
        a, b, phase, _ = loop(arcs, cycle)
        m, n = a+b, -b
        kind = "first_clock" if m else "difference_clock" if n else "constant"
        key = len(cycle), kind
        totals[key] += 1
        distances = [lift_distance(phase+m*clock.first+n*clock.difference, high) for clock in clocks]
        for index, distance in enumerate(distances):
            gap = max((low-distance).lower(), (distance-high).lower())
            require(gap > 0, f"unexcluded short cycle {cycle} at {clocks[index].ordinal}")
            margins[index] = min(margins[index], gap)
    require([sum(count for (n, _), count in totals.items() if n == k) for k in (2, 3, 4, 5)]
            == [135, 529, 5025, 47700], "simple cycles and backtracks counted")
    return {"cycles": [{"length": k, "character": kind, "excluded": v}
                       for (k, kind), v in sorted(totals.items())],
            "minimum_exclusion_margin_lower_e12": {str(clock.ordinal): enclosure(margin, 12)[0]
                for clock, margin in zip(clocks, margins, strict=True)}}


def certify_flavor(geometry, tau, clocks):
    model = run_path(str(HERE / "ch39-two-gauge-zeros-minimal-flavor-character.py"))
    cp = run_path(str(HERE / "ch39-cp-ensemble-test.py"))
    ctx.prec, ctx.cap = 256, 3
    probability, signed_cp, reference, coeff_a, coeff_b = model["flavor_model"]()
    flavor = cp["flavor"]
    ctx.prec, ctx.cap = 256, 3
    model["verify_angular_window"](probability, reference, coeff_a, coeff_b)
    u_ref, j_ref = probability(reference)[0], signed_cp(reference)
    matrix = flavor["reference_matrix"]()
    ctx.prec, ctx.cap = 256, 3
    labels, arcs, neighbors = directed_graph(geometry, tau)
    short = exclude_short_loops(arcs, neighbors, clocks[2:])
    a, b, delta, raw = loop(arcs, CYCLE)
    require((a, b) == (1, -1) and arb(".02380402282309816570552714") < delta <
            arb(".02380402282309816570552715"), "selected raw cycle")
    require(abs(acb(0, tau*delta).exp()-raw) < arb("1e-52"), "raw rather than normalized phase")
    flavors = []
    for clock in clocks:
        wilson = raw * acb(0, tau*clock.difference).exp()
        phase, c = flavor["singlet_at"]({724: wilson, 804: acb(1)})
        u, j = probability(c)[0], signed_cp(c)
        direct, _, direct_j = cp["matrix_readings"](matrix, phase)
        require(u.overlaps(direct[6]) and j.overlaps(direct_j), "Yukawa matrix cross-check")
        error_u, error_j = abs(u/u_ref-1), abs(j/j_ref-1)
        require(error_u < arb(".000891") and error_j < arb(".000544"), "four joint witnesses")
        flavors.append({"ordinal": clock.ordinal, "flavor_coordinate_e23": enclosure(c, 23),
                        "relative_u_error_e12": enclosure(error_u, 12),
                        "relative_j_error_e12": enclosure(error_j, 12)})

    orbit = []
    for perm in permutations(range(3)):
        inversions = sum(perm[i] > perm[j] for i in range(3) for j in range(i+1, 3))
        sign = (-1)**inversions
        image = tuple(labels.index(tuple(labels[v][j] for j in perm)) for v in CYCLE)
        # Parity acts on each pole determinant. Signed edge factors survive conjugation.
        for start, end, x, y in zip(CYCLE, CYCLE[1:]+CYCLE[:1], image, image[1:]+image[:1], strict=True):
            orig, transformed = arcs[start, end], arcs[x, y]
            expected = orig[3] if sign == 1 else orig[3].conjugate()
            require(abs(transformed[3]-expected) < arb("1e-53"), "permuted raw edge")
        a, b, _, transformed = loop(arcs, image)
        require((a, b) == (1, -1), "permuted clock exponents")
        expected = raw if sign == 1 else raw.conjugate()
        require(abs(transformed-expected) < arb("1e-52"), "permuted raw cycle")
        orbit.append({"permutation": perm, "parity": sign, "cycle": (*image, image[0])})
    require(len({row["cycle"] for row in orbit}) == 6 and sum(row["parity"] for row in orbit) == 0,
            "full coordinate permutation orbit")

    angle_limit = tau * arb(".001")
    # Cosine lies between its endpoint and 1. Sine is enclosed over the full interval.
    c_orbit = (tau*delta).cos() * (
        coeff_a*angle_limit.cos().union(arb(1)) + coeff_b*arb(0, angle_limit.upper()).sin()
    )
    domain = c_orbit.union(reference)
    displacement = abs(c_orbit - reference)
    data = cp["two"]["spectral_data"]()
    polys = cp["cp_data"](data, matrix)
    ugap = abs(probability(domain)[1])*displacement/u_ref
    jgap = abs(cp["cp_value"](domain, polys, jet=True)[1])*displacement/j_ref
    require(ugap < arb(".000886") and jgap < arb(".000542"), "whole S3 interval errors")
    return {"minimum_length": 6, "cycle": (*CYCLE, CYCLE[0]), "edge_clock_exponents": [1, -1],
            "raw_geometry_turns_e26": enclosure(delta, 26),
            "short_loop_exclusion": short, "permutation_orbit": orbit,
            "witnesses": flavors, "orbit_average": {"radius_turns": ".001",
                "relative_u_error_upper_e9": enclosure(ugap, 9)[1],
                "relative_j_error_upper_e9": enclosure(jgap, 9)[1]}}


def main():
    require(__debug__, "Run without -O to retain the imported certificate's checks.")
    check_inputs()
    ctx.prec, ctx.cap, ctx.threads = 256, 3, 1
    with redirect_stdout(sys.stderr):
        geometry = run_path(str(HERE / "ch39-arc-relative-determinant.py"))
        ctx.prec = 256
        tau = 2*arb.pi()
        clocks, gauges = clocks_and_gauge(geometry, tau)
        result = certify_flavor(geometry, tau, clocks)
    result.update({"gauge": gauges, "source_sha256": SOURCES})
    print(json.dumps(result, ensure_ascii=False, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
