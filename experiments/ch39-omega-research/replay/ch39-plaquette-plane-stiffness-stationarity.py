"""Certify separation for all nonnegative stiffnesses of the original squares."""

from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
from runpy import run_path

from flint import arb, ctx


ROOT = Path(__file__).resolve().parent
SOURCES = {
    "ch39-magnetic-action-low-energy-density.py":
        "c14dbaf694f8956f918d49e586b6cf0f6fb9968b862e40cf82bc4a43798b7024",
    "ch39-magnetic-action-stationary-phases.py":
        "353e7a13e8b63d0150b253f054412bfac6facd8881a46d66c5dd3756ddbdd077",
    "ch39-raw-mirror-gauge-density-at-99596.py":
        "131c493679be65f80b275ce64375897588751684494d41b3860665d4e9c96382",
}
BOX_SCALE = 10**6
DERIVATIVE_SCALE = 10**3
TARGETS = {
    78596: (((747340, 747540), (257475, 257675)), (1, -1)),
    91038: (((758737, 758937), (252013, 252213)), (1, -1)),
    99596: (((252856, 253056), (746335, 746535)), (-1, 1)),
}


def load(filename):
    path = ROOT / filename
    assert sha256(path.read_bytes()).hexdigest() == SOURCES[filename], filename
    return run_path(str(path))


def rectangle(ends, denominator):
    return tuple((arb(lo)/denominator).union(arb(hi)/denominator) for lo, hi in ends)


def verify_interior(box, ends, denominator):
    for value, (lo, hi) in zip(box, ends, strict=True):
        assert arb(lo)/denominator < value < arb(hi)/denominator


def square_coefficients(square, magnetic):
    data, _, _ = square["square_replay"](magnetic)
    pairs = data["square_address_counts_by_pair"]
    labels = tuple(f"{a},{b}" for a, b in combinations(range(1, 6), 2))
    assert tuple(pairs) == labels
    merged = Counter()
    traces = {}
    for pair, modes in pairs.items():
        assert sum(count for _, _, count in modes) == 13**4
        coefficients = {(p, q): count for p, q, count in modes}
        assert len(coefficients) == len(modes)
        assert all(count > 0 for count in coefficients.values())
        merged.update(coefficients)
        traces[pair] = sum((p*p + q*q)*count for p, q, count in modes)
        assert traces[pair] > 0
    assert [(*mode, count) for mode, count in sorted(merged.items())] == data["square_address_counts"]
    assert merged[1, 0] > 0 and merged[0, 1] > 0
    # These components vanish identically by support in one angle.
    assert all(q == 0 for _, q, _ in pairs["1,2"])
    assert all(p == 0 for p, _, _ in pairs["3,4"])
    return pairs, traces, data["edge_sha256"]


def strict_lower_ticks(value):
    ticks = int((DERIVATIVE_SCALE*value).lower().ceil().unique_fmpz()) - 1
    assert arb(ticks)/DERIVATIVE_SCALE < value
    return ticks


def box_projection(pairs, derivatives, box, direction):
    a, b = direction
    projections = {}
    for pair, modes in pairs.items():
        (g0, g1), _ = derivatives(modes, box)
        projections[pair] = a*g0 + b*g1
    return projections


def projection_bounds(projections):
    each = {pair: strict_lower_ticks(value) for pair, value in projections.items()}
    assert min(each.values()) > 0
    standard = [value for pair, value in projections.items() if not pair.endswith(",5")]
    fifth = [value for pair, value in projections.items() if pair.endswith(",5")]
    assert (len(standard), len(fifth)) == (6, 4)
    total = sum(projections.values())
    orbit_bounds = [strict_lower_ticks(sum(orbit)/len(orbit)) for orbit in (standard, fifth)]
    assert min(orbit_bounds) > 0
    return {
        "each_plane_strict_lower_e3": each,
        "uniform_simplex_strict_lower_e3": min(each.values()),
        "original_equal_sum_strict_lower_e3": strict_lower_ticks(total),
        "S5_normalized_equal_strict_lower_e3": strict_lower_ticks(total/10),
        "S4_orbit_means_strict_lower_e3": orbit_bounds,
    }


def main():
    if not __debug__:
        raise SystemExit("Replay requires Python assertions")
    ctx.prec, ctx.threads = 192, 1
    low = load("ch39-magnetic-action-low-energy-density.py")
    derivatives = load("ch39-magnetic-action-stationary-phases.py")["derivatives"]
    density = load("ch39-raw-mirror-gauge-density-at-99596.py")
    magnetic = low["load"]("ch39-fifth-root-index-torus.py")
    square = low["load"]("ch39-prime-response-magnetic-fourth-moment.py")
    heights = density["load"]("squared-tower-five-representations")
    hardy_z = heights["load"]("four-high-magnetic-targets")["hardy_z"]
    pairs, traces, edge_digest = square_coefficients(square, magnetic)
    assert tuple(TARGETS) == low["WITNESSES"]
    clock_radicands = low["clock_arithmetic"]()
    slopes = tuple(speed/(2*arb.pi()) for speed in square["clocks"]())
    witnesses = {}
    projections_by_target = []
    for number, (ends, direction) in TARGETS.items():
        _, height = heights["height_certificate"](number, hardy_z)
        cut = height["cut_ticks"]
        divisor = heights["HEIGHT_SCALE"]
        height_box = (arb(cut[0])/divisor).union(arb(cut[1])/divisor)
        lifted = tuple(height_box*slope for slope in slopes)
        turns = tuple(int(angle.floor().unique_fmpz()) for angle in lifted)
        phase = tuple(angle-turn for angle, turn in zip(lifted, turns, strict=True))
        verify_interior(phase, ends, BOX_SCALE)
        projections = box_projection(pairs, derivatives, rectangle(ends, BOX_SCALE), direction)
        projections_by_target.append(projections)
        witnesses[number] = {
            "height_guard_ticks_over_2_to_24": cut,
            "height_counts": height["counts"],
            "hardy_z_signs": height["hardy_z_signs"],
            "clock_integer_parts": turns,
            "box_turn_endpoints_over_1e6": ends,
            "separator_radians": direction,
            **projection_bounds(projections),
        }
        if number == density["TARGET"]:
            x_ends, x_divisor = density["BOXES"][number], density["DIVISOR"]
            assert (cut, height["counts"], height["hardy_z_signs"]) == density["ZERO_GUARDS"][number]
            x = rectangle(x_ends, x_divisor)
            verify_interior(phase, x_ends, x_divisor)
            verify_interior(x, ends, BOX_SCALE)
            area = Fraction((x_ends[0][1]-x_ends[0][0])*(x_ends[1][1]-x_ends[1][0]), x_divisor**2)
            assert area == Fraction(9, 2**48)
            mirror_x = {
                "target_index": number,
                "fixed_reference_index": density["REFERENCE"],
                "box_turn_endpoints": x_ends,
                "box_turn_denominator": x_divisor,
                "separator_radians": direction,
                "inherited_certificate": "ch39-raw-mirror-gauge-density-at-99596.py",
                "Haar_measure_and_numbered_density": str(area),
                "stationary_intersection_with_X_density": 0,
                **projection_bounds(box_projection(pairs, derivatives, x, direction)),
            }
    joint = {
        pair: strict_lower_ticks(sum(row[pair] for row in projections_by_target))
        for pair in pairs
    }
    assert min(joint.values()) > 0
    print(json.dumps({
        "source_sha256": SOURCES,
        "edge_sha256": edge_digest,
        "square_address_counts_by_plane": pairs,
        "origin_Hessian_trace_by_plane_radians": traces,
        "clock_quadratic_radicands": clock_radicands,
        "targets": witnesses,
        "shared_weights": {
            "stacked_separator_radians": [row["separator_radians"] for row in witnesses.values()],
            "each_plane_strict_lower_e3": joint,
            "uniform_simplex_strict_lower_e3": min(joint.values()),
            "feasible": False,
        },
        "original_raw_mirror_X": mirror_x,
    }, sort_keys=True, allow_nan=False))


if __name__ == "__main__":
    main()
