"""Replay the compact U(1) cut costs using integer cochains and exact times."""

import json
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations, product


PIN = "930dabf77e6c694a2ffb4a6ee7de72c26f4c93aa"
PERIOD = 13
AREA = PERIOD**2
AXES = tuple(range(4))
PLANES = tuple(combinations(AXES, 2))
CUBES = tuple(combinations(AXES, 3))
SITES = tuple(product(range(PERIOD), repeat=4))
NEIGHBORS = tuple(
    tuple(
        site + (((point[axis] + 1) % PERIOD) - point[axis]) * PERIOD**(3 - axis)
        for site, point in enumerate(SITES)
    )
    for axis in AXES
)
SLICE_AXES = {plane: tuple(axis for axis in AXES if axis not in plane) for plane in PLANES}
SLICE_INDEX = {
    plane: tuple(PERIOD * point[k] + point[l] for point in SITES)
    for plane, (k, l) in SLICE_AXES.items()
}


def pfaffian(periods):
    p12, p13, p14, p23, p24, p34 = periods
    return p12 * p34 - p13 * p24 + p14 * p23


def flavor_target(periods):
    # The three singleton weights recover n, signed k and c1(B)^2 / 2.
    up, down, electron = (3, 3, 3)
    n = Fraction(3 * electron + 2 * up - 5 * down, 30)
    signed_k = Fraction(3 * electron - 8 * up + 5 * down, 30)
    target = down - n - signed_k
    assert (n, signed_k, target) == (0, 0, 3)

    # With flat gauge factors every weight has flavor class z (or -z).
    assert (pfaffian(periods), pfaffian(tuple(-v for v in periods))) == (target, target)
    return int(target)


def check_minimum_period_patterns(target):
    # The proof gives l1 >= 4 and requires complementary support for two entries.
    # This range contains all l1 <= 4 solutions and all two-entry solutions for 3.
    mass_four = set()
    two_entries = set()
    for periods in product(range(-4, 5), repeat=6):
        if pfaffian(periods) != target:
            continue
        mass = sum(map(abs, periods))
        support = sum(value != 0 for value in periods)
        assert mass >= 4 and support >= 2
        if mass == 4:
            mass_four.add(periods)
        if support == 2:
            two_entries.add(periods)
    assert mass_four == two_entries and len(mass_four) == 12
    return sorted(mass_four)


def links(fluxes):
    """Integer numerators of the periodic edge phases, in units of 1/AREA."""
    numerators = [[0] * len(SITES) for _ in AXES]
    for (i, j), flux in fluxes.items():
        for site, point in enumerate(SITES):
            numerators[j][site] += flux * point[i]
            if point[i] == PERIOD - 1:
                numerators[i][site] -= flux * PERIOD * point[j]
    return numerators


def curl(link_values):
    faces = {}
    for i, j in PLANES:
        low, high = link_values[i], link_values[j]
        faces[i, j] = [
            high[next_i] - high[site] - low[next_j] + low[site]
            for site, (next_i, next_j) in enumerate(zip(NEIGHBORS[i], NEIGHBORS[j]))
        ]
    return faces


def check_corner_curls(faces, fluxes):
    for (i, j), values in faces.items():
        flux = fluxes.get((i, j), 0)
        for point, value in zip(SITES, values):
            corner = point[i] == point[j] == PERIOD - 1
            assert value == flux * (1 - AREA * corner)


def branch(raw, denominator):
    assert (2 * raw + denominator) % (2 * denominator) != 0
    return (2 * raw + denominator) // (2 * denominator)


def cut_events(left, right, start, stop, denominator=AREA, held_cut=None):
    """Enumerate the half-integers strictly between affine segment endpoints."""
    events = defaultdict(list)
    for plane in PLANES:
        for site, (a, b) in enumerate(zip(left[plane], right[plane])):
            if (plane, site) == held_cut:
                assert a == b and (2 * a + denominator) % (2 * denominator) == 0
                continue
            before, after = branch(a, denominator), branch(b, denominator)
            for level in range(min(before, after), max(before, after)):
                local_time = Fraction((2 * level + 1) * denominator - 2 * a, 2 * (b - a))
                assert 0 < local_time < 1
                sign = 1 if b < a else -1
                events[start + (stop - start) * local_time].append((plane, site, sign))
    return events


def check_closed(faces):
    for i, j, k in CUBES:
        jk, ik, ij = faces[j, k], faces[i, k], faces[i, j]
        for site, (next_i, next_j, next_k) in enumerate(
            zip(NEIGHBORS[i], NEIGHBORS[j], NEIGHBORS[k])
        ):
            assert jk[next_i] - jk[site] - ik[next_j] + ik[site] + ij[next_k] - ij[site] == 0


def check_regular(left, right, local_time, expected_fluxes):
    weight = local_time.numerator
    scale = local_time.denominator
    denominator = AREA * scale
    principal = {}
    for plane in PLANES:
        totals = [0] * AREA
        values = []
        for a, b, slice_index in zip(left[plane], right[plane], SLICE_INDEX[plane]):
            raw = (scale - weight) * a + weight * b
            phase = raw - branch(raw, denominator) * denominator
            assert -denominator < 2 * phase < denominator
            totals[slice_index] += phase
            values.append(phase)
        assert set(totals) == {expected_fluxes[plane] * denominator}
        principal[plane] = values
    check_closed(principal)
    return Fraction(max(abs(phase) for values in principal.values() for phase in values), denominator)


def check_cut_plateau(knot_curls, active_planes):
    """Replay the same endpoint change with one face held at -1 while cuts are staggered."""
    scale = 64
    denominator = scale * AREA
    offset_links = links({})

    # Add +1/8 along the oriented boundary of the 13 face at the origin.
    i, j = (0, 2)
    eighth = denominator // 8
    offset_links[i][0] += eighth
    offset_links[j][NEIGHBORS[i][0]] += eighth
    offset_links[i][NEIGHBORS[j][0]] -= eighth
    offset_links[j][0] -= eighth
    held_cut = ((i, j), 0)

    for plane in active_planes:
        i, j = plane
        for site, point in enumerate(SITES):
            if point[i] == point[j] == PERIOD - 1:
                offset_links[j][site] += SLICE_INDEX[plane][site] + 1
    offsets = curl(offset_links)
    shifted = [
        {plane: [scale * raw + offset for raw, offset in zip(faces[plane], offsets[plane])]
         for plane in PLANES}
        for faces in knot_curls
    ]

    # On the entrance and exit ramps, all other faces stay in the same branch.
    for endpoint in (0, -1):
        for plane in PLANES:
            for site, (raw, shifted_raw) in enumerate(zip(knot_curls[endpoint][plane], shifted[endpoint][plane])):
                if (plane, site) == held_cut:
                    assert raw == 0 and 2 * shifted_raw == denominator
                else:
                    assert branch(raw, AREA) == branch(shifted_raw, denominator)

    plateau_crossings = []
    times = (Fraction(1, 4), Fraction(1, 2), Fraction(3, 4))
    for segment, (start, stop) in enumerate(zip(times, times[1:])):
        events = cut_events(shifted[segment], shifted[segment + 1], start, stop, denominator, held_cut)
        assert all(len(crossings) == 1 for crossings in events.values())
        for crossings in events.values():
            plane, site, sign = crossings[0]
            assert plane == active_planes[segment] and sign == 1
            plateau_crossings.append((plane, site))
    assert (len(plateau_crossings), len(set(plateau_crossings))) == (4 * AREA, 2 * AREA)
    return {
        "held_plane": "13",
        "held_time_interval": ["1/4", "3/4"],
        "transverse_crossings_during_hold": len(plateau_crossings),
        "distinct_cut_plaquettes_including_hold": len(set(plateau_crossings)) + 1,
        "peak_simultaneous_cut_plaquettes": 2,
    }


def replay():
    first_plane, second_plane = (0, 1), (2, 3)
    knot_times = (Fraction(0), Fraction(1, 2), Fraction(1))
    knot_fluxes = ({}, {first_plane: 1}, {first_plane: 1, second_plane: 3})
    final_periods = tuple(knot_fluxes[-1].get(plane, 0) for plane in PLANES)
    target = flavor_target(final_periods)
    minimum_patterns = check_minimum_period_patterns(target)
    assert final_periods in minimum_patterns

    knot_curls = [curl(links(fluxes)) for fluxes in knot_fluxes]
    for faces, fluxes in zip(knot_curls, knot_fluxes):
        check_corner_curls(faces, fluxes)
        check_closed(faces)

    expected_events = {
        Fraction(169, 672): first_plane,
        Fraction(1177, 2016): second_plane,
        Fraction(505, 672): second_plane,
        Fraction(1853, 2016): second_plane,
    }
    fluxes = dict.fromkeys(PLANES, 0)
    touched = set()
    signed_by_slice = Counter()
    event_records = []
    interval_checks = 0
    endpoint_checks = 0
    for segment, (start, stop) in enumerate(zip(knot_times, knot_times[1:])):
        left, right = knot_curls[segment:segment + 2]
        events = cut_events(left, right, start, stop)
        times = [start, *sorted(events), stop]
        check_regular(left, right, Fraction(0), fluxes)
        endpoint_checks += 1
        for lower, upper in zip(times, times[1:]):
            local_midpoint = ((lower + upper) / 2 - start) / (stop - start)
            check_regular(left, right, local_midpoint, fluxes)
            interval_checks += 1
            if upper == stop:
                continue
            plane = expected_events.pop(upper)
            crossings = events[upper]
            assert len(crossings) == AREA
            slices = set()
            for face_plane, site, sign in crossings:
                assert face_plane == plane and sign == 1
                assert all(SITES[site][axis] == PERIOD - 1 for axis in plane)
                slice_index = SLICE_INDEX[plane][site]
                slices.add(slice_index)
                touched.add((plane, site))
                signed_by_slice[plane, slice_index] += sign
            assert slices == set(range(AREA))
            fluxes[plane] += 1
            event_records.append({
                "time": str(upper),
                "plane": "".join(str(axis + 1) for axis in plane),
                "cut_plaquettes": len(crossings),
                "signed_crossings": sum(sign for _, _, sign in crossings),
                "periods_after": list(fluxes.values()),
            })
    assert not expected_events and tuple(fluxes.values()) == final_periods
    max_final_phase = check_regular(left, right, Fraction(1), fluxes)
    endpoint_checks += 1
    assert max_final_phase == Fraction(3, AREA)
    for plane in PLANES:
        for slice_index in range(AREA):
            assert signed_by_slice[plane, slice_index] == fluxes[plane]

    multiplicity = sum(event["cut_plaquettes"] for event in event_records)
    peak_simultaneous = max(event["cut_plaquettes"] for event in event_records)
    assert (multiplicity, len(touched), peak_simultaneous) == (4 * AREA, 2 * AREA, AREA)
    plateau = check_cut_plateau(knot_curls, (first_plane, second_plane))
    return {
        "source_commit": PIN,
        "period": PERIOD,
        "sites": len(SITES),
        "oriented_plaquettes": len(PLANES) * len(SITES),
        "oriented_cubes": len(CUBES) * len(SITES),
        "coordinate_slices": len(PLANES) * AREA,
        "plane_order": ["12", "13", "14", "23", "24", "34"],
        "final_periods": final_periods,
        "flavor_c1_squared": 2 * target,
        "pfaffian": target,
        "l1_minimum": 4,
        "support_minimum": 2,
        "minimum_period_patterns": minimum_patterns,
        "events": event_records,
        "crossings_with_multiplicity": multiplicity,
        "distinct_cut_plaquettes": len(touched),
        "peak_simultaneous_cut_plaquettes": peak_simultaneous,
        "cut_plateau_counterexample": plateau,
        "affine_regular_intervals_checked": interval_checks,
        "regular_knots_checked": endpoint_checks,
        "max_final_abs_phase_turns": str(max_final_phase),
        "final_cut_margin_turns": str(Fraction(1, 2) - max_final_phase),
    }


if __name__ == "__main__":
    print(json.dumps(replay(), sort_keys=True, separators=(",", ":")))
