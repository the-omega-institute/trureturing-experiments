"""Exact cubical flux certificate for the original 13-periodic fifth chain."""

import hashlib
import json
from collections import Counter
from itertools import combinations, product


L = 13
AXES = tuple(range(4))
FACES = tuple(combinations(AXES, 2))
CUBES = tuple(combinations(AXES, 3))
COMPLEMENT = {pair: tuple(axis for axis in AXES if axis not in pair) for pair in FACES}
STEPS = tuple(tuple(int(i == j) for i in AXES) for j in AXES) + ((-1,) * 4,)
SITES = tuple(product(range(L), repeat=4))
TRANSLATIONS = tuple(product(range(L), repeat=2))
WITNESS = (8, 7, 8, 8)
RADIUS = 5
WIDTH = 6
DENOMINATOR = WIDTH**2
PERIODS = dict(zip(FACES, (1, 1, 1, 1, -1, 1)))


def shift(site, direction):
    return tuple((x + step) % L for x, step in zip(site, STEPS[direction]))


def original_edges():
    # Integer address part of ch39-closed-five-link-three-clock38.py::paths.
    box = set(product(range(4), range(4), range(3), range(3)))
    edges = {}
    for site in box:
        x, y, z, w = site
        addresses = ((-y, 0), (x, 0), (0, w), (0, -z))
        for direction, address in enumerate(addresses):
            if any(address) and shift(site, direction) in box:
                edges[site, direction] = address

    for start in SITES:
        site = start
        first = second = 0
        for direction in AXES:
            p, q = edges.get((site, direction), (0, 0))
            first += p
            second += q
            site = shift(site, direction)
        assert shift(site, 4) == start
        if first or second:
            edges[site, 4] = (-first, -second)
    return edges


def circle_distance(x, y, period):
    return min(abs(x - y), period - abs(x - y))


def projection(point, axes):
    return tuple(point[axis] for axis in axes)


def plane_clearances(support, edges):
    # Doubled coordinates. Along a unit edge all changes of the minimizing
    # affine pieces occur at endpoints or at the midpoint.
    edge_samples = {
        tuple((2 * x + t * delta) % (2 * L) for x, delta in zip(site, STEPS[direction]))
        for site, direction in edges
        for t in (0, 1, 2)
    }
    site_distances = {}
    rows = []
    for moving in FACES:
        fixed = COMPLEMENT[moving]
        projected_sites = {projection(site, fixed) for site in support}
        projected_edges = {projection(sample, fixed) for sample in edge_samples}
        vertices = {}
        segments = {}
        for a, b in TRANSLATIONS:
            vertices[a, b] = min(
                max(circle_distance(a, u, L), circle_distance(b, v, L))
                for u, v in projected_sites
            )
            segments[a, b] = min(
                max(circle_distance(2 * a, u, 2 * L), circle_distance(2 * b, v, 2 * L))
                for u, v in projected_edges
            )
        site_distances[fixed] = vertices
        fixed_at = projection(WITNESS, fixed)
        expected_segments = 9 if fixed == (0, 1) else 10
        assert vertices[fixed_at] == max(vertices.values()) == RADIUS
        assert segments[fixed_at] == max(segments.values()) == expected_segments
        histogram = Counter(vertices.values())
        rows.append({
            "varying_axes": [axis + 1 for axis in moving],
            "fixed_axes": [axis + 1 for axis in fixed],
            "fixed_at": fixed_at,
            "site_max_clearance": vertices[fixed_at],
            "site_histogram_from_zero": [histogram[distance] for distance in range(RADIUS + 1)],
            "segment_max_clearance_times_two": segments[fixed_at],
        })

    common_witnesses = [
        site for site in SITES
        if all(distances[projection(site, fixed)] == RADIUS
               for fixed, distances in site_distances.items())
    ]
    assert common_witnesses == [WITNESS]
    return rows


def verify_sheet_support(edge_endpoints):
    vertices = {False: (0,), True: (0, 1)}
    nearby_anchors = {
        (u, v, varies): {
            anchor for anchor in range(L)
            if all(circle_distance((anchor + delta) % L, endpoint, L) <= RADIUS
                   for delta in vertices[varies]
                   for endpoint in (u, v))
        }
        for u, v, varies in product(range(L), range(L), (False, True))
    }
    sheet_range = set(range(WIDTH))
    for face in FACES:
        i, j = face
        k, l = COMPLEMENT[face]
        covered = {(a, b): set() for a, b in product(range(WIDTH), repeat=2)}
        for start, end in edge_endpoints:
            anchors = [nearby_anchors[start[axis], end[axis], axis in face] for axis in AXES]
            fixed = product(anchors[i] & sheet_range, anchors[j] & sheet_range)
            transverse = set(product(anchors[k], anchors[l]))
            for sheet in fixed:
                covered[sheet].update(transverse)
        for sheet, anchors in covered.items():
            assert len(anchors) == L**2, (face, sheet, len(anchors))
    return len(FACES) * WIDTH**2 * L**2


def flux(site, face, width):
    i, j = face
    return PERIODS[face] * int(site[i] < width and site[j] < width)


def link_angles(site):
    # Units are 2*pi/DENOMINATOR. The seam term changes the unwrapped curl
    # by a multiple of DENOMINATOR, with no change to its principal value.
    angles = [0] * 4
    for (i, j), period in PERIODS.items():
        angles[j] += period * min(site[i], WIDTH) * int(site[j] < WIDTH)
        if site[i] == L - 1:
            angles[i] -= period * WIDTH * min(site[j], WIDTH)
    return tuple(angles)


def verify_flux():
    links = {site: link_angles(site) for site in SITES}
    for site in SITES:
        neighbors = tuple(shift(site, axis) for axis in AXES)
        for i, j in FACES:
            curl = links[neighbors[i]][j] - links[site][j] - links[neighbors[j]][i] + links[site][i]
            principal = (curl + DENOMINATOR // 2) % DENOMINATOR - DENOMINATOR // 2
            assert principal == flux(site, (i, j), WIDTH)
        for width in (1, WIDTH):
            for cube in CUBES:
                coboundary = 0
                for omitted, axis in enumerate(cube):
                    face = cube[:omitted] + cube[omitted + 1:]
                    coboundary += (-1)**omitted * (flux(neighbors[axis], face, width)
                                                   - flux(site, face, width))
                assert coboundary == 0

    for face in FACES:
        i, j = face
        k, l = COMPLEMENT[face]
        for a, b in TRANSLATIONS:
            site = [0] * 4
            site[k], site[l] = a, b
            for width in (1, WIDTH):
                total = 0
                for u, v in TRANSLATIONS:
                    site[i], site[j] = u, v
                    total += flux(site, face, width)
                assert total == width**2 * PERIODS[face]

    p12, p13, p14, p23, p24, p34 = (PERIODS[face] for face in FACES)
    square = 2 * (p12 * p34 - p13 * p24 + p14 * p23)
    assert square == 6
    return square


def main():
    if not __debug__:
        raise RuntimeError("Run this certificate with Python assertions enabled.")
    edges = original_edges()
    edge_endpoints = [(site, shift(site, direction)) for site, direction in edges]
    support = {endpoint for edge in edge_endpoints for endpoint in edge}
    edge_counts = Counter(direction for _, direction in edges)
    assert sum(edge_counts[i] for i in AXES) == 290 and edge_counts[4] == 135
    assert len(edges) == 425 and len(support) == 259
    support_bytes = json.dumps(sorted(support), separators=(",", ":")).encode("ascii")
    output = {
        "source_commit": "930dabf77e6c694a2ffb4a6ee7de72c26f4c93aa",
        "lattice_period": L,
        "original_edges_by_direction": [edge_counts[i] for i in range(5)],
        "original_endpoint_count": len(support),
        "endpoint_json_sha256": hashlib.sha256(support_bytes).hexdigest(),
        "common_plane_origin": WITNESS,
        "plane_clearances": plane_clearances(support, edges),
        "largest_excluded_integer_radius": RADIUS - 1,
        "first_geometric_integer_radius": RADIUS,
        "sheets_per_orientation": DENOMINATOR,
        "sheet_plaquettes_within_radius_of_both_endpoints_of_one_edge": verify_sheet_support(edge_endpoints),
        "cubes_checked_per_cochain": len(CUBES) * len(SITES),
        "principal_plaquettes_checked": len(FACES) * len(SITES),
        "coordinate_plane_periods_checked_per_cochain": len(FACES) * len(TRANSLATIONS),
        "chern_periods_12_13_14_23_24_34": [PERIODS[face] for face in FACES],
        "principal_flux_max_abs_in_turns": [1, DENOMINATOR],
        "chern_square": verify_flux(),
    }
    print(json.dumps(output, sort_keys=True, separators=(",", ":")))


if __name__ == "__main__":
    main()
