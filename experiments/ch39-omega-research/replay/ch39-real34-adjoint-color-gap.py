"""Certify the adjoint Laplacian bounds using the real-zero-34 plaquette."""

from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import combinations, product
import json
from pathlib import Path

from flint import acb, arb, ctx


BASE = "8f928d32358c99dc30dfecc693fa3170d832c50d"
GEOMETRY = "ch39-real34-curved-color-powers.py"
GEOMETRY_SHA256 = "905ce50a99b8c6c62f0659e6a2bd097e382ee4ac3a7fde9ea8403f32685d0287"
COLORS = (-25, 0, 25)
CENTER_POWERS = (1, 0, 0, 0, -1)
ORDERS = ((2, 3, 0, 1), (3, 2, 0, 1))
ORIGIN = (0, 0, 0, 0)
SCALE = 10**20


def fixed_geometry():
    path = Path(__file__).with_name(GEOMETRY)
    raw = path.read_bytes()
    if sha256(raw).hexdigest() != GEOMETRY_SHA256:
        raise ValueError(f"Unexpected SHA-256 for {path.name} at {BASE}")
    source = {"__name__": "fixed_curved_color_geometry", "__file__": str(path)}
    exec(compile(raw, path, "exec"), source)
    return source


def enclose_ticks(value):
    scaled = value * SCALE
    lower = int(scaled.lower().fmpq().floor())
    upper = int(scaled.upper().fmpq().ceil())
    assert lower == upper - 1
    assert arb(lower) / SCALE < value < arb(upper) / SCALE
    return [lower, upper]


def certify_plaquette(addresses, shift, angles):
    east, north = shift(ORIGIN, 0), shift(ORIGIN, 1)
    northeast = shift(east, 1)
    assert northeast == shift(north, 0)
    word = ((ORIGIN, 0, 1), (east, 1, 1), (north, 0, -1), (ORIGIN, 1, -1))
    corners = (ORIGIN, east, northeast, north, ORIGIN)
    loop_edges = set()
    rows = []
    holonomy = [acb(1) for _ in COLORS]
    for (site, direction, sign), start, end in zip(word, corners, corners[1:]):
        forward_end = shift(site, direction)
        assert (start, end) == ((site, forward_end) if sign == 1 else (forward_end, site))
        edge = (site, direction)
        loop_edges.add(edge)
        p, q = addresses.get(edge, (0, 0))
        signed = (sign * p, sign * q)
        rows.append({"from": start, "to": end, "signed_address": signed})
        angle = signed[0] * angles[0] + signed[1] * angles[1]
        holonomy = [entry * acb(0, color * angle).exp()
                    for entry, color in zip(holonomy, COLORS)]

    loop_address = tuple(map(sum, zip(*(row["signed_address"] for row in rows))))
    assert len(loop_edges) == 4 and loop_address == (2, 0)
    assert sum(COLORS) == 0
    loop_angle = loop_address[0] * angles[0] + loop_address[1] * angles[1]
    separations = []
    for i, j in combinations(range(len(COLORS)), 2):
        by_edges = abs(holonomy[i] - holonomy[j])
        by_address = abs(acb(0, (COLORS[i] - COLORS[j]) * loop_angle).exp() - 1)
        assert by_edges.overlaps(by_address)
        assert by_edges.rad() < arb(1) / 10**22 and by_address.rad() < arb(1) / 10**22
        assert by_edges > arb(89) / 125
        if COLORS[j] - COLORS[i] == 100:
            assert by_edges > arb(133) / 100
        ticks = enclose_ticks(by_edges)
        assert ticks == enclose_ticks(by_address)
        separations.append({"colors": [COLORS[i], COLORS[j]], "strict_distance_ticks": ticks})
    return loop_edges, rows, separations


def shortest_path(target, side, order, shift):
    site = ORIGIN
    edges = []
    for direction in order:
        distance = target[direction]
        if distance <= side // 2:
            for _ in range(distance):
                edges.append((site, direction))
                site = shift(site, direction)
        else:
            for _ in range(side - distance):
                source = list(site)
                source[direction] = (source[direction] - 1) % side
                source = tuple(source)
                assert shift(source, direction) == site
                edges.append((source, direction))
                site = source
    assert site == target and len(edges) == len(set(edges))
    return edges


def certify_path_loads(side, shift, loop_edges):
    loop_load, other_load = Counter(), Counter()
    max_length = 0
    for target in product(range(side), repeat=4):
        distance = sum(min(x, side - x) for x in target)
        max_length = max(max_length, distance)
        for order in ORDERS:
            path = shortest_path(target, side, order, shift)
            assert len(path) == distance
            on_loop = [edge for edge in path if edge in loop_edges]
            off_loop = [edge for edge in path if edge not in loop_edges]
            for edge in on_loop:
                loop_load[edge] += len(on_loop)
            for edge in off_loop:
                other_load[edge] += len(off_loop)
    assert max_length == 24
    loop_max = Fraction(max(loop_load.values()), len(ORDERS))
    other_max = Fraction(max(other_load.values()), len(ORDERS))
    return max_length, loop_max, other_max


def main():
    if not __debug__:
        raise RuntimeError("Replay requires interval and exact arithmetic assertions")
    ctx.prec = 160
    ctx.threads = 1
    source = fixed_geometry()
    side, steps = source["SIDE"], source["STEPS"]
    shift = source["shift"]
    assert side == 13 and len(steps) == 5
    signed_steps = {tuple(sign * v % side for v in step) for step in steps for sign in (-1, 1)}
    assert len(signed_steps) == 10 and ORIGIN not in signed_steps
    assert all(sum(step[j] for step in steps) == 0 for j in range(4))

    code, angles = source["read_clock"]()
    assert code == 134226472257958000429592147
    assert all(angle.rad() < arb(2) / 10**25 for angle in angles)
    endpoints = [(arb(2 * code + sign) / 2**81).zeta_nzeros() for sign in (-1, 1)]
    assert endpoints == [33, 34]
    addresses, support = source["addresses"](angles)
    assert (len(addresses), len(support)) == (425, 259)
    loop_edges, rows, separations = certify_plaquette(addresses, shift, angles)

    vertex_count = side**4
    max_length, loop_load, other_load = certify_path_loads(side, shift, loop_edges)
    assert (loop_load, other_load) == (84, 92001)
    assert loop_load * 18**2 < vertex_count  # sqrt(loop_load / |V|) < 1/18
    assert other_load < Fraction(13, 4) * vertex_count
    assert (Fraction(250, 89) + Fraction(1, 18))**2 < Fraction(33, 4)
    assert (Fraction(200, 133) + Fraction(1, 18))**2 < Fraction(11, 4)
    gap_floor = Fraction(2, 23 * vertex_count)
    outer_color_gap_floor = Fraction(1, 6 * vertex_count)

    assert sum(CENTER_POWERS) % 3 == 0 and side * CENTER_POWERS[0] % 3 == 1
    scalar_gap = 8 * (arb.pi() / side).sin()**2
    assert scalar_gap > arb(9) / 20
    result = {
        "base_commit": BASE,
        "geometry_sha256": GEOMETRY_SHA256,
        "height_sha256": source["HEIGHT_HASH"],
        "zero_ordinal": 34,
        "height_code": code,
        "zero_count_at_height_endpoints": [33, 34],
        "vertices": vertex_count,
        "edges": len(steps) * vertex_count,
        "modified_edges": len(addresses),
        "modified_edge_support": len(support),
        "plaquette_word": rows,
        "plaquette_address": [2, 0],
        "distance_tick_scale": SCALE,
        "pairwise_separations": separations,
        "max_shortest_path_length": max_length,
        "loop_path_load": str(loop_load),
        "other_path_load": str(other_load),
        "adjoint_kernel_real_dimension": 2,
        "positive_color_directions_per_vertex": 6,
        "adjoint_positive_gap_strict_lower": str(gap_floor),
        "minus25_plus25_gap_strict_lower": str(outer_color_gap_floor),
        "center_control_link_powers_mod_3": [power % 3 for power in CENTER_POWERS],
        "center_control_kernel_real_dimension": 8,
        "scalar_positive_gap_strict_ticks": enclose_ticks(scalar_gap),
    }
    print(json.dumps(result, sort_keys=True, allow_nan=False))


if __name__ == "__main__":
    main()
