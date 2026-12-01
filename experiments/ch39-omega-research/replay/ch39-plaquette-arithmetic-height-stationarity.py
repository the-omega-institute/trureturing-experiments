"""Certify stationarity of the original Wilson plaquette action along the height orbit."""

from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
from runpy import run_path

from flint import arb, ctx


ROOT = Path(__file__).resolve().parent
INPUT_COMMIT = "e550907fe77dc4e26ce095a27c5275cf291d2447"
SOURCES = {
    "ch39-four-high-magnetic-targets.py":
        "68184ea614fd173af112efbad3708a9ef9f1fb313cce4840e697d59b2b044045",
    "ch39-free-torus-magnetic-cover.py":
        "87e1eff9afe6c818519f0bec0bd58eb7bad1029a529b3e3eefb48404a68c44b5",
    "ch39-prime-response-magnetic-fourth-moment.py":
        "78852e40841d0e7a86c9182ffae36250544602162fa4d397093ea292e8afc4b0",
}
HEIGHT_DENOMINATOR = 1 << 24
HEIGHT_TICKS = {78596: 1013899015734, 91038: 1155867069536, 99596: 1252427438599}
PLANES = tuple(f"{i},{j}" for i, j in combinations(range(1, 6), 2))
PIVOT = "3,4"
SEPARATORS = {
    (78596, 91038): (-1, 2),
    (78596, 99596): (-2, -3),
    (91038, 99596): (3, 2),
}
SCALE = 10**6


def load_public_source(name):
    filename = f"ch39-{name}.py"
    path = ROOT / filename
    digest = sha256(path.read_bytes()).hexdigest()
    if digest != SOURCES[filename]:
        raise ValueError(f"Unexpected SHA-256 for {path}: {digest}")
    return run_path(str(path))


def height_interval(index, tick, hardy_z):
    left, right = (arb(k) / HEIGHT_DENOMINATOR for k in (tick, tick + 1))
    counts = [int(endpoint.zeta_nzeros().unique_fmpz()) for endpoint in (left, right)]
    assert counts == [index - 1, index], index
    z_left, z_right = hardy_z(left), hardy_z(right)
    assert z_left < 0 < z_right or z_right < 0 < z_left, index
    return left.union(right), {
        "endpoint_counts": counts,
        "hardy_z_signs": [1, -1] if z_left > 0 else [-1, 1],
        "ticks": [tick, tick + 1],
    }


def outward_ticks(value, scale=SCALE):
    scaled = value * scale
    lower = int(scaled.lower().floor().unique_fmpz())
    upper = int(scaled.upper().ceil().unique_fmpz())
    assert arb(lower) / scale < value < arb(upper) / scale, value
    return [lower, upper]


def directional_derivatives(height, frequencies):
    first, second = arb(0), arb(0)
    for omega, count in frequencies:
        sine, cosine = (height * omega).sin_cos()
        first += count * omega * sine
        second += count * omega**2 * cosine
    return first, second


def stationary_vertices(first, second):
    vertices = {}
    for plane in PLANES:
        if plane == PIVOT:
            continue
        assert first[plane] * first[PIVOT] < 0, plane
        magnitude = abs(first[plane]) + abs(first[PIVOT])
        pivot_weight = abs(first[plane]) / magnitude
        other_weight = abs(first[PIVOT]) / magnitude
        assert 0 < pivot_weight < 1 and 0 < other_weight < 1, plane
        curvature = pivot_weight * second[PIVOT] + other_weight * second[plane]
        vertices[plane] = {
            "weights_e6": {PIVOT: outward_ticks(pivot_weight), plane: outward_ticks(other_weight)},
            "second_derivative_e6": outward_ticks(curvature),
        }
    return vertices


def target_record(height_certificate, first, second):
    assert all(curvature < -24 for curvature in second.values())
    vertices = stationary_vertices(first, second)
    vertex_curvatures = [vertex["second_derivative_e6"] for vertex in vertices.values()]
    s4_orbits = (
        [plane for plane in PLANES if not plane.endswith(",5")],
        [plane for plane in PLANES if plane.endswith(",5")],
    )
    assert tuple(map(len, s4_orbits)) == (6, 4)
    s4_means = [sum(first[plane] for plane in orbit) / len(orbit) for orbit in s4_orbits]
    equal_weight = sum(first.values()) / len(PLANES)
    assert all(slope * equal_weight > 0 for slope in s4_means)
    return {
        "height_certificate": height_certificate,
        "first_derivative_e6": {plane: outward_ticks(first[plane]) for plane in PLANES},
        "second_derivative_e6": {plane: outward_ticks(second[plane]) for plane in PLANES},
        "equal_weight_first_derivative_e6": outward_ticks(equal_weight),
        "s4_first_derivative_e6": {
            "among_1_to_4": outward_ticks(s4_means[0]),
            "with_5": outward_ticks(s4_means[1]),
        },
        "stationary_vertices_by_other_plane": vertices,
        "maximum_stationary_second_derivative_e6": [
            max(interval[side] for interval in vertex_curvatures) for side in (0, 1)
        ],
    }


def pair_certificate(pair, coefficients, first_rows):
    left, right = pair
    a, b = coefficients
    directions = {
        plane: outward_ticks(a * first_rows[left][plane] + b * first_rows[right][plane])
        for plane in PLANES
    }
    strict_lower = min(interval[0] for interval in directions.values())
    assert strict_lower > 0, pair
    return {
        "indices": pair,
        "integer_direction": coefficients,
        "dot_products_e6": directions,
        "minimum_dot_product_strict_lower_e6": strict_lower,
    }


def main():
    if not __debug__:
        raise SystemExit("Replay requires Python assertions.")
    ctx.prec, ctx.threads = 192, 1
    fourth = load_public_source("prime-response-magnetic-fourth-moment")
    magnetic = load_public_source("free-torus-magnetic-cover")["load_magnetic"]()
    hardy_z = load_public_source("four-high-magnetic-targets")["hardy_z"]
    square_data, _, _ = fourth["square_replay"](magnetic)
    counts = square_data["square_address_counts_by_pair"]
    assert tuple(counts) == PLANES
    clocks = fourth["clocks"]()
    frequencies = {
        plane: [(p * clocks[0] + q * clocks[1], n) for p, q, n in counts[plane] if p or q]
        for plane in PLANES
    }

    targets, first_rows = {}, {}
    for index, tick in HEIGHT_TICKS.items():
        height, proof = height_interval(index, tick, hardy_z)
        first, second = {}, {}
        for plane in PLANES:
            first[plane], second[plane] = directional_derivatives(height, frequencies[plane])
        pivot_sign = 1 if index == 99596 else -1
        assert pivot_sign * first[PIVOT] > 0
        targets[index] = target_record(proof, first, second)
        first_rows[index] = first

    assert tuple(SEPARATORS) == tuple(combinations(HEIGHT_TICKS, 2))
    report = {
        "input_commit": INPUT_COMMIT,
        "input_sha256": SOURCES,
        "edge_sha256": square_data["edge_sha256"],
        "precision_bits": ctx.prec,
        "height_denominator": HEIGHT_DENOMINATOR,
        "directions_in_radians_per_unit_height_e18": [
            outward_ticks(clock, 10**18) for clock in clocks
        ],
        "planes": PLANES,
        "square_address_counts_by_pair": counts,
        "targets": targets,
        "strict_upper_on_second_derivative_for_every_weight": -24,
        "stationary_vertex_pivot": PIVOT,
        "common_stationarity_separators": [
            pair_certificate(pair, coefficients, first_rows)
            for pair, coefficients in SEPARATORS.items()
        ],
    }
    print(json.dumps(report, sort_keys=True, separators=(",", ":"), allow_nan=False))


if __name__ == "__main__":
    main()
