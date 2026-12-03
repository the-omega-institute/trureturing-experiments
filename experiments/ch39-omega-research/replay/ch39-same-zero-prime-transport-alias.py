"""Rational geometry and volume certificate for the same-zero Wilson alias."""
from collections import Counter
from fractions import Fraction as Q
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
PIN = "bd4072f14f6fd51117275c4dbe25102885d89871"
HASHES = {
    "ch39-source-free-holonomy-indices.md": "71545da7c6582dfab610e1db9157165aa8b934bf84a70233b88d4721a43a18d5",
    "ch39-source-free-holonomy-indices.json": "0b6c8507ef15db22e22038865abb389edbb84621bcf8820e02de679a79d2426b",
    "ch39-prime-basepoint-chiral.md": "f3f9e28f48d11ae15b8f922860c24c44fc832a95dca3d0aa5ab1adafd39d4919",
    "ch39-two-clocks-prime-phases.md": "6d2b2957854da5f8575f4194c12abb6fe7364b0540a0c059b9ccbd46bb5b4f31",
    "ch39-five-step-orientation-loop.py": "7dd54272e12009159946affc774989eca4bb9e764a7c04b2a430eadfc6e7a4c1",
    "ch39-cyclic-serre-integer-phase-bubbling.md": "b740378480da9a87d731b8f20257524b68c6e1cf99b6c32035fe8bb95b7c418b",
    "ch39-outer-actual-zero-exact-gauge.md": "fd5249f349f8e2540e5e308b52dce982f6cd2786772d89780e6734c15dc9339b",
}


def require(condition, message):
    if not condition:
        raise ValueError(message)


def circle_distance(value):
    value %= 1
    return min(value, 1 - value)


def main():
    for name, digest in HASHES.items():
        require(sha256((HERE / name).read_bytes()).hexdigest() == digest, name)
    old = json.loads((HERE / "ch39-source-free-holonomy-indices.json").read_text())
    source = run_path(str(HERE / "ch39-five-step-orientation-loop.py"))
    steps = source["STEPS"]
    pairs = source["PAIRS"]
    dot = source["dot"]
    require(steps == tuple(tuple(int(i == j) for i in range(4)) for j in range(4)) + ((-1,) * 4,),
            "marked directions")
    vertices = tuple(product((Q(0), Q(1, 2)), repeat=4))
    p = tuple(map(Q, old["graph"]["bubble_coordinates"]))
    require(p == tuple(Q(i, 11) for i in range(1, 5)), "bubble position")
    require(old["physical_net_indices"] == [0, 6] and
            old["exact_energy_coefficients_in_1_sqrt5"] == [42, 6] and
            old["reference_pfaffians"] == [0, 0, 3, 0, 0], "source-free family labels")
    words = old["word_records"]
    require(len(words) == 55, "word count")
    marked_edges = set(product(vertices, range(5)))
    traversed_edges = set()
    total_steps = 0
    for name, record in words.items():
        position = (Q(0),) * 4
        for letter in record["letters"]:
            i = abs(letter) - 1
            step = tuple(Q(v, 2) for v in steps[i])
            next_position = tuple(x + (v if letter > 0 else -v) for x, v in zip(position, step))
            positive_start = position if letter > 0 else next_position
            edge = (tuple(x % 1 for x in positive_start), i)
            require(edge in marked_edges, name)
            traversed_edges.add(edge)
            position = next_position
            total_steps += 1
        require(position == (0,) * 4, name)
    r = Q(1, 100)
    box_width = Q(1, 100)
    window_width = Q(1, 4)
    axial_count = sum(i < 4 for _, i in marked_edges)
    diagonal_count = len(marked_edges) - axial_count
    require((axial_count, diagonal_count) == (64, 16), "edge counts")
    # For -step/2, use one longitudinal coordinate and three transverse ones.
    # Diagonal transverse coordinates are x_j-x_1, an integer shear of determinant 1.
    axial_volume = (Q(1, 2) + 2 * r) * (2 * r) ** 3
    diagonal_volume = (Q(1, 2) + 2 * r) * (4 * r) ** 3
    tube_bound = axial_count * axial_volume + diagonal_count * diagonal_volume
    require(tube_bound == 1536 * (Q(1, 2) + 2 * r) * r ** 3, "tube formula")
    good_fraction = 1 - tube_bound / window_width
    require(good_fraction > Q(99, 100), "conditional fraction")
    d_low, d_high = Q(93405, 10**12), Q(93423, 10**12)
    band_width = d_high - d_low
    density_coefficient = band_width * (window_width - tube_bound)

    # Certify the entire phase box [0,1/100]^4, using characters constant along
    # each edge. Coordinate and difference characters have variation <= box_width.
    # The dual G_0 norm squared is 2. The coordinate sup norm dual is the l1 norm.
    certificates = []
    for vertex, i in sorted(marked_edges):
        step = steps[i]
        covectors = [
            tuple(int(k == j) for k in range(4))
            for j in range(4) if step[j] == 0
        ] + [
            tuple(int(k == a) - int(k == b) for k in range(4))
            for a, b in pairs if step[a] == step[b]
        ]
        bounds = []
        for c in covectors:
            require(dot(c, step) == 0, "constant character")
            require(dot(c, c) + sum(c) ** 2 == 2, "metric dual norm")
            gap = circle_distance(dot(c, tuple(a - b for a, b in zip(p, vertex))))
            variation = box_width * max(sum(max(a, 0) for a in c), sum(max(-a, 0) for a in c))
            bounds.append((gap - variation, c, gap, variation))
        gap, c, origin_gap, variation = max(bounds)
        require(gap >= Q(1, 11) - box_width, "box gap")
        sup_distance = gap / sum(map(abs, c))
        require(sup_distance > r, "box safe from coordinate tube")
        require(gap**2 / 2 > Q(1, 20)**2, "box physical distance")
        certificates.append({
            "vertex": list(map(str, vertex)), "step": i + 1,
            "covector": c, "origin_circle_gap": str(origin_gap),
            "box_variation_bound": str(variation),
            "box_circle_gap_lower_bound": str(gap),
            "box_sup_distance_lower_bound": str(sup_distance),
            "box_G0_distance_squared_lower_bound": str(gap**2 / 2),
        })
    result = {
        "input_commit": PIN,
        "input_sha256": HASHES,
        "word_count": len(words),
        "total_word_edge_traversals": total_steps,
        "distinct_positive_marked_edges_traversed": len(traversed_edges),
        "graph_edge_counts": {"coordinate": axial_count, "diagonal": diagonal_count},
        "bubble_p": list(map(str, p)),
        "reference_index": 3, "competitor_indices": old["physical_net_indices"],
        "competitor_energy_coefficients_in_1_sqrt5": old["exact_energy_coefficients_in_1_sqrt5"],
        "r_coordinate_sup_distance": str(r),
        "per_coordinate_edge_volume_upper_bound": str(axial_volume),
        "per_diagonal_edge_volume_upper_bound": str(diagonal_volume),
        "graph_tube_Haar_upper_bound": str(tube_bound),
        "signed_difference_band_turns": list(map(str, (d_low, d_high))),
        "band_width_turns": str(band_width),
        "prime_two_window_turns": ["0", str(window_width)],
        "conditional_fraction_lower_bound": str(good_fraction),
        "density_lower_bound_coefficient_times_first_clock_width": str(density_coefficient),
        "safe_box_each_coordinate": ["0", str(box_width)],
        "safe_box_Haar_volume": str(box_width**4),
        "safe_box_density_coefficient_times_first_clock_width": str(band_width * box_width**4),
        "safe_box_uniform_G0_distance_lower_bound": "1/20 (strict)",
        "safe_box_uniform_coordinate_sup_distance_lower_bound": str(min(Q(c["box_sup_distance_lower_bound"]) for c in certificates)),
        "edge_certificates": certificates,
        "first_clock_onset": None,
        "named_actual_hit": None,
    }
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
