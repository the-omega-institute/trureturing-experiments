"""复算四轴 Wilson 参考核的 13 格通量、容许界和原双钟自由动量。"""

from fractions import Fraction
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path

from flint import arb, ctx


ROOT = Path(__file__).resolve().parent
CLOCK = "ch39-real-zero-clock-flat-twists-three-chiral-modes.py"
CLOCK_SHA = "38f6deaebdba50b1f97ca6560451c2c1471fae59a3fb7e5deb582203bf956467"
L = 13
A = ((1, 1, 0, 0), (0, 1, 0, 0), (0, 0, 1, -1), (0, 0, 0, 1))
M = ((1, -1, 0, 0), (0, 1, 0, 0), (0, 0, 1, 1), (0, 0, 0, 1))


def load(name, expected):
    path = ROOT / name
    if sha256(path.read_bytes()).hexdigest() != expected:
        raise ValueError(f"固定输入的 SHA-256 不符：{name}")
    return run_path(str(path))


def geometry(clock, flux, algebra):
    pairs = algebra["PAIRS"]
    dot, apply = flux["dot"], algebra["apply"]
    assert algebra["multiply"](A, M) == algebra["IDENTITY"]
    assert algebra["determinant"](M) == 1
    axes = algebra["transpose"](M)
    metric = tuple(tuple(Fraction(int(i == j)) - Fraction(1, 5) for j in range(4))
                   for i in range(4))
    short = flux["SHORT"]
    long = apply(algebra["rational_star"](metric), short)
    old = flux["signed_triplet"](short, long)
    assert old[1] == (0, 1, -1, 1, -1, 3)
    square = algebra["exterior_square"](algebra["transpose"](M))
    forms = tuple(apply(square, form) for form in old)
    assert forms == ((1, 0, 0, 0, 0, 0), (0, 1, 0, 0, 0, 3), (-1, -1, 0, 0, 0, -3))
    forms = tuple(tuple(map(int, form)) for form in forms)

    # 各元组是严格上三角势下周期和乐的（常数、x、y）系数。
    turns = []
    free = []
    indices = []
    for line, (old_form, form) in enumerate(zip(old, forms)):
        turns.append(tuple((Fraction(sum(c * b[i] * b[j] for c, (i, j) in zip(old_form, pairs)), 2),
                            dot(clock["FLAT_X"][line], b), dot(clock["FLAT_Y"][line], b))
                           for b in axes))
        matrix = algebra["skew"](form)
        free.append(tuple(i + 1 for i, row in enumerate(matrix) if not any(row)))
        indices.append(Fraction(dot(form, apply(algebra["WEDGE"], form)), 2))
    assert turns == [((0, 0, 0), (Fraction(-1, 2), 0, 0), (0, 1, 0), (0, 1, 1)),
                     ((0, 1, 0), (0, -1, 0), (0, -3, 1), (Fraction(3, 2), -3, 1)),
                     ((0, -1, 0), (Fraction(1, 2), 1, 0), (0, 2, -1), (Fraction(-3, 2), 2, -2))]
    assert all(sum(line[i][j] for line in turns) == 0 for i in range(4) for j in range(3))
    assert free == [(3, 4), (2,), ()]
    assert indices == [0, 0, 3]
    return axes, forms, turns, free, list(map(int, indices))


def exact_curls(form, pairs):
    upper = dict(zip(pairs, form))
    face_counts = [0] * len(pairs)

    def step(site, axis):
        return site[:axis] + ((site[axis] + 1) % L,) + site[axis + 1:]

    def link(site, axis):
        exponent = sum(upper[i, axis] * site[i] for i in range(axis))
        if site[axis] == L - 1:
            exponent -= L * sum(upper[axis, j] * site[j] for j in range(axis + 1, 4))
        return exponent

    for site in product(range(L), repeat=4):
        links = [link(site, axis) for axis in range(4)]
        for k, (i, j) in enumerate(pairs):
            curl = links[i] + link(step(site, i), j) - link(step(site, j), i) - links[j]
            principal = (curl + L**2 // 2) % L**2 - L**2 // 2
            assert principal == form[k], (site, (i + 1, j + 1), principal, form[k])
            face_counts[k] += 1
    assert face_counts == [L**4] * len(pairs)
    return {"principal_curl_numerators": form, "curl_denominator": L**2,
            "checked_faces_per_plane": face_counts,
            "integer_flux_per_coordinate_torus": form}


def interval_evidence(clock, hardy_z, forms):
    ticks = clock["interval_ticks"]
    pi = arb.pi()
    assert pi < arb(22) / 7
    assert Fraction(2 * 22 * 5, 7 * L**2) == Fraction(220, 1183) < Fraction(1, 5)
    gaps = []
    for form in forms:
        norm_sum = sum(2 * (pi * abs(c) / L**2).sin() for c in form)
        assert norm_sum < arb(1) / 5
        gaps.append({"S_e12": ticks(norm_sum), "bound_1_minus_5S_e12": ticks(1 - 5 * norm_sum)})
    assert all(max(map(abs, plane)) == abs(plane[-1]) for plane in zip(*forms))
    assert 1 - 10 * sum((pi * abs(c) / L**2).sin() for c in forms[-1]) > arb(70845154429) / 10**12

    frequencies, _ = clock["frequency_certificate"]()
    samples = []
    for index, (cut, signs) in clock["HEIGHT_CUTS"].items():
        scale = clock["HEIGHT_SCALE"]
        left, right = (arb(n) / scale for n in (cut, cut + 1))
        counts = tuple(int(endpoint.zeta_nzeros().unique_fmpz()) for endpoint in (left, right))
        assert counts == (index - 1, index)
        assert all(sign * hardy_z(endpoint) > 0 for sign, endpoint in zip(signs, (left, right)))
        height = left.union(right)
        x, y = (clock["torus_residue"](height * frequency) for frequency in frequencies)
        doubled = clock["torus_residue"](2 * x)
        # Dist(2x,Z)>49/100 对任一半整自旋及两个味符号都相同。
        assert arb(49) / 100 < doubled < arb(51) / 100
        distance = clock["enclose_extremum"](min, (doubled, 1 - doubled))
        singular_bound = (pi * distance / L).sin() / 7
        assert singular_bound > arb(1) / 60
        samples.append({"zero_number": index, "height_ticks": [cut, cut + 1],
                        "height_denominator": scale, "zero_counts": counts, "hardy_signs": signs,
                        "x_y_e12": [ticks(x), ticks(y)], "distance_2x_to_integer_e12": ticks(distance),
                        "D_overlap_uv_minimum_singular_value_lower_bound_e12": ticks(singular_bound)})
    return gaps, samples


def main():
    if not __debug__:
        raise RuntimeError("复算需要启用 Python 断言。")
    clock = load(CLOCK, CLOCK_SHA)
    sources = clock["SOURCES"]
    flux = load("ch39-native-three-flavor-flux-orbits-kinetic-gap.py",
                sources["native-three-flavor-flux-orbits-kinetic-gap.py"])
    algebra = load("ch39-three-family-cartan-native-metric-discriminant.py",
                   sources["three-family-cartan-native-metric-discriminant.py"])
    hardy_z = load("ch39-four-high-magnetic-targets.py", sources["four-high-magnetic-targets.py"])["hardy_z"]
    axes, forms, turns, free, indices = geometry(clock, flux, algebra)
    curls = [exact_curls(form, algebra["PAIRS"]) for form in forms]
    ctx.threads = 1
    with ctx.workprec(192):
        gaps, samples = interval_evidence(clock, hardy_z, forms)
    print(json.dumps({"L": L, "plane_order": ["12", "13", "14", "23", "24", "34"],
                      "dual_axes_in_original_tangent_basis": axes,
                      "clock_source_sha256": CLOCK_SHA, "plaquette_curls": curls,
                      "flat_period_coefficients_1_x_y": [[[str(k) for k in v] for v in line] for line in turns],
                      "free_axes": free, "chern_character_degree_four": indices,
                      "gap_bounds": gaps, "actual_clock_readouts": samples}, indent=2))


if __name__ == "__main__":
    main()
