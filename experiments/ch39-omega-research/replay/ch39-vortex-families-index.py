"""Compute the seven kernel Chern characters using integral Pfaffian minors."""

from hashlib import sha256
from itertools import combinations, combinations_with_replacement
import json
from pathlib import Path

MODEL_PIN = "9714a9fd9f7e02b054158d6628d1c7b4eb93e60e"
MODEL_INPUTS = {
    "ch39-three-family-flux-proton-remnant-mass-obstruction.md":
        "9a666d3e1b655105b3edf1cdd48fd3d464634f2b8d84a7db5e70a56a8af74571",
    "ch39-three-condensate-vortex-shape.md":
        "5e126cd7feb6e7d68014cb7a891841bc1e3dfc5f684a2c15340b782d7797031d",
    "ch39-vortex-seven-chiral-kernels.md":
        "3f8928cf462c0c4dfb06d44c4adf49c02e5cb91a65bea574def341473bd60d9a",
    "ch39-vortex-seven-chiral-kernels.py":
        "12f60db28a41233070b2acaa01245be4cb10390d7c36bcc3d8e3cc71a8ca2645",
    "ch39-vortex-seven-chiral-kernels.json":
        "00577f8917815265e679c4230c7f6d2464229edb698f4f09970362ab1a08e25f",
}
WEIGHTS = {
    "Q_u": (1, 2, 3),
    "Q_d": (1, -1, 3),
    "L_nu": (1, 0, 1),
    "L_e": (1, -3, 1),
    "u^c": (-1, -2, 3),
    "d^c": (-1, 1, 3),
    "e^c": (-1, 3, 1),
}
FIBER = (1, 2, 3, 4)
BASE = (5, 6, 7, 8)
BASE_PLANES = tuple(combinations(BASE, 2))
PLANES = ("12", "13", "14", "23", "24", "34")
ZERO = (0,) * len(PLANES)
ALPHA = (3, 0, 0, 0, 0, 1)
BETA = (0, 0, 0, 0, 1, 0)


def pfaffian(upper, axes):
    """Coefficient of the ordered volume form in the exponential of a two-form."""
    if not axes:
        return 1
    first, *tail = axes
    value = 0
    for index, second in enumerate(tail):
        coefficient = upper.get((first, second), 0)
        if coefficient:
            rest = tail[:index] + tail[index + 1:]
            value += (-1)**index * coefficient * pfaffian(upper, rest)
    return value


def twist_form(q, k, mixed_sign=-1):
    # Fiber axes precede base axes. The mixed block has entries -q for P^q.
    return {(1, 2): q, (3, 4): 3 * q, (1, 3): k,
            **{(i, i + 4): mixed_sign * q for i in FIBER}}


def minor_c1(upper):
    return tuple(pfaffian(upper, FIBER + plane) for plane in BASE_PLANES)


def top_half_square(components):
    return pfaffian(dict(zip(BASE_PLANES, components)), BASE)


def combine(left, right, left_coefficient=1, right_coefficient=1):
    return tuple(left_coefficient * x + right_coefficient * y for x, y in zip(left, right))


def readout(components):
    return dict(zip(PLANES, components))


def main():
    for name, expected in MODEL_INPUTS.items():
        actual = sha256(Path(__file__).with_name(name).read_bytes()).hexdigest()
        if actual != expected:
            raise ValueError(f"Source digest mismatch for {name}")

    upstream = json.loads(Path(__file__).with_name("ch39-vortex-seven-chiral-kernels.json").read_bytes())
    assert [(row["z"], row["lambda"]) for row in upstream["weights"]] == [
        (q, k) for q, k, _ in WEIGHTS.values()
    ]
    assert upstream["positive_and_negative_zero_modes_per_weight_per_color"] == [3, 0]
    assert upstream["vortex_opposite_chiral_gap_strict_lower"] == "217/80"

    classes = {}
    rows = {}
    for name, (q, k, colors) in WEIGHTS.items():
        upper = twist_form(q, k)
        rank = pfaffian(upper, FIBER)
        c1 = minor_c1(upper)
        ch2 = pfaffian(upper, FIBER + BASE)
        c2 = top_half_square(c1) - ch2
        assert c1 == combine(ALPHA, BETA, -q, k)
        assert (rank, ch2, c2) == (3, 1, 2)
        dual_poincare = twist_form(q, k, mixed_sign=1)
        assert minor_c1(dual_poincare) == c1
        assert pfaffian(dual_poincare, FIBER + BASE) == ch2
        # The character of the two indicated line summands plus a trivial line.
        line_1 = (-q, 0, 0, 0, k, -q)
        line_2 = (-2 * q, 0, 0, 0, 0, 0)
        assert combine(line_1, line_2) == c1
        assert top_half_square(line_1) + top_half_square(line_2) == ch2
        classes[name] = c1
        rows[name] = {"q": q, "k": k, "colors": colors, "rank": rank, "c1": readout(c1),
                      "ch2_h1234": ch2, "c2_h1234": c2, "c1_mod_3": readout(tuple(x % 3 for x in c1))}

    # Independent product for k=0. The elliptic transforms have characters 1-h12, 3-h34.
    first_elliptic = {(1, 2): 1, (1, 5): -1, (2, 6): -1}
    second_elliptic = {(3, 4): 3, (3, 7): -1, (4, 8): -1}
    for upper, fiber, base, degree in (
        (first_elliptic, (1, 2), (5, 6), 1),
        (second_elliptic, (3, 4), (7, 8), 3),
    ):
        assert pfaffian(upper, fiber) == degree
        assert pfaffian(upper, fiber + base) == -1
    assert classes["L_nu"] == combine(ALPHA, ZERO, -1)

    pairings = []
    for first, second in combinations_with_replacement(WEIGHTS, 2):
        determinant = combine(classes[first], classes[second], -1, -1)
        q, k = (a + b for a, b in zip(WEIGHTS[first][:2], WEIGHTS[second][:2]))
        assert determinant == combine(ALPHA, BETA, q, -k)
        if determinant == ZERO:
            pairings.append([first, second])
    assert pairings == [["Q_u", "u^c"], ["Q_d", "d^c"], ["L_e", "e^c"]]
    majorana = combine(classes["L_nu"], ZERO, -2)
    assert majorana == combine(ALPHA, ZERO, 2)

    weak = {}
    for source, target in (("Q_d", "Q_u"), ("L_e", "L_nu")):
        expected = combine(BETA, ZERO, 3)
        assert combine(classes[target], classes[source], 1, -1) == expected
        assert combine(classes[source], BETA, 1, 3) == classes[target]
        assert top_half_square(classes[target]) == 3
        weak[f"{source}_to_{target}"] = readout(expected)

    total = tuple(sum(component) for component in zip(*classes.values()))
    weighted = tuple(sum(row["colors"] * row["c1"][plane] for row in rows.values()) for plane in PLANES)
    assert total == weighted == combine(ALPHA, ZERO, -1)
    assert sum(row["rank"] * row["colors"] for row in rows.values()) == 45

    scalar = twist_form(3, 0)
    # The top Chern class for three equal lines is the cube, not the divided cube.
    scalar_obstruction = tuple(6 * value for value in minor_c1(scalar))
    assert scalar_obstruction == combine(ALPHA, ZERO, -162)
    for index, plane in enumerate(BASE_PLANES):
        shift = tuple(int(i == index) for i in range(len(BASE_PLANES)))
        actual = tuple(6 * value for value in minor_c1({**scalar, plane: 3}))
        assert actual == combine(scalar_obstruction, shift, 1, 486)

    return {"model_pin": MODEL_PIN, "base_planes": PLANES,
            "gap_strict_lower": upstream["vortex_opposite_chiral_gap_strict_lower"],
            "weights": rows, "perfect_untwisted_complex_bilinear_pairs": pairings,
            "untwisted_weak_map_det_c1": weak, "weak_source_twist_line_c1": readout(BETA),
            "scalar_majorana_det_c1": readout(majorana), "sum_c1_with_or_without_color": readout(total),
            "sum_ranks_without_and_with_color": [3 * len(rows), 45],
            "labeled_charge3_scalar_triple_pushforward": readout(scalar_obstruction),
            "labeled_triple_shift_per_unit_base_line": 486}


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without Python optimization to check the certificate.")
    print(json.dumps(main(), indent=2))
