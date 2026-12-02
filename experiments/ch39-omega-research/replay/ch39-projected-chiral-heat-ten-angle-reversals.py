#!/usr/bin/env python3
"""Replay the source certificates and the rational ten-angle comparison."""

from collections import defaultdict
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
SMOOTHING = "ch39-equivariant-three-point-trivial-flat-smoothing.py"
LOCAL_ACTION = "ch39-local-chiral-heat-selects-charge-three.py"
SOURCES = {
    SMOOTHING: "23e056025feb75a047e7369887f723d63081964223f7cdc72fe4afb58d248dc2",
    LOCAL_ACTION: "04bec2cad5ea9b220eaa3076e1c496614af506b7e6ef984b8d26d694a9d97d5a",
    "ch39-equivariant-three-point-trivial-flat-smoothing.md":
        "75c43bea99f81eae6b713b38684858dee9a782600252267ccbfc0d94d2e8d759",
    "ch39-local-chiral-heat-selects-charge-three.md":
        "bd9dc17468e38d51730307785b3ebfd74292e9d5db1cd0f1abc860c315048eb1",
    "ch39-opposite-chirality-fixed-fiber-action-minimum.md":
        "095fe27274a3e5de2d41c24e58fa723826c6476314005fa24bfd46c7397a32e0",
    "ch39-fixed-scale-crossing-eight-dimensional-anomaly-completion.md":
        "6f50fe1877580ee4eeece39ebb8468d427fecbb4bbb0ea752f03a9c1987b8372",
    "ch39-hypercharge-from-native-short-flavor-line.md":
        "b2bfcb9d5ac4953c386a2717c0fe680da7f23cc74011e59bb585ad45223e7435",
    "ch39-two-fixed-mass-actual-zeros.md":
        "18cbee3ecacd73ed82e51de99af5fb5d91d294630837962eb1689494d68e43b6",
}

# q=6Y, degree modulo 3 under the color center, color and weak dimensions.
TOWERS = (
    ("Q", 1, 1, 3, 2),
    ("Uc", -4, -1, 3, 1),
    ("Dc", 2, -1, 3, 1),
    ("L", -3, 0, 1, 2),
    ("Ec", 6, 0, 1, 1),
)


def group_traces():
    weights = {}
    hypercharge = defaultdict(int)
    index = {1: [F(0)] * 3, -1: [F(0)] * 3}
    for name, q, triality, color, weak in TOWERS:
        center_exponent = 2 * triality + 3 * (weak - 1) + q
        assert center_exponent % 6 == 0, name
        weak_center = 1 if weak == 1 else -1
        assert weak_center == (1 if q % 2 == 0 else -1), name
        chirality = -weak_center

        trace = color * weak * q**2
        hypercharge[chirality] += trace
        weights[name] = F(trace, 24)
        index[chirality][0] += F(trace, 60)
        index[chirality][1] += F(color, 2) if weak == 2 else 0
        index[chirality][2] += F(weak, 2) if color == 3 else 0

    assert (hypercharge[1], hypercharge[-1]) == (24, 96)
    assert weights == {"Q": F(1, 4), "Uc": F(2), "Dc": F(1, 2), "L": F(3, 4), "Ec": F(3, 2)}
    assert index[1] == [F(2, 5), 2, 1] and index[-1] == [F(8, 5), 0, 1]
    print("q^2 group sums: 24,96; normalized weights:", {r: str(w) for r, w in weights.items()})
    return weights, index[1], index[-1]


def action_coefficients(positive_index, negative_index):
    u, v = F(1), F(4)
    sd = (F(3, 3) + F(3, 2), F(3, 3) - F(3, 2))
    asd = (F(2, 3) - F(2, 2), F(2, 3) + F(2, 2))
    sd_action = u * sd[0] + v * sd[1]
    asd_action = u * asd[0] + v * asd[1]
    short_gap = asd_action - sd_action
    long_gap = 2 * v - 3 * u
    assert (sd, asd) == ((F(5, 2), F(-1, 2)), (F(-1, 3), F(5, 3)))
    assert (sd_action, asd_action, short_gap, long_gap) == (F(1, 2), F(19, 3), F(35, 6), 5)
    assert F(1, 5) < u / v < F(13, 17)
    print(f"local action (+3,-2): {(str(sd_action), str(asd_action))}; gaps: {short_gap}, {long_gap}")

    plus = tuple(5 * x - y for x, y in zip(positive_index, negative_index, strict=True))
    minus = tuple(5 * y - x for x, y in zip(positive_index, negative_index, strict=True))
    comparison = tuple(13 * y - 17 * x for x, y in zip(positive_index, negative_index, strict=True))
    assert plus == (F(2, 5), 10, 4)
    assert minus == (F(38, 5), -2, 4)
    assert comparison == (14, -34, -4)
    assert sum(comparison) == -24
    assert sum(coefficient * dim for coefficient, dim in zip(comparison, (1, 3, 8), strict=True)) == -120
    print("equal generator weights: J=-24c-6eta; all generators: J=-120c-6eta")
    return long_gap


def resonances(weights, long_gap):
    half = F(1, 2)
    spin = (0, 0, half, half)
    direction = (0, 0, 1, -1)
    candidates = set()
    for _, q, _, _, _ in TOWERS:
        # A vanishing character implies integral 2qd.
        candidates.update(F(j, 2 * abs(q)) for j in range(2 * abs(q)))

    by_angle = {}
    for d in sorted(candidates):
        towers = tuple(
            name for name, q, _, _, _ in TOWERS
            if all((component + q * d * coord) % 1 == 0
                   for component, coord in zip(spin, direction, strict=True))
        )
        if towers:
            by_angle[d] = towers

    # Classify independently by the total circle character and compare exhaustively.
    from_half_steps = defaultdict(list)
    for name, q, _, _, _ in TOWERS:
        for j in range(abs(q)):
            from_half_steps[F(2 * j + 1, 2 * abs(q))].append(name)
    assert by_angle == {d: tuple(names) for d, names in from_half_steps.items()}
    assert len(by_angle) == 13

    soft_weights = {d: 4 * sum(weights[name] for name in towers)
                    for d, towers in by_angle.items()}
    expected = {
        F(1, 12): 6, F(5, 12): 6, F(7, 12): 6, F(11, 12): 6,
        F(1, 8): 8, F(3, 8): 8, F(5, 8): 8, F(7, 8): 8, F(1, 4): 8, F(3, 4): 8,
        F(1, 2): 4, F(1, 6): 3, F(5, 6): 3,
    }
    assert soft_weights == expected
    strong = {d: w for d, w in soft_weights.items() if w > long_gap}
    assert tuple(24 * d for d in strong) == (2, 3, 6, 9, 10, 14, 15, 18, 21, 22)

    # If the ASD positive trace is below 1/4 and T*lambda is below 1/12,
    # the analytic inequality exp(-T*lambda) >= 1-T*lambda gives this margin.
    common_bound = max(long_gap + F(1, 4) - weight * F(11, 12) for weight in strong.values())
    assert common_bound == F(-1, 4)
    for d, towers in by_angle.items():
        print(d, ",".join(towers), soft_weights[d])
    print(f"resonances: {len(by_angle)}; reversals certified at {len(strong)} angles; middle gap < {common_bound}")


def main():
    if not __debug__:
        raise SystemExit("Replay requires assertions")
    for name, expected in SOURCES.items():
        assert sha256((HERE / name).read_bytes()).hexdigest() == expected, name
    for source in (SMOOTHING, LOCAL_ACTION):
        run_path(str(HERE / source), run_name="__main__")
    weights, positive_index, negative_index = group_traces()
    long_gap = action_coefficients(positive_index, negative_index)
    resonances(weights, long_gap)


if __name__ == "__main__":
    main()
