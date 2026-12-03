"""Replay the signed cubic comparison and anomaly arithmetic with Arb and integers."""

from fractions import Fraction
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path

import flint
from flint import acb, arb, ctx


MODEL_PIN = "fcbd199db37a151a0c8f7fc36ef1fcc5e365b7e8"
MODEL_INPUTS = {
    "ch39-prime-cubic-flux-selector.json": "70c2ee882f43e54413642c8599874b32c9697148205c7bd6df4b8d6ad4af7f70",
    "ch39-flux-origin-integral.json": "3360b2cdcb9128e94195c5bf699b9a6269f4208a7943ff5ceeff30f4910268fd",
    "ch39-vortex-flux-selection.md": "cb3ca49a5b7c55635364e8226ddfeccc497ae0398bc4606a08d862254cd3c69c",
    "ch39-vortex-seven-chiral-kernels.md": "3f8928cf462c0c4dfb06d44c4adf49c02e5cb91a65bea574def341473bd60d9a",
    "ch39-vortex-families-index.md": "99c28d1ff35ab55aa45b4612059e26d4b519cf43dea35dd3dea14aef194cb2c1",
    "ch39-rank-five-baryon-flavor-anomaly.md": "cd814bfb945415d85c16e04226143e6ec0045c2deee931ed475602885a8223e5",
    "ch39-three-condensate-vortex-shape.md": "5e126cd7feb6e7d68014cb7a891841bc1e3dfc5f684a2c15340b782d7797031d",
    "ch39-prime-holonomy-vortex-zero-mode-splitting.md": "bfdc4a49b0579cf1376223cfc79524b87be03f83b134bc2fec899b91a68fe011",
}
HEIGHT = 2048
COUNT = 1561
PRIME = 19
SCALE = 10**6

# Name, color dimension, weak dimension, color cubic index, y=6Y, flavor X.
MULTIPLETS = (
    ("Q", 3, 2, 1, 1, 1),
    ("L", 1, 2, 0, -3, 1),
    ("u^c", 3, 1, -1, -4, -1),
    ("d^c", 3, 1, -1, 2, -1),
    ("e^c", 1, 1, 0, 6, -1),
)
# Flavor q, electric k=3 Q_em, color multiplicity, color cubic index.
WEIGHTS = (
    (1, 2, 3, 1), (1, -1, 3, 1), (1, 0, 1, 0), (1, -3, 1, 0),
    (-1, -2, 3, -1), (-1, 1, 3, -1), (-1, 3, 1, 0),
)
PAIRS = tuple(combinations(range(1, 5), 2))


def open_bounds(value, places):
    scale = 10**places
    lower = int((value * scale).lower().floor().fmpz())
    upper = int((value * scale).upper().ceil().fmpz())
    assert arb(lower) / scale < value < arb(upper) / scale
    return [lower, upper]


def zeros_and_traces():
    assert arb(HEIGHT).zeta_nzeros() == COUNT
    zeros = acb.zeta_zeros(1, COUNT + 1)
    assert all(z.real == arb(1) / 2 for z in zeros)
    heights = [z.imag for z in zeros]
    assert 0 < heights[0]
    assert all(a < b for a, b in zip(heights, heights[1:]))
    assert heights[-2] < HEIGHT < heights[-1]
    log_prime = arb(PRIME).log()
    angles = [log_prime * height for height in heights[:-1]]
    distances = {}
    for charge in (1, 2, 3, 6):
        lower_bounds = []
        for angle in angles:
            turns = charge * angle / (2 * arb.pi())
            floor = turns.lower().floor()
            assert turns.upper().floor() == floor
            fraction = turns - floor
            assert 0 < fraction < 1
            lower_bounds.append(min(fraction.lower(), (1 - fraction).lower()))
        distance = min(lower_bounds)
        bound = int((10**9 * distance).lower().floor().fmpz())
        assert bound > 0
        distances[str(charge)] = bound
    harmonic = {
        frequency: 2 * sum(acb(0, -frequency * angle).exp() for angle in angles) / HEIGHT
        for frequency in (1, 3)
    }
    traces = {
        magnitude: (-3 * arb.pi() / (2 * magnitude)).exp() * harmonic[3 // magnitude]
        for magnitude in (1, 3)
    }
    seven_weight_factor = sum(
        dim * (-2 * arb.pi() / arb(16 + k * k).sqrt()).exp()
        for _, k, dim, _ in WEIGHTS
    ) / 15
    seven_weight_trace = seven_weight_factor * harmonic[1]
    assert seven_weight_trace.imag < 0
    report = {
        "prime": PRIME,
        "height": HEIGHT,
        "count": COUNT,
        "ordinate_endpoints_units": "1e-12",
        "first_19_ordinates": [open_bounds(height, 12) for height in heights[:19]],
        "last_included_ordinate": open_bounds(heights[-2], 12),
        "first_excluded_ordinate": open_bounds(heights[-1], 12),
        "distance_of_q_angle_over_2pi_from_integers_lower_units_1e-9": distances,
        "trace_endpoints_units": "1e-12",
        "positive_flux_real_imag": {
            str(m): [open_bounds(value.real, 12), open_bounds(value.imag, 12)]
            for m, value in traces.items()
        },
        "negative_flux_rule": "complex conjugate at the same marked Wilson angle",
        "positive_three_seven_weight_color_normalized_real_imag": [
            open_bounds(seven_weight_trace.real, 12), open_bounds(seven_weight_trace.imag, 12),
        ],
    }
    return traces, report


def threshold(difference, classical_gap):
    """Enclose the unique increasing crossing in integer units of 1e-6."""
    def sign(endpoint):
        value = difference(arb(endpoint) / SCALE) - classical_gap
        if value < 0:
            return -1
        assert value > 0
        return 1

    lower, upper = 0, SCALE
    assert sign(lower) == -1
    while sign(upper) < 0:
        lower, upper = upper, 2 * upper
    while upper - lower > 1:
        middle = (lower + upper) // 2
        if sign(middle) < 0:
            lower = middle
        else:
            upper = middle
    assert sign(lower) == -1 and sign(upper) == 1
    return [lower, upper]


def rankings(traces):
    positive = json.loads(Path(__file__).with_name("ch39-prime-cubic-flux-selector.json").read_bytes())
    thermal = json.loads(Path(__file__).with_name("ch39-flux-origin-integral.json").read_bytes())
    report = {}
    for mode in ("marked", "relaxed"):
        discount = {
            m: -value.real if mode == "marked" else abs(value) for m, value in traces.items()
        }
        one, three = discount[1], discount[3]
        assert 0 < one < three / 100
        for m in (1, 3):
            assert open_bounds(-discount[m], 9) == positive["finite"][mode][f"flux_{m}"]
        report[mode] = {
            "abs3_vs_abs1": open_bounds(18 / (three - one), 6),
            "abs3_vs_abs2": open_bounds(9 / three, 6),
            "free_shapes_kappa_1_abs3_vs_zero": open_bounds((27 + arb(1) / 2) / three, 6),
            "free_shapes_kappa_6_abs3_vs_zero": open_bounds(45 / three, 6),
            "unit_square_kappa_6_abs3_vs_zero": open_bounds(45 / three, 6),
        }
        assert report[mode]["abs3_vs_abs1"] == positive["finite"][mode]["minimum_coupling_open"]

    one, three = abs(traces[1]), abs(traces[3])
    upstream_intervals = {row["inverse_temperature"]: row["strict_threshold_times_10000"]
                          for row in thermal["thresholds"]}
    report["thermal_common_offset"] = {}
    for beta in (Fraction(1, 4), Fraction(1), Fraction(4)):
        inverse_temperature = arb(beta.numerator) / beta.denominator

        def reduction(coupling, amplitude):
            return (inverse_temperature * coupling * amplitude).bessel_i(0).log() / inverse_temperature

        def difference(coupling):
            return reduction(coupling, three) - reduction(coupling, one)

        row = {
            "abs3_vs_abs1": threshold(difference, 18),
            "free_shapes_kappa_1_abs3_vs_zero": threshold(lambda g: reduction(g, three), arb(55) / 2),
            "free_shapes_kappa_6_abs3_vs_zero": threshold(lambda g: reduction(g, three), 45),
        }
        old = upstream_intervals[str(beta)]
        assert old[0] * 100 < row["abs3_vs_abs1"][0] < row["abs3_vs_abs1"][1] < old[1] * 100
        report["thermal_common_offset"][str(beta)] = row
    return {"threshold_endpoints_units": "1e-6", "by_prescription": report}


def wedge(pair, complement):
    axes = pair + complement
    if len(set(axes)) < 4:
        return 0
    return (-1) ** sum(first > second for first, second in combinations(axes, 2))


def anomaly():
    labels = ("C^3", "C^2y", "W^2y", "y^3", "grav_y",
              "C^2X", "W^2X", "y^2X", "yX^2", "X^3", "grav_X")
    rows = {}
    for name, color, weak, cubic_color, hypercharge, flavor in MULTIPLETS:
        dimension = color * weak
        color_index = int(color == 3)
        weak_index = int(weak == 2)
        rows[name] = (
            weak * cubic_color, weak * color_index * hypercharge,
            color * weak_index * hypercharge, dimension * hypercharge**3,
            dimension * hypercharge, weak * color_index * flavor,
            color * weak_index * flavor, dimension * hypercharge**2 * flavor,
            dimension * hypercharge * flavor**2, dimension * flavor**3, dimension * flavor,
        )
    sums = tuple(map(sum, zip(*rows.values(), strict=True)))
    assert sums == (0, 0, 0, 0, 0, 0, 4, -72, 0, 1, 1)
    weak_doublets_per_family = sum(color for _, color, weak, _, _, _ in MULTIPLETS if weak == 2)
    assert 3 * weak_doublets_per_family == 12

    electric_rows = [
        (cubic_color, int(dim == 3) * k, dim * k**3, dim * k,
         int(dim == 3) * q, dim * k * k * q, dim * k * q * q, dim * q**3, dim * q)
        for q, k, dim, cubic_color in WEIGHTS
    ]
    electric = tuple(map(sum, zip(*electric_rows, strict=True)))
    assert electric == (0, 0, 0, 0, 0, 0, 0, 1, 1)

    families = {}
    for sign in (-1, 1):
        indices = []
        graded_c1 = dict.fromkeys(PAIRS, 0)
        for q, k, multiplicity, _ in WEIGHTS:
            parts = {(1, 2): q, (1, 3): k, (3, 4): 3 * sign * q}
            index = sum(parts[a] * parts[b] * wedge(a, b) for a, b in combinations(parts, 2))
            indices.append(index)
            for complement in PAIRS:
                graded_c1[complement] -= multiplicity * q**2 * sum(
                    value * wedge(pair, complement) for pair, value in parts.items()
                )
        assert indices == [3 * sign] * 7
        assert graded_c1 == {pair: {(1, 2): -3 * sign, (3, 4): -1}.get(pair, 0) for pair in PAIRS}
        families[str(sign)] = {
            "index_by_weight": indices,
            "graded_c1_h12_h34": [graded_c1[1, 2], graded_c1[3, 4]],
            "actual_c1_h12_h34": [sign * graded_c1[1, 2], sign * graded_c1[3, 4]],
            "external_three_family_traces": [3 * sign * value for value in sums],
            "lens_eta": str(Fraction(-sign, 3)),
        }

    # In Q[z]/(z^2+z+1), (1-z)^3 = -3 - 6z = 3(z^2-z).
    # For q=+1, z/(1-z)^3 + z^2/(1-z^2)^3 = -1/3; q=-1 reverses it.
    root = acb(arb(-1) / 2, arb(3).sqrt() / 2)
    for charge in (-1, 1):
        eta = sum(z**charge / (1 - z)**3 for z in (root, root.conjugate())) / 3
        assert eta.overlaps(acb(arb(-charge) / 9))

    return {
        "labels": labels,
        "left_handed_per_family_by_representation": rows,
        "left_handed_per_family_total": sums,
        "electric_labels": ("C^3", "C^2E", "E^3", "grav_E",
                            "C^2X", "E^2X", "EX^2", "X^3", "grav_X"),
        "electric_per_family_total": electric,
        "weak_doublets_in_three_families": 12,
        "by_flux_sign": families,
    }


def main():
    for name, digest in MODEL_INPUTS.items():
        assert sha256(Path(__file__).with_name(name).read_bytes()).hexdigest() == digest, name
    ctx.prec = 160
    traces, data = zeros_and_traces()
    return {
        "model_pin": MODEL_PIN,
        "python_flint": flint.__version__,
        "flint": flint.__FLINT_VERSION__,
        "precision_bits": ctx.prec,
        "actual_zeros": data,
        "rankings": rankings(traces),
        "anomalies": anomaly(),
    }


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    print(json.dumps(main(), indent=2))
