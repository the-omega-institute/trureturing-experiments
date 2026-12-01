"""Replay positive Wilson winding certificates on the original two-clock torus."""

from collections import Counter
from hashlib import sha256
from itertools import combinations
from math import gcd
from pathlib import Path
from runpy import run_path

from flint import acb, arb, arb_mat, ctx

BASELINE_COMMIT = "121cfa777696f169d6084f85030349e2916be392"
BASELINE_FILE = "ch39-two-joint-zeros-short-loop-action-cone.py"
BASELINE_SHA256 = "10d6170cf52d80eeb7828b588d8db79c2301b3eca89f17ad8ad703a5ecf75166"
SEPARATOR_DENOMINATOR = 10**8
COEFFICIENT_SCALE = 10**12
READING_SCALE = 10**6
TARGETS = (99596, 4194321)
COMPETITOR = 315

# The separator numerators and supports were selected numerically. Each claim
# below is checked afresh with exact integers and Arb enclosures.
MODELS = {
    "single_line": {
        "separator": (15599212, -1631400963, 33710204, 865063486),
        "stationary": (1, 2, 3, 4, 5),
        "strict_minima": (4, 5, 15, 26, 29),
    },
    "fifteen_weight": {
        "separator": (-559587, -2356130, 503826, 624678),
        "stationary": (1, 3, 4, 35, 36),
        "strict_minima": (8, 29, 35, 50, 55),
    },
}


def square_histogram(baseline):
    edges = baseline["closed_edges"]()
    total, planes = Counter(), {}
    for i, j in combinations(range(1, 6), 2):
        word = (i, j, -i, -j)
        vertices = baseline["path_offsets"](word)
        assert len(set(vertices[:-1])) == 4 and vertices[-1] == vertices[0]
        counts = baseline["histogram"](baseline["circulation_field"](word, edges))
        assert counts.total() == baseline["VOLUME"]
        total.update(counts)
        planes[f"{i},{j}"] = counts.total() - counts[0, 0]
    rows = [(*address, count) for address, count in sorted(total.items())]
    digest = sha256(baseline["encode"](rows).encode("ascii")).hexdigest()
    assert digest == baseline["BASELINE_HISTOGRAMS"][1, 2, -1, -2]
    assert len(planes) == 10 and total.total() == 285610 and sum(planes.values()) == 1390
    assert total[1, 0] > 0 and total[0, 1] > 0
    return total, {"address_counts": rows, "sha256": digest, "nonzero_by_plane": planes}


def winding_readings(baseline, counts, powers, angles, maximum):
    return {
        k: {
            index: baseline["derivatives"](
                counts, 10, angle, {k * power: weight for power, weight in powers.items()}
            )
            for index, angle in angles.items()
        }
        for k in range(1, maximum + 1)
    }


def stacked_gradient(readings):
    return [component for index in TARGETS for component in readings[index][1:3]]


def separator_certificate(readings, numerator, last_excluded, bounds):
    separator = [arb(number) / SEPARATOR_DENOMINATOR for number in numerator]
    projections = {}
    for k in range(1, last_excluded + 1):
        gradient = stacked_gradient(readings[k])
        projection = sum(a * b for a, b in zip(separator, gradient, strict=True))
        assert projection > 0, (k, projection)
        projections[k] = bounds(projection, READING_SCALE)
    return {
        "last_excluded_winding": last_excluded,
        "numerator": numerator,
        "denominator": SEPARATOR_DENOMINATOR,
        "projections_e6": projections,
    }


def witness(readings, support, require_minima, bounds):
    columns = [stacked_gradient(readings[k]) + [arb(1)] for k in support]
    system = arb_mat(list(zip(*columns, strict=True)))
    rhs = arb_mat([[0], [0], [0], [0], [1]])
    determinant = system.det()
    assert not determinant.contains(0), determinant
    solution = system.inv() * rhs
    weights = [solution[i, 0] for i in range(len(support))]
    assert all(weight > 0 for weight in weights), weights
    residual = system * solution - rhs
    assert all(residual[i, 0].contains(0) for i in range(len(support)))

    competitor_value = sum(weight * readings[k][COMPETITOR][0]
                           for k, weight in zip(support, weights, strict=True))
    targets = {}
    for index in TARGETS:
        value, _, _, h11, h12, h22 = (
            sum(weight * field for weight, field in zip(weights, fields, strict=True))
            for fields in zip(*(readings[k][index] for k in support), strict=True)
        )
        hessian_det = h11 * h22 - h12 * h12
        if require_minima:
            assert h11 > 0 and hessian_det > 0, (index, h11, hessian_det)
            assert competitor_value < value, (index, competitor_value, value)
        assert value > 0
        targets[index] = {
            "action_e6": bounds(value, READING_SCALE),
            "hessian_upper_triangle_e6": [
                bounds(entry, READING_SCALE) for entry in (h11, h12, h22)
            ],
            "hessian_determinant_e6": bounds(hessian_det, READING_SCALE),
        }

    # At each k, the power-one character contains (k,0) and (0,k) and all
    # other active frequencies are in k Z^2. Their sum of lattices is gcd(k) Z^2.
    assert gcd(*support) == 1
    return {
        "windings": support,
        "system_determinant_e6": bounds(determinant, READING_SCALE),
        "coefficients_e12": [bounds(weight, COEFFICIENT_SCALE) for weight in weights],
        "active_frequency_span": [[1, 0], [0, 1]],
        "competitor_action_e6": bounds(competitor_value, READING_SCALE),
        "targets": targets,
    }


def main():
    if not __debug__:
        raise SystemExit("Replay requires Python assertions.")
    ctx.prec, ctx.threads = 192, 1
    path = Path(__file__).resolve().with_name(BASELINE_FILE)
    assert sha256(path.read_bytes()).hexdigest() == BASELINE_SHA256, path
    baseline = run_path(str(path))
    counts, histogram = square_histogram(baseline)
    clocks, angles, guards = baseline["height_guards"]()
    assert tuple(angles) == TARGETS
    competitor = acb.zeta_zero(COMPETITOR)
    assert competitor.real == arb(1) / 2 and competitor.imag > 0
    angles[COMPETITOR] = tuple(competitor.imag * clock for clock in clocks)
    bounds = baseline["bounds"]
    certificates = {}
    for name, model in MODELS.items():
        powers = baseline["POWERS"][name]
        assert powers[1] > 0
        stationary, minima = model["stationary"], model["strict_minima"]
        readings = winding_readings(baseline, counts, powers, angles, minima[-1])
        certificates[name] = {
            "character_powers": powers,
            "least_stationary_winding": stationary[-1],
            "separator": separator_certificate(
                readings, model["separator"], stationary[-1] - 1, bounds
            ),
            "stationarity_witness": witness(readings, stationary, False, bounds),
            "strict_minima_witness": witness(readings, minima, True, bounds),
        }
    report = {
        "baseline_commit": BASELINE_COMMIT,
        "baseline_file": BASELINE_FILE,
        "baseline_sha256": BASELINE_SHA256,
        "edge_sha256": baseline["EDGE_SHA256"],
        "square_histogram": histogram,
        "height_denominator": baseline["HEIGHT_DENOMINATOR"],
        "height_certificates": guards,
        "competitor_index": COMPETITOR,
        "competitor_height_e12": bounds(competitor.imag, 10**12),
        "clock_radians_per_height_e18": [bounds(clock, 10**18) for clock in clocks],
        "arb_precision_bits": ctx.prec,
        "arb_threads": ctx.threads,
        "models": certificates,
    }
    print(baseline["encode"](report))


if __name__ == "__main__":
    main()
