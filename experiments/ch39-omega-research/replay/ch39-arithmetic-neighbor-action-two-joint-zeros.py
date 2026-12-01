"""Compare the original square actions at consecutive actual zeta zeros."""

from hashlib import sha256
from itertools import combinations, pairwise
import json
from pathlib import Path
import re

from flint import acb, arb, ctx


HERE = Path(__file__).resolve().parent
SOURCE_COMMIT = "f0027eed1ad3e9e2908fd24b87e2ac4141cc1b6b"
ADDRESS_SOURCE = "ch39-plaquette-plane-stiffness-stationarity.md"
LOW_SOURCE = "ch39-99596-minimum-joint-height-word.md"
HIGH_SOURCE = "ch39-raw-mirror-enriched-4194305-reveal.json"
CONTROL_SOURCE = "ch39-raw-mirror-forward-256-reveal-truth.json"
SOURCES = {
    ADDRESS_SOURCE: "3f8114e48aece5846764b3a0a1e2d1ce97b8adb1d900868a2b5c4324e9a41dd1",
    LOW_SOURCE: "e4b7cdc0f219992c3e3e28854281dc6b660813a68faceb410e556c94ba404748",
    HIGH_SOURCE: "77f11c2b9507d2f2c4063175925c8c787faf3cc5f6dd80ecbd9820573257a4f2",
    CONTROL_SOURCE: "9e7fa2c3ad93326802a5194d247ce17abb26ebb6ec3195896657e5945cde7bbf",
}
PLANES = tuple(f"{i}{j}" for i, j in combinations(range(1, 6), 2))
TARGETS = (99596, 4194321)
CONTROL = range(131073, 131329)
OUTER_RADIUS = 16
HEIGHT_SCALE = 2**40
OUTPUT_SCALE = 10**9
CHARACTER_COUNTS = (3, 7, 4, 1)
ADDRESS_COLUMNS = ("12", "13", "15", "25", "34", "35", "45")
ADDRESS_ROW = re.compile(r"^\| \\\(\((-?\d+),(-?\d+)\)\\\) \| ([0-9 |]+) \|$", re.M)


def read_source(name):
    data = (HERE / name).read_bytes()
    assert sha256(data).hexdigest() == SOURCES[name], name
    return data.decode("utf-8")


def address_counts():
    columns = {plane: {} for plane in ADDRESS_COLUMNS}
    for p, q, cells in ADDRESS_ROW.findall(read_source(ADDRESS_SOURCE)):
        mode = (int(p), int(q))
        for plane, count in zip(ADDRESS_COLUMNS, cells.split(" | "), strict=True):
            assert mode not in columns[plane]
            columns[plane][mode] = int(count)
    for plane in ("14", "23", "24"):
        columns[plane] = columns["13"]
    counts = {plane: columns[plane] for plane in PLANES}
    assert all(len(row) == 15 and sum(row.values()) == 13**4 for row in counts.values())
    assert sum(row[0, 0] for row in counts.values()) == 284220
    assert {mode: count for mode, count in counts["34"].items() if count and mode != (0, 0)} == {
        (0, 2): 128
    }
    return counts


def hardy_sign(height, log_pi):
    theta = acb(arb(1) / 4, height / 2).lgamma().imag - height * log_pi / 2
    value = acb(arb(1) / 2, height).zeta() * acb(0, theta).exp()
    assert value.imag.contains(0)
    return sign(value.real)


def sign(value):
    assert value > 0 or value < 0, value
    return 1 if value > 0 else -1


def certify_heights(numbers):
    zeros = acb.zeta_zeros(numbers.start, len(numbers))
    heights, evidence = {}, {}
    log_pi = arb.pi().log()
    for n, zero in zip(numbers, zeros, strict=True):
        assert zero.real == arb(1) / 2
        height = zero.imag
        word = int((height * HEIGHT_SCALE + arb(1) / 2).floor().unique_fmpz())
        ticks = [2 * word - 1, 2 * word + 1]
        left, right = (arb(k) / (2 * HEIGHT_SCALE) for k in ticks)
        assert left < height < right
        counts = [int(t.zeta_nzeros().unique_fmpz()) for t in (left, right)]
        signs = [hardy_sign(t, log_pi) for t in (left, right)]
        assert counts == [n - 1, n] and signs[0] == -signs[1]
        heights[n] = left.union(right)
        evidence[n] = [word, ticks, counts, signs]
    assert all(a < b for a, b in pairwise(heights.values()))
    return heights, evidence


def published_labels():
    low = read_source(LOW_SOURCE)
    assert "$F_1=3$" in low and "[74650.48828125,74650.49609375]" in low
    high = json.loads(read_source(HIGH_SOURCE))
    control = json.loads(read_source(CONTROL_SOURCE))
    assert high["reference"] == control["reference"] == 35
    assert high["feedback"] == control["feedback"] == 1
    assert control["fraction_bits"] == 40
    high_row, = (row for row in high["rows"] if row["n"] == TARGETS[1])
    assert [high_row["actual"][field] for field in ("gauge", "F1", "joint")] == [1, 3, 1]
    rows = control["rows"]
    assert [row[0] for row in rows] == list(CONTROL)
    assert all(gauge in (0, 1) and joint in (0, 1) and joint <= gauge for _, _, gauge, joint in rows)
    assert [n for n, _, gauge, _ in rows if gauge] == [131115, 131156]
    assert not any(joint for _, _, _, joint in rows)
    words = b"".join(word.to_bytes(8, "big") for _, word, _, _ in rows)
    assert sha256(words).hexdigest() == "03621f06308b1d79228873f57357091328ecd63a57988095b34c8d5d2ec0afcb"
    return high_row["zero"], rows


def actions(heights, counts):
    theta = {d: (1 - arb(d) / 1734).acos() for d in (244, 724, 804)}
    omega = (theta[724] - theta[244], theta[804] - theta[244])
    result = {}
    for n, height in heights.items():
        costs = {}
        for p, q in counts["12"]:
            if p == q == 0:
                continue
            angle = height * (p * omega[0] + q * omega[1])
            line = 1 - angle.cos()
            matter = CHARACTER_COUNTS[1] * line + sum(
                CHARACTER_COUNTS[k] * (1 - (k * angle).cos()) for k in (2, 3)
            )
            costs[p, q] = (line, matter)
        result[n] = {
            plane: tuple(
                sum(modes[mode] * cost[k] for mode, cost in costs.items())
                for k in (0, 1)
            )
            for plane, modes in counts.items()
        }
    return result


def differences(values, n, offset):
    return tuple(
        tuple(values[n + offset][plane][k] - values[n][plane][k] for plane in PLANES)
        for k in (0, 1)
    )


def mixed_difference(rows, weights, ratio):
    line, matter = rows
    return sum(w * (a + ratio * b) for w, a, b in zip(weights, line, matter, strict=True))


def bounds(value):
    scaled = value * OUTPUT_SCALE
    return [int(scaled.lower().floor().unique_fmpz()), int(scaled.upper().ceil().unique_fmpz())]


def pure_actions(neighbors, weights):
    low, high = (neighbors[n] for n in TARGETS)
    axis = PLANES.index("34")
    low_line_successor = low[1][0]
    high_line_dual = tuple((a + 7 * b) / 8 for a, b in zip(high[-1][0], high[1][0], strict=True))
    high_matter_successor = high[1][1]
    low_matter_axis = [low[k][1][axis] for k in (-1, 1)]
    low_matter_positive_weights = [
        sum(w * d for w, d in zip(weights, low[k][1], strict=True)) for k in (-1, 1)
    ]
    assert all(x < 0 for x in (*low_line_successor, *high_line_dual, *high_matter_successor))
    assert all(x > 0 for x in (*low_matter_axis, *low_matter_positive_weights))
    return {
        "99596_single_line_successor_by_plane": list(map(bounds, low_line_successor)),
        "99596_matter_plane_34_neighbors": list(map(bounds, low_matter_axis)),
        "99596_matter_positive_weights_neighbors": list(map(bounds, low_matter_positive_weights)),
        "4194321_single_line_dual_weights_previous_next": ["1/8", "7/8"],
        "4194321_single_line_dual_by_plane": list(map(bounds, high_line_dual)),
        "4194321_matter_successor_by_plane": list(map(bounds, high_matter_successor)),
    }


def equal_planes(neighbors):
    result = {}
    for n, rows in neighbors.items():
        sums = {k: tuple(map(sum, rows[k])) for k in (-1, 1)}
        assert all(x < 0 for x in sums[1])
        signed = [a - b for a, b in sums.values()]
        assert all(x > 0 for x in signed)
        result[n] = {
            "line_matter_neighbors": [list(map(bounds, sums[k])) for k in (-1, 1)],
            "line_minus_matter_neighbors": list(map(bounds, signed)),
        }
    return result


def fitted_ratios(neighbors, weights):
    low_successor = neighbors[TARGETS[0]][1]
    proposed_successor = [a + 2 * b for a, b in zip(*low_successor, strict=True)]
    assert all(x < 0 for x in proposed_successor)
    # Each fixed-weight difference is A + rB. The binding lower and upper
    # bounds both come from successors, at the low and high targets respectively.
    roots, proposed = {}, {}
    for n, rows in neighbors.items():
        proposed[n] = {}
        for k in (-1, 1):
            a = mixed_difference(rows[k], weights, 0)
            b = sum(w * d for w, d in zip(weights, rows[k][1], strict=True))
            assert sign(b) == (-1 if (n, k) == (TARGETS[1], 1) else 1)
            roots[n, k] = -a / b
            proposed[n][k] = bounds(a + 2 * b)
    lower = roots[TARGETS[0], 1]
    upper = roots[TARGETS[1], 1]
    assert all(roots[n, -1] < lower for n in TARGETS)
    assert 2 < lower < arb(17) / 8 < upper
    return {
        "ratio_2_at_99596_successor_by_plane": list(map(bounds, proposed_successor)),
        "ratio_2_with_positive_weights_neighbors": proposed,
        "strict_common_ratio_interval_endpoint_enclosures": [bounds(lower), bounds(upper)],
    }


def outer_check(values, weights, ratio):
    output = {}
    for n in TARGETS:
        margins = {
            k: mixed_difference(differences(values, n, k), weights, ratio)
            for k in range(-OUTER_RADIUS, OUTER_RADIUS + 1)
            if k
        }
        signs = {k: sign(value) for k, value in margins.items()}
        assert signs[-1] == signs[1] == 1
        failures = sorted((k for k, value in signs.items() if value < 0), key=lambda k: (abs(k), k))
        first_radius = abs(failures[0])
        output[n] = {
            "differences_by_offset": {k: bounds(d) for k, d in margins.items()},
            "first_failure_radius": first_radius,
            "first_failure_indices": [n + k for k in failures if abs(k) == first_radius],
            "first_lower_on_each_side": [n + next(k for k in failures if k*s > 0) for s in (-1, 1)],
        }
    return output


def control_check(rows, values, weights, ratio):
    margins = {
        n: [mixed_difference(differences(values, n, k), weights, ratio) for k in (-1, 1)]
        for n in CONTROL
    }
    signs = {n: list(map(sign, row)) for n, row in margins.items()}
    selected = {n for n, row in signs.items() if row == [1, 1]}
    scores = {}
    for column, label in ((2, "gauge"), (3, "joint")):
        positive = {row[0] for row in rows if row[column] == 1}
        negative = set(CONTROL) - positive
        scores[label] = {
            "true_positive": len(selected & positive),
            "false_positive": len(selected & negative),
            "false_negative": len(positive - selected),
            "true_negative": len(negative - selected),
            "false_positive_rate": [len(selected & negative), len(negative)],
        }
    return {
        "outside_neighbors": [CONTROL.start - 1, CONTROL.stop],
        "selected_indices": sorted(selected),
        "endpoint_differences": {n: list(map(bounds, margins[n])) for n in (CONTROL.start, CONTROL.stop - 1)},
        "scores": scores,
    }


def main():
    if not __debug__:
        raise SystemExit("Replay requires Python assertions.")
    ctx.prec, ctx.threads = 192, 1
    counts = address_counts()
    high_zero, control_rows = published_labels()
    heights, evidence = {}, {}
    ranges = [
        *(range(n - OUTER_RADIUS, n + OUTER_RADIUS + 1) for n in TARGETS),
        range(CONTROL.start - 1, CONTROL.stop + 1),
    ]
    for numbers in ranges:
        cuts, certificates = certify_heights(numbers)
        heights.update(cuts)
        evidence.update(certificates)
    assert arb("74650.48828125") < heights[TARGETS[0]] < arb("74650.49609375")
    high_fields = ("word", "cut_ticks_2^-41", "strip_counts", "hardy_Z_signs")
    assert evidence[TARGETS[1]] == [high_zero[name] for name in high_fields]
    assert all(evidence[n][0] == word for n, word, _, _ in control_rows)
    values = actions(heights, counts)
    neighbors = {
        n: {k: differences(values, n, k) for k in (-1, 1)}
        for n in TARGETS
    }
    weights = tuple(arb(1) if plane == "34" else arb(1) / 2**20 for plane in PLANES)
    ratio = arb(17) / 8
    output = {
        "source_commit": SOURCE_COMMIT,
        "source_sha256": SOURCES,
        "planes": PLANES,
        "matter_character_counts_for_absolute_powers_0_1_2_3": CHARACTER_COUNTS,
        "height_cut_denominator": 2 * HEIGHT_SCALE,
        "height_record_fields": ["rounded_word", "cut_ticks", "strip_counts", "hardy_Z_signs"],
        "height_records": evidence,
        "difference_interval_scale": OUTPUT_SCALE,
        "pure_actions": pure_actions(neighbors, weights),
        "equal_planes": equal_planes(neighbors),
        "fitted_ratios": fitted_ratios(neighbors, weights),
        "fitted_witness": {
            "plane_34_weight": "1",
            "other_plane_weights": "1/1048576",
            "line_matter_coefficients": ["1", "17/8"],
            "outer_check_radius": OUTER_RADIUS,
            "outer_checks": outer_check(values, weights, ratio),
            "control": control_check(control_rows, values, weights, ratio),
        },
    }
    print(json.dumps(output, sort_keys=True, separators=(",", ":"), allow_nan=False))


if __name__ == "__main__":
    main()
