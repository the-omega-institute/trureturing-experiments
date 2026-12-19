"""Replay the conditional score-TV certificate for the 279-copy phase policy."""

import argparse
from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
from math import comb, lcm
from pathlib import Path
from runpy import run_path

REPLAY = Path(__file__).resolve().parent
CAPTURES = REPLAY / "phase-r107-score-captures"
PREFIX = "flat-product-phase-"
RADIUS = F(33, 625000)
TAU = F(2867, 10**12)
EXTENDED_TAU = F(6040203868, 10**18)
HORIZON = 279
GRID = 10**12
AGREE, DISAGREE = F(14, 125), F(6, 125)
NEUTRAL = (-1, 0)

SOURCE_HASHES = {
    "product-converse.py": "e188956a300e2a9c5b69524b896bf919039576683909541376dbd981dcef4397",
    "full-law-audit.py": "f7907c0ee7e7bef9aeb8dc5cd31bce0268937603e0264eb6f78b92e06d3a44a7",
    "censored-bellman.js": "b0533affa50321dcf87f8912e7dd6cd27ad3f2ab0a2de1c45862d84ae030c07b",
}
CAPTURE_HASHES = {
    "observable-policy.txt": "380e39738943814a1ca87875b145e9272702bad78f861b316f9ecbb0f39413c0",
    "nominal.jsonl": "ca5272255b9347131b2e73daa025b87622f3c33b9063fdf8c70b0c64c4bb0018",
    "conditional-envelopes.txt": "73c758111538ded09627965d6cf28551eb0e499c9291045f4197ed910a21faf4",
}
BALANCED = (49999932342, 49999932621)
JOINT = (50030179555, 50030179834)
SETTING_BALANCED = (50005085991, 50005086270)
RECTANGLE_BOUNDED = (50005388684, 50005388963)


def check_digest(path, digest):
    assert sha256(path.read_bytes()).hexdigest() == digest, path


def check_captures(args):
    for name, digest in CAPTURE_HASHES.items():
        check_digest(CAPTURES / name, digest)
    pairs = (
        ("observable-policy.txt", args.native_capture, args.native_exit),
        ("nominal.jsonl", args.nominal_capture, args.nominal_exit),
        ("conditional-envelopes.txt", args.envelopes_capture, args.envelopes_exit),
    )
    for name, capture, exit_path in pairs:
        pinned_exit = (CAPTURES / name).with_suffix(".exit").read_bytes()
        assert pinned_exit == b"0\n"
        if capture is not None:
            assert capture.read_bytes() == (CAPTURES / name).read_bytes(), capture
            assert exit_path.read_bytes() == pinned_exit, exit_path

    header = [
        "caps=12,12,12,12,4,13 tune=52808 shared_penalty=52808 "
        "orbit_states=3107230 oriented_states=94921875",
        "planning_grid_reliability=966367515/1073741824",
    ]
    for filename, modes in (
        ("observable-policy.txt", (("balanced", BALANCED), ("joint_tv", JOINT))),
        ("conditional-envelopes.txt", (
            ("setting_balanced", SETTING_BALANCED), ("rectangle_bounded", RECTANGLE_BOUNDED),
        )),
    ):
        expected = header + [
            f"{mode} radius_ppm=52.8 raw_tv=52800/1000000000 "
            f"risk=[{lo},{hi}]/{GRID} strict_pass={int(hi < GRID//20)}"
            for mode, (lo, hi) in modes
        ]
        assert (CAPTURES / filename).read_text().splitlines() == expected
        assert all(hi - lo == HORIZON for _, (lo, hi) in modes)


def check_risk():
    nominal_check = run_path(str(REPLAY / (PREFIX + "full-law-audit.py")))
    lower = nominal_check["nominal_lower"](CAPTURES / "nominal.jsonl")
    assert lower == F(2276575517214829069, 45515100937101770752) > F(1, 20)

    assert (RADIUS - TAU, RADIUS) == (F(52797133, GRID), F(52800000, GRID))
    reference_risk = F(BALANCED[1], GRID)
    restricted_upper = F(49999999992, GRID)
    second_moment_increment = 2 * TAU**2 / DISAGREE
    a = HORIZON * second_moment_increment
    assert 0 < a < 1
    variance = a / (1 - a)
    assert reference_risk < restricted_upper < F(1, 20)
    squared_margin = (restricted_upper - reference_risk)**2 - (
        reference_risk * (1 - reference_risk) * variance
    )
    assert squared_margin > 0
    for lo, _ in (JOINT, SETTING_BALANCED, RECTANGLE_BOUNDED):
        assert F(lo, GRID) > F(1, 20)

    print(f"nominal_278_lower={lower}")
    print(f"raw_tv_band=[{RADIUS - TAU},{RADIUS}] conditional_score_tv={TAU}")
    print(f"restricted_risk<{restricted_upper} strict_margin>{F(1,20)-restricted_upper}")
    print(f"strict_squared_margin={squared_margin}")


def check_likelihood(reference_min):
    assert reference_min == F(60033, 1250000)
    reference_error = F(BALANCED[1], GRID)
    max_relative_step = F(1, 10**6)
    # This makes descending plus-minus followed by ascending minus the
    # exact likelihood order for both positive steps tested below.
    assert HORIZON * max_relative_step * (1 + max_relative_step) < 1
    totals = sorted(
        ((plus, minus, HORIZON - plus - minus, comb(HORIZON, plus) * comb(HORIZON - plus, minus))
         for plus in range(HORIZON + 1) for minus in range(HORIZON - plus + 1)),
        key=lambda row: (row[0] - row[1], -row[1]),
        reverse=True,
    )
    assert len(totals) == 39340
    denominator = reference_min.denominator
    hit = reference_min.numerator
    neutral = denominator - 2 * hit
    hit_powers = [hit**count for count in range(HORIZON + 1)]
    neutral_powers = [neutral**count for count in range(HORIZON + 1)]
    total_weight = denominator**HORIZON
    error_weight = reference_error * total_weight
    tail_weight = 0
    for index, (plus, minus, same, multiplicity) in enumerate(totals):
        weight = multiplicity * hit_powers[plus + minus] * neutral_powers[same]
        if tail_weight + weight > error_weight:
            break
        tail_weight += weight
    assert (plus, minus, same) == (11, 3, 265) and index == 18499
    assert tail_weight < error_weight < tail_weight + weight
    cutoff_plus, cutoff_minus = plus, minus
    remainder = reference_error - F(tail_weight, total_weight)
    cases = (
        (EXTENDED_TAU, 499999999999999917098, True),
        (EXTENDED_TAU + F(1, 10**18), 500000000000000028649, False),
    )
    for score_tv, expected_floor, passed in cases:
        step = score_tv / reference_min
        assert 0 < step <= max_relative_step
        masses = (reference_min + score_tv, reference_min - score_tv, 1 - 2 * reference_min)
        common = lcm(*(mass.denominator for mass in masses))
        plus_powers, minus_powers, same_powers = [
            [int(mass * common)**count for count in range(HORIZON + 1)] for mass in masses
        ]
        tail = sum(
            multiplicity * plus_powers[plus] * minus_powers[minus] * same_powers[same]
            for plus, minus, same, multiplicity in totals[:index]
        )
        cutoff_ratio = (1 + step)**cutoff_plus * (1 - step)**cutoff_minus
        error_bound = F(tail, common**HORIZON) + remainder * cutoff_ratio
        floor = (error_bound.numerator * 10**22) // error_bound.denominator
        assert floor == expected_floor and (error_bound < F(1, 20)) == passed
        print(f"score_tv={score_tv} likelihood_risk=[{floor},{floor + 1}]/10^22 pass={passed}")
    assert RADIUS - EXTENDED_TAU == F(13198489949033, 250000000000000000)
    print(f"extended_raw_tv_band=[{RADIUS - EXTENDED_TAU},{RADIUS}]")


def score_row(raw, labels, retained_edges):
    scores = Counter()
    for mass, label in zip(raw, labels):
        scores[label if label[0] in retained_edges else NEUTRAL] += mass
    return scores


def score_distance(a, b):
    return sum(abs(a[label] - b[label]) for label in a.keys() | b.keys()) / 2


def check_rows(model):
    model["check_fixtures_and_bases"]()
    ports = model["RAW_PORTS"]
    edges = model["REGISTRY"]
    settings = tuple(model["EDGE_SETTINGS"][edge] for edge in edges)
    assert settings == ((4, 0), (4, 0), (2, 3), (1, 2), (0, 1), (3, 4))

    bases = [model["basis"](i) for i in model["PORTS"]]
    balanced = (F(1, 2), F(1, 2))
    tilted = ((RADIUS + EXTENDED_TAU) / (2 * RADIUS), (RADIUS - EXTENDED_TAU) / (2 * RADIUS))
    whole_budget = (F(1), F(0))
    laws = (
        (RADIUS, balanced),
        (RADIUS - EXTENDED_TAU, balanced),
        (RADIUS, tilted),
        (RADIUS, tilted[::-1]),
        (RADIUS, whole_budget),
    )
    transitions = {
        i: {
            (radius, allocation): model["transition"](model["sign_swap"](radius, i, allocation))
            for radius, allocation in laws
        }
        for i in model["PORTS"]
    }
    raw_rows = projections = 0
    reference_min = F(1)
    for fixture in model["FIXTURES"]:
        x, y, c, z = fixture
        signs = (x, y, x*c, y*c, c, z)
        density = model["density"](fixture)
        for i, j in ports:
            live = tuple(e for e, setting in enumerate(settings) if setting == (i, j))
            width = len(live)
            raw = tuple(model["born"](density, bases[i][u][0], bases[j][v][0]) for u, v in ports)
            labels = []
            for u, v in ports:
                _, support_a, sign_a = bases[i][u]
                _, support_b, sign_b = bases[j][v]
                if (support_a, support_b) in edges:
                    edge = edges.index((support_a, support_b))
                    assert edge in live
                    labels.append((edge, -sign_a*sign_b*signs[edge]))
                else:
                    labels.append(NEUTRAL)
            expected_counts = {(e, s): 2 for e in live for s in (-1, 1)}
            expected_counts[NEUTRAL] = 25 - 4*width
            assert Counter(labels) == expected_counts
            assert raw == tuple(F(5+2*s, 125) for _, s in labels)
            assert sum(raw) == 1
            # Every pair of distinct raw cells permits a full endpoint transfer.
            assert RADIUS <= min(raw) and RADIUS <= 1 - max(raw)
            raw_rows += 1

            reference = model["apply"](raw, transitions[i][RADIUS, balanced])
            reference_scores = score_row(reference, labels, live)
            for (radius, allocation), channel in transitions[i].items():
                if width == 2:
                    doses = {edge: radius * share for edge, share in zip(live, allocation)}
                else:
                    doses = {edge: radius for edge in live}
                observed = model["apply"](raw, channel)
                assert observed == tuple(
                    mass - sign*doses.get(edge, F(0))/2
                    for mass, (edge, sign) in zip(raw, labels)
                )
                assert min(observed) > 0 and sum(observed) == 1
                assert model["total_variation"](raw, observed) == sum(doses.values())
                assert model["marginals"](raw) == model["marginals"](observed)
                distance = score_distance(reference_scores, score_row(observed, labels, live))
                expected_distance = sum(abs(dose - RADIUS/width) for dose in doses.values())
                assert distance == expected_distance
                if width == 2 and allocation == whole_budget:
                    assert distance == RADIUS > EXTENDED_TAU
                elif width == 2 and allocation != balanced:
                    assert distance == EXTENDED_TAU
                elif width:
                    assert distance == RADIUS - radius
                else:
                    assert distance == 0

            for mask in product((False, True), repeat=width):
                retained = {e for e, keep in zip(live, mask) if keep}
                projected = score_row(reference, labels, retained)
                expected = {NEUTRAL: 1 - F(4*len(retained), 25)}
                for edge in retained:
                    expected[edge, 1] = AGREE - RADIUS/width
                    expected[edge, -1] = DISAGREE + RADIUS/width
                assert projected == expected and min(projected.values()) >= DISAGREE
                reference_min = min(reference_min, min(projected.values()))
                projections += 1

    assert raw_rows == 400 and projections == 512
    print(f"fixtures=16 raw_rows={raw_rows} raw_cells={25*raw_rows} cap_projections={projections}")
    print("both balanced endpoints and both asymmetric branches verified")
    print("stationary whole-budget shared-edge law has score TV above the restriction")

    return reference_min


def main():
    if not __debug__:
        raise SystemExit("Assertions must be enabled.")
    parser = argparse.ArgumentParser(description=__doc__)
    for source in ("native", "nominal", "envelopes"):
        parser.add_argument(f"--{source}-capture", type=Path)
        parser.add_argument(f"--{source}-exit", type=Path)
    args = parser.parse_args()
    for source in ("native", "nominal", "envelopes"):
        if bool(getattr(args, f"{source}_capture")) != bool(getattr(args, f"{source}_exit")):
            parser.error(f"Supply --{source}-capture and --{source}-exit together.")

    for name, digest in SOURCE_HASHES.items():
        check_digest(REPLAY / (PREFIX + name), digest)
    check_captures(args)
    check_risk()
    reference_min = check_rows(run_path(str(REPLAY / (PREFIX + "product-converse.py"))))
    check_likelihood(reference_min)


if __name__ == "__main__":
    main()
