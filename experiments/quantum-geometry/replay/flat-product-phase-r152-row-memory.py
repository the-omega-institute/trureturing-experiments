"""Exact private-row quotient and public stopped-law replay for R152."""
from argparse import ArgumentParser
from collections import defaultdict
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations, product
from math import comb
from pathlib import Path
import json

DECODER = "flat-product-phase-r147-ordered-obstruction.py"
DECODER_SHA256 = "7b8145135a269b4ff82dc513aebd71ae387d1e93e86b4e10ecad6e044b14bc94"
BORN_SHA256 = "e188956a300e2a9c5b69524b896bf919039576683909541376dbd981dcef4397"


def load_model(source_dir):
    path = source_dir / DECODER
    source = path.read_bytes()
    if sha256(source).hexdigest() != DECODER_SHA256:
        raise SystemExit(f"Decoder source hash mismatch: {path}")
    model = {"__name__": "pinned_decoder"}
    exec(compile(source, str(path), "exec"), model)
    assert model["BORN_SHA256"] == BORN_SHA256
    return model


def cylinder(model, groups):
    """Exhaust the source-conditioned histories by exact path-count recursion."""
    Q = model["Q"]
    match, controller = model["MATCH"], model["controller"]
    h_index = model["SYMBOLS"].index("h")
    star_index = model["SYMBOLS"].index("star")
    assert model["WITNESS"] == (1, 1, 1, 1)
    assert match == ((0, 0),) * 2 + ((3, 4),) * 24
    assert controller(()) == controller(match[:1]) == (0, 0)
    assert match[2] in groups["+"] and len(groups["+"]) == 2
    idle_mass = (Q[h_index] / 25) ** 2
    benign = (model["delta"] - model["beta"]) / 2
    reversed_star = model["alpha"] / 2
    assert min(idle_mass, benign, reversed_star) > 0

    # Keyed by actual score and actual number of reversals. Each count
    # counts distinct ordered retained histories, each mass is unconditional.
    histories = {(0, 0): (1, idle_mass)}
    layers = []
    for n in range(1, 23):
        assert controller(match[:n+1]) == (3, 4)
        counts, weights = defaultdict(int), defaultdict(F)
        for (score, defects), (count, mass) in histories.items():
            assert score == n - 1 - 2*defects and abs(score) < 22
            cells, kernels = model["decoder"](score)
            star = kernels[star_index]
            assert sum(star.values()) == 1 and min(star.values()) >= 0
            matched = {
                (dest, kept): Q[star_index] * star[i] / len(groups[shown])
                for i, (dest, kept, shown) in enumerate(cells)
                if match[n+1] in groups[shown] and star.get(i, 0) > 0
            }
            # Exactly these two positive cells extend every live history.
            assert matched == {(score+1, "+"): benign,
                               (score-1, "-"): reversed_star}
            for (dest, kept), probability in matched.items():
                key = dest, defects + int(kept == "-")
                counts[key] += count
                weights[key] += mass * probability
        assert counts.keys() == weights.keys() == {
            (n-2*d, d) for d in range(n+1)
        }
        for d in range(n+1):
            key = n-2*d, d
            assert counts[key] == comb(n, d)
            assert weights[key] == counts[key]*idle_mass*benign**(n-d)*reversed_star**d > 0
        assert sum(counts.values()) == 2**n
        assert sum(weights.values()) == idle_mass*(benign+reversed_star)**n
        histories = {key: (counts[key], weights[key]) for key in counts}
        layers.append({"singletons": n, "states": len(histories),
                       "positive_histories": sum(counts.values())})

    assert controller(match[:24]) == (3, 4)
    assert controller(match[:25]) == (3, 4)
    assert len(histories) == 23
    classes = []
    for d in range(23):
        score = 22-2*d
        count, mass = histories[score, d]
        individual = idle_mass*reversed_star**d*benign**(22-d)
        assert mass == individual*count
        classes.append({"D": d, "score": score, "histories": count,
                        "mass_each_Q": str(individual),
                        "mass_total_Q": str(mass),
                        "representative_retained_word": "-"*d + "+"*(22-d)})
    return {
        "fixture": model["WITNESS"], "base_word": "h^2 star^22",
        "displayed_prefix": "(0,0)^2 (3,4)^22",
        "star_positions": list(range(3, 25)),
        "idle_h_mass": str(idle_mass), "benign_star_match_mass": str(benign),
        "reversed_star_match_mass": str(reversed_star), "layers": layers,
        "classes_by_defect_count": classes, "history_count": 2**22,
        "total_mass_Q": str(sum(mass for _, mass in histories.values())),
        "P_cylinder_mass": "0", "next_paid_shot": 25,
        "next_setting": controller(match[:24]),
    }


def audit_rows(model, groups_by_sign):
    rows = {}
    audit = {}
    nominal = dict(zip(("+", "-", "N"), (model["A"], model["B"], model["N"])))
    for law_name, law in model["LAWS"].items():
        assert sum(law) == 1 and min(law) >= 0
        is_anchor = law_name == "P_anchor"
        radius = model["s"] if is_anchor else model["r"]
        expected = dict(zip(("+", "-", "N"),
                            (model["h"], model["l"], model["N"]) if is_anchor
                            else (model["a"], model["b"], model["N"])))
        for sign, groups in groups_by_sign.items():
            fine = {port: expected[g]/len(ports)
                    for g, ports in groups.items() for port in ports}
            born = {port: nominal[g]/len(ports)
                    for g, ports in groups.items() for port in ports}
            assert len(fine) == 25 and sum(fine.values()) == 1
            assert sum(abs(fine[p]-born[p]) for p in fine)/2 == radius
            private = {}
            for z in range(-22, 24):
                row = model["fine_row"](model["grouped_row"](z, law), groups)
                assert sum(row.values()) == 1 and min(row.values()) >= 0
                assert model["project"](row, lambda cell: cell[2]) == fine
                assert all(-22 <= dest <= 23 for dest, _, _ in row)
                private[z] = row
            rows[law_name, sign] = private
            audit[law_name, sign] = fine
    for sign in groups_by_sign:
        for z in range(-22, 24):
            p, q = (rows[name, sign][z] for name in model["LAWS"])
            assert model["project"](p, lambda cell: cell[:2]) == model["project"](q, lambda cell: cell[:2])
    return rows, audit


def quotient(model, groups, private):
    scores = tuple(range(-22, 23, 2))
    markers = [(z+1, "+", (3, 4)) for z in scores]
    matrix = [[private[z].get(marker, F(0)) for marker in markers] for z in scores]
    for i, row in enumerate(matrix):
        assert row[i] > 0 and all(v == 0 for j, v in enumerate(row) if i != j)
    for x, y in combinations(scores, 2):
        assert private[x].get((x+1, "+", (3, 4)), 0) > 0
        assert private[y].get((x+1, "+", (3, 4)), 0) == 0
    # The diagonal is strictly positive, so the marker matrix has rank 23.
    # Every convex mixture of M fresh kernels factors this matrix through M.
    assert matrix[scores.index(0)][scores.index(0)] == F(1788247192719, 31948000000000)
    assert matrix[0][0] == F(894118516719, 15974000000000)
    assert matrix[-1][-1] == F(31947637, 1000000000)
    assert private[2].get((1, "+", (3, 4)), 0) == 0
    # D determines the fresh joint row, including the two cap rows.
    # The full table of positive grouped cells determines all 25 fine labels.
    tables = []
    for d in range(23):
        z = 22-2*d
        grouped = model["grouped_row"](z, model["Q"])
        assert model["fine_row"](grouped, groups) == private[z]
        tables.append({"D": d, "incoming_score": z,
                       "cells": [{"successor": dest, "retained": kept,
                                  "displayed_group": shown, "Q_group": str(p),
                                  "Q_each_fine": str(p/len(groups[shown]))}
                                 for (dest, kept, shown), p in sorted(grouped.items()) if p]})
    return {
        "row_interface": ["successor_score", "retained_group", "displayed_fine_report"],
        "fresh_base_symbol_integrated_out": True,
        "fine_groups": groups, "scores": scores, "markers": markers,
        "marker_matrix_Q": [[str(x) for x in row] for row in matrix],
        "pairwise_distinctions": len(list(combinations(scores, 2))),
        "marker_rank": len(scores), "minimum_states": len(scores),
        "minimum_fixed_width_bits": (len(scores)-1).bit_length(),
        "known_D_additional_bits": 0, "rows_by_D": tables,
    }


def public_stopped(model, rows, projections):
    """Compare every terminal fine transcript with one public row per shot."""
    match, controller = model["MATCH"], model["controller"]
    ports = tuple(product(range(5), repeat=2))
    idle = {label: F(1, 25) for label in ports}
    certificates = {}
    for (law_name, sign), private in rows.items():
        predictive = projections[law_name, sign]
        live = {0: F(1)}
        public_live = F(1)
        stopped_private, stopped_public = {}, {}
        live_masses = []
        for i, matched in enumerate(match):
            assert controller(match[:i]) == ((0, 0) if i < 2 else (3, 4))
            shown_mass = defaultdict(F)
            next_live = defaultdict(F)
            public_row = idle if i < 2 else predictive
            for score, mass in live.items():
                # Idle base draws are integrated out. They do not update score.
                row = ({(score, "N", label): p for label, p in idle.items()}
                       if i < 2 else private[score])
                for (dest, _, label), weight in row.items():
                    if weight:
                        shown_mass[label] += mass*weight
                        if label == matched:
                            next_live[dest] += mass*weight
            assert dict(shown_mass) == {label: public_live*p for label, p in public_row.items()}
            for label in ports:
                if label != matched:
                    transcript = match[:i] + (label,)
                    assert controller(transcript) == -1
                    stopped_private[transcript] = shown_mass[label]
                    stopped_public[transcript] = public_live*public_row[label]
            public_live *= public_row[matched]
            assert sum(next_live.values()) == public_live
            live = dict(next_live)
            live_masses.append(str(public_live))
        assert controller(match) == 1
        stopped_private[match] = sum(live.values())
        stopped_public[match] = public_live
        assert stopped_private == stopped_public
        assert len(stopped_public) == 26*24+1
        assert all(x > 0 for x in stopped_public.values())
        assert sum(stopped_public.values()) == 1
        certificates[f"{law_name}_sign_{sign}"] = {
            "sign": sign, "fixtures_with_this_sign": 8,
            "idle_fine_mass": str(idle[matched]),
            "singleton_match_mass": str(predictive[(3, 4)]),
            "live_masses_after_every_shot": live_masses,
            "terminal_transcripts_checked": len(stopped_public),
            "acceptance_mass": str(stopped_public[match]),
            "rejection_mass": str(1-stopped_public[match]),
            "additional_private_bits": 0,
            "transcript_distribution_formula": "For first mismatch at shot t, product of all earlier matching probabilities times the predictive probability of that fine label. For all matches, product of 26 matching probabilities.",
        }
    return certificates


def main():
    if not __debug__:
        raise SystemExit("Run with Python assertions enabled.")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--source-dir", type=Path, default=Path(__file__).resolve().parent,
                        help="directory containing the two pinned accepted replay sources")
    args = parser.parse_args()
    model = load_model(args.source_dir)
    groups = model["born_audit"](args.source_dir)
    assert model["r"] == F(13, 250000) and model["s"] == F(52363, 10**9)
    assert model["P"][model["SYMBOLS"].index("star")] == 0
    cylinder_result = cylinder(model, groups[1])
    rows, projections = audit_rows(model, groups)
    result = {
        "source_sha256": {DECODER: DECODER_SHA256, model["BORN_SOURCE"]: BORN_SHA256},
        "radii": {"P_anchor": str(model["s"]), "Q_target": str(model["r"])},
        "cylinder": cylinder_result,
        "joint_quotient": quotient(model, groups[1], rows["Q_target", 1]),
        "public_stopped": public_stopped(model, rows, projections),
        "row_audit": {
            "physical_fixtures": 16, "fixture_signs": 2,
            "private_score_rows_per_law_and_sign": 46,
            "laws": list(model["LAWS"]), "joint_half_L1_TV_on_25_fine_labels": True,
            "public_projection_independent_of_private_score": True,
            "idle_fine_law": "uniform nominal",
            "stop_rule": "first mismatch gives -1, all 26 matches give +1",
        },
    }
    print(json.dumps(result, indent=2, sort_keys=True, allow_nan=False))


if __name__ == "__main__":
    main()
