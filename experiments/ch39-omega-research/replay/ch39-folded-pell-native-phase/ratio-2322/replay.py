"""Replay the residual depth-124 physical 2322 terminal-ratio cut."""

import argparse
from collections import Counter
from fractions import Fraction as Q
from hashlib import sha256
import json
from math import ceil, floor
import os
from pathlib import Path
from runpy import run_path
import subprocess
import sys
from tempfile import TemporaryDirectory
from types import SimpleNamespace


HERE = Path(__file__).resolve().parent
SUFFIX = "23223231132231132231132231132232311322311322311322311322311321321321231231"
PHASES = ((30, 30), (31, 31), (32, 31))
CUT_ROW, DEPTH, CENTERS, PREFIX_CENTERS = 50, 124, 42, 17
GRID = 2**56
DIRECTIONS = ("below", "above", "overlap")
INLET_DIRECTIONS = ("below", "above", "inside")
PINS = {
    "r549-ratio-receipt.json": "763ea49a40c8efe3778522e2b37260f66f65cc9a995ef490ddb84f143243d16d",
    "r550-audit-receipt.json": "722ff462de0efba3b21b5b10bd76a6b3361bdb55686d0dfdd6f011b60e79ae7e",
    "census.cpp": "c23c498a07a7796b24a7b597494cfc8f1950c358f0f0a1bcf64d67f1fd27df48",
}
TIE_PINS = {
    "replay.py": "1e8100f1e556501659c2a6fe31900e7e691a65608dae49a45866283dc992ca79",
    "matched.py": "b4779a22a5ca6df81534a7297a3e8f5cc9fb31cd08bbbb23cfb5fc4af3bb6d95",
    "receipt.json": "c5a9425080f1a49f986c4874da5c7f8f42431ed524b6f86b86e06c84698b2420",
}


def read_pinned(path, digest):
    raw = path.read_bytes()
    if sha256(raw).hexdigest() != digest:
        raise ValueError(f"SHA-256 mismatch for {path}")
    return raw


def dyadic(bounds):
    lo, hi = bounds
    return [floor(lo * GRID), ceil(hi * GRID)]


def phase_keys(rows):
    keys = {(s, z, u): n for s, z, u, n in rows}
    assert len(keys) == len(rows) and all(n > 0 for n in keys.values())
    return keys


def replay_prior(phase_dir, tie_dir):
    for name, digest in TIE_PINS.items():
        read_pinned(tie_dir / name, digest)
    tie = SimpleNamespace(**run_path(str(tie_dir / "replay.py")))
    for name, digest in tie.LANDED_PINS.items():
        read_pinned(phase_dir / name, digest)
    landed = SimpleNamespace(**run_path(str(phase_dir / "replay.py")))
    expected = read_pinned(tie_dir / "receipt.json", TIE_PINS["receipt.json"])
    replayed = subprocess.check_output(
        [sys.executable, "-IBS", str(tie_dir / "replay.py"), "--landed-phase", str(phase_dir)],
    )
    if replayed != expected:
        raise ValueError("The depth-124 tie replay differs from its pinned receipt.")
    audit = json.loads(read_pinned(tie_dir / "r546-phase-audit.json", tie.R546_SHA))
    return landed, tie, json.loads(replayed), audit["ledger"]


def ledger_for_cut(landed, tie, prior, ledger):
    groups = prior["physical_suffix_results"]
    counts = prior["independent_census"]
    full = phase_keys([[s, *cell] for s, row in groups.items() for cell in row["phase_cells"]])
    assert full == phase_keys(ledger["remaining_cells"])
    earlier = {
        tuple(row["key"]) for row in ledger["landed_one_run_keys"] + ledger["new_classes"]
    } | {tuple(ledger["landed_four_run_key"]), tuple(ledger["prior_29_29_key"])}
    assert len(earlier) == counts["prior_removed_phase_keys"] == 29
    assert tuple(ledger["anchor_key"]) in earlier

    whole = {
        key: n for key, n in full.items()
        if groups[key[0]]["whole_suffix_bound"]["contrast_e100"][1] < 0
    }
    assert len(whole) == counts["whole_suffix_phase_keys"] == 32
    assert len({s for s, _, _ in whole}) == 14
    assert sum(whole.values()) == counts["whole_suffix_joins_excluded"] == 27_597_506
    ending_33 = groups[SUFFIX]["prefix_ends_33"]
    assert ending_33["contrast_e100"][1] == -114914980971651
    partial = phase_keys([[SUFFIX, *cell] for cell in ending_33["phase_counts"]])
    new_keys = {(SUFFIX, z, u) for z, u in PHASES}
    assert partial.keys() == new_keys
    assert new_keys.isdisjoint(whole.keys() | earlier)
    assert {key for key in earlier if key[0] == SUFFIX} == {(SUFFIX, 32, 32)}
    assert all(tie.key_for_word(landed, row["word"]) not in new_keys
               for row in ledger["r541_sample_keys"])
    assert sum(partial.values()) == counts["restricted_joins_excluded"] == 2_238_464

    residual = {key: n - partial.get(key, 0) for key, n in full.items() if key not in whole}
    assert residual == phase_keys(counts["residual_phase_counts"])
    assert sum(residual.values()) == counts["conditional_ceiling"] == 4_278_784
    assert all(residual[key] > 0 for key in new_keys)
    return full, partial, residual


def native_census(edges, c, e, window, inlet, exchange):
    inputs = [*dyadic(c), *dyadic(e), *dyadic(window), *dyadic(inlet), SUFFIX, exchange]
    inputs.extend(end for row in edges for end in row)
    with TemporaryDirectory(dir=HERE, prefix=".ratio-build-") as temp:
        binary = Path(temp) / "census"
        subprocess.run(
            ["c++", "-std=c++17", "-O3", "-Wall", "-Wextra", "-Werror",
             "-fsanitize=undefined", "-fno-sanitize-recover=undefined",
             str(HERE / "census.cpp"), "-o", str(binary)],
            env={**os.environ, "TMPDIR": temp}, check=True,
        )
        output = subprocess.check_output(
            [str(binary)], text=True, input=" ".join(map(str, inputs)),
        )
    lines = iter(output.splitlines())
    for phase in PHASES:
        z, u, old_count = map(int, next(lines).split())
        assert (z, u) == phase
        ratio = {}
        for direction in DIRECTIONS:
            count, gap, prefix = next(lines).split()
            ratio[direction] = {
                "joins": int(count), "minimum_gap_numerator": int(gap), "example": prefix,
            }
        tags = list(map(int, next(lines).split()))
        assert len(tags) == len(edges)
        contexts = next(lines).split()
        inlet_counts = dict(zip(INLET_DIRECTIONS, map(int, next(lines).split()), strict=True))
        yield {
            "z": z, "u": u, "prior_33": old_count, "ratio": ratio, "cut_tags": {
                str(tag): n for tag, n in enumerate(tags) if n
            },
            "last_three": contexts, "diagnostic_row50_inlet_counts": inlet_counts,
        }
    assert next(lines, None) is None


def verify_extremal(landed, c, window, prefix, direction, gap, phase):
    assert len(prefix) == CUT_ROW and not prefix.endswith("33")
    assert landed.prefix_class(prefix) == (PREFIX_CENTERS, *phase)
    word = prefix + SUFFIX
    tags = [0, landed.follow(prefix), landed.follow(word)]
    assert tags[-1] == 4
    interval = landed.DirectInterval
    retention = interval(*c)
    state = mirror = landed.seed(interval)
    for row in word:
        state = landed.step(state, row, retention)
        mirror = landed.step(mirror, row.translate(landed.MIRROR), retention)
        assert state == (*mirror[:3], -mirror[3])
    ratio = state[0]
    window_lo, window_hi = dyadic(window)
    if direction == "below":
        assert ratio.hi <= Q(window_lo - gap, GRID)
    else:
        assert direction == "above"
        assert ratio.lo >= Q(window_hi + gap, GRID)
    return {
        "tags_0_50_124": tags,
        "landed_terminal_ratio_e35": [floor(ratio.lo * 10**35), ceil(ratio.hi * 10**35)],
    }


def main():
    if not __debug__:
        raise RuntimeError("Replay requires Python assertions.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--landed-phase", type=Path, default=HERE.parent)
    parser.add_argument("--tie-port", type=Path, default=HERE.parent / "tie-124")
    args = parser.parse_args()
    source = {name: read_pinned(HERE / name, digest) for name, digest in PINS.items()}
    submitted = json.loads(source["r549-ratio-receipt.json"])
    audit = json.loads(source["r550-audit-receipt.json"])
    assert audit["independent_source_sha256"]["audit_ratio.cpp"] == PINS["census.cpp"]
    landed, tie, prior, ledger = replay_prior(args.landed_phase.resolve(), args.tie_port.resolve())
    full, partial, residual = ledger_for_cut(landed, tie, prior, ledger)

    scale = prior["terminal_window_denominator"]
    assert scale == 2**128
    window_numerators = prior["terminal_window_e128_binary"]
    assert window_numerators == submitted["terminal_window_e128_binary"] == audit["terminal_window_e128"]
    window = tuple(Q(n, scale) for n in window_numerators)
    outer_scale = landed.INPUTS["r529_cut_grid"]
    outer = [Q(n, outer_scale) for n in landed.INPUTS["r529_outer_window_grid_bounds"]]
    assert outer[0] <= window[0] <= landed.WINDOW[0] < landed.WINDOW[1] <= window[1] <= outer[1]
    bracket = (landed.ETA_LO, landed.ETA_HI)
    assert list(map(str, bracket)) == prior["eta_bracket"] == submitted["eta_closed_bracket"] == audit["closed_strength_bracket"]
    c, e = (landed.C_LO, landed.C_HI), (landed.E_LO, landed.E_HI)
    assert 0 < c[0] <= c[1] < (1 - e[1] * landed.M) / (1 - e[0])
    side_lo = (1 - e[1] * landed.M) / (1 - e[0])
    side_hi = (1 + e[1] * landed.M) / (1 - e[1])
    assert landed.R_SEED * c[0]**41 * side_lo**83 > window[1]
    assert landed.R_SEED * c[1]**43 * side_hi**81 < window[0]

    exchange = SUFFIX.translate(landed.MIRROR)
    assert SUFFIX == submitted["physical_suffix"] == audit["physical_suffix"]
    assert exchange == submitted["exchange_suffix"] == audit["exchange_suffix"]
    assert len(SUFFIX) == DEPTH - CUT_ROW and SUFFIX.count("3") == CENTERS - PREFIX_CENTERS
    cuts, cells, summary = landed.depth_124_screen()
    assert summary["center_count"] == CENTERS
    assert cells[exchange] == [[z, u, full[SUFFIX, z, u]] for z, u in PHASES] + [[32, 32, 36]]
    inlet = cuts[exchange]
    assert dyadic(window) == audit["terminal_window_e56"]
    assert dyadic(inlet) == audit["row50_inlet_e56"]

    native = landed.NATIVE_DFA
    edges = native.TRANSITIONS
    assert native.SEED == (2, 1, 1, -2) and native.CENTER_SCORE_STATES == {4, 10}
    reachable = {0}
    for _ in range(CUT_ROW):
        reachable = {end for tag in reachable for end in edges[tag]}
    assert sorted(reachable) == audit["reachable_cut_tags"] == prior["independent_census"]["reachable_row_50_tags"]
    assert 4 in native.ACCEPTING and 14 not in native.ACCEPTING
    assert all(landed.follow(SUFFIX, tag) == 4 and landed.follow(exchange, tag) == 14
               for tag in reachable)

    prefix_counts = tie.prefix_counts(edges, PREFIX_CENTERS, PHASES)
    coarse = audit["coarse_screen_excluded_contexts_e128"]
    assert set(coarse) == {"121", "321"}
    assert all(lo <= hi < window_numerators[0] for lo, hi in coarse.values())
    totals, inlet_totals, by_tag = Counter(), Counter(), Counter()
    results = []
    for phase, row, approved, original in zip(
        PHASES, native_census(edges, c, e, window, inlet, exchange),
        audit["census"], submitted["phase_cells"], strict=True,
    ):
        z, u = phase
        key = SUFFIX, z, u
        row["full"] = landed.class_sizes(CUT_ROW, PREFIX_CENTERS)[phase]
        row["residual"] = residual[key]
        assert row == approved
        assert row["full"] == full[key] == sum(prefix_counts[phase].values())
        assert row["prior_33"] == partial[key] == landed.class_sizes(CUT_ROW - 2, PREFIX_CENTERS - 2)[phase]
        assert row["prior_33"] == sum(n for (_, trailing), n in prefix_counts[phase].items() if trailing == 2)
        tags = Counter()
        for (tag, trailing), n in prefix_counts[phase].items():
            if trailing < 2:
                tags[str(tag)] += n
        assert row["cut_tags"] == tags
        assert sum(tags.values()) == row["residual"] == row["full"] - row["prior_33"]
        assert set(row["last_three"]).isdisjoint(coarse)
        assert all(not context.endswith("33") for context in row["last_three"])
        assert (original["z"], original["u"]) == phase
        assert original["full_joins"] == row["full"] and original["previously_excluded_joins"] == row["prior_33"]
        for direction, sign in row["ratio"].items():
            n, gap = sign["joins"], sign["minimum_gap_numerator"]
            original_sign = original["census"][direction]
            assert n == original_sign["joins"]
            totals[direction] += n
            if n:
                assert Q(gap, GRID) >= Q(original_sign["minimum_gap_lower_numerator"], submitted["ratio_grid_denominator"]) > 0
                sign.update(verify_extremal(landed, c, window, sign["example"], direction, gap, phase))
            else:
                assert gap == 0 and sign["example"] == "-"
        assert sum(sign["joins"] for sign in row["ratio"].values()) == row["residual"]
        assert sum(row["diagnostic_row50_inlet_counts"].values()) == row["residual"]
        by_tag.update(tags)
        inlet_totals.update(row["diagnostic_row50_inlet_counts"])
        results.append(row)

    assert totals == audit["totals"] == submitted["totals"] == {"below": 1_020_118, "above": 42, "overlap": 0}
    assert inlet_totals == audit["diagnostic_row50_inlet_totals"]
    removed = sum(totals.values())
    before = sum(residual.values())
    remaining = {key: n for key, n in residual.items() if key[0] != SUFFIX}
    other, = {s for s, _, _ in remaining}
    after = sum(remaining.values())
    assert other == audit["remaining_suffix"] and other.startswith("1322")
    assert before == audit["previous_ceiling"] == submitted["prior_conditional_ceiling"]
    assert removed == audit["new_cut"] == submitted["newly_excluded_joins"]
    assert before - removed == after == audit["remaining_ceiling"] == submitted["remaining_conditional_ceiling"]
    gap = min(sign["minimum_gap_numerator"] for row in results for sign in row["ratio"].values() if sign["joins"])
    assert gap == audit["minimum_certified_gap_numerator_e56"]
    assert Q(gap, GRID) >= Q(submitted["minimum_gap_lower_numerator"], submitted["ratio_grid_denominator"])

    receipt = {
        "depth": DEPTH,
        "cut_row": CUT_ROW,
        "center_count": CENTERS,
        "prefix_centers": PREFIX_CENTERS,
        "physical_suffix": SUFFIX,
        "exchange_suffix": exchange,
        "closed_strength_bracket": list(map(str, bracket)),
        "ratio_window": {"denominator": scale, "numerators": window_numerators},
        "native_grid_denominator": GRID,
        "native_terminal_window": dyadic(window),
        "minimum_certified_gap_numerator": gap,
        "census": results,
        "terminal_ratio_counts": totals,
        "diagnostic_row50_inlet_counts": inlet_totals,
        "dfa": {
            "root": 0, "reachable_cut_tags": sorted(reachable), "cut_tag_counts": by_tag,
            "physical_terminal": 4, "exchange_terminal": 14,
        },
        "disjointness": {
            "earlier_full_phase_and_suffix_intersection": [],
            "earlier_charged_prefix_context": "33",
            "new_maximum_trailing_centers": 1,
            "same_suffix_previously_charged_33_joins": sum(partial.values()),
            "r541_sample_intersection": [],
            "parallel_coarse_screen_excluded_contexts_e128": coarse,
            "parallel_coarse_screen_context_intersection": [],
            "prior_ledger_overlap": 0,
        },
        "conditional_ledger": {
            "before": before, "newly_excluded": removed, "after": after,
            "remaining_phase_cells": [[*key, n] for key, n in sorted(remaining.items())],
        },
        "source_sha256": {
            "local": PINS, "tie_124": TIE_PINS, "landed_phase": tie.LANDED_PINS,
            "landed_recurrence": landed.INPUTS["sources"]["landed_recurrence"]["sha256"],
            "landed_dfa": landed.INPUTS["sources"]["landed_dfa"]["sha256"],
        },
    }
    print(json.dumps(receipt, indent=2, sort_keys=True, allow_nan=False))


if __name__ == "__main__":
    main()
