#!/usr/bin/env python3
"""Replay the depth-110 candidate ceiling against pinned input reports."""
import argparse
from collections import defaultdict
from fractions import Fraction
from hashlib import sha256
from itertools import product
from math import comb
import json
from pathlib import Path
import runpy

ROWS = "123"
CONTEXT_WIDTH = 5
LOG_GRID = 10**24
GRID = 10**105
LEDGER_INPUT_PINS = {
    "previous/report.json": "3c9454e23d3726c6478f3d8587437b55f682df725026ba244863bfddbd5a0a65",
    "screen-input.json": "6c467b1419473df16b5f6f5277474110d7136d83984c4b9504380783b87a520b",
    "suppliers/ch39-folded-pell-signed-endpoint/native_census.py":
        "c420204800002d9f220ce73ee2891b7df5acb06a77a7d0908694266bb7d65680",
    "suppliers/ch39-folded-pell-signed-endpoint/signed_budget.py":
        "1d95208e0cdf1b2bc7c0696d2f7b6f4a114b0604b554953e64adf18ca6104521",
    "suppliers/ch39-folded-pell-global-tail/interval_guide.py":
        "1540bf02e492ff2891c5358b995bc21b76b5722bb746de943263193a74cb7c5d",
    "suppliers/ch39-folded-pell-native-language.py":
        "f74f6971d261039df55f2c9f084964942fa3ee4aa513306ef15f9c60631d3f08",
}
SOURCE_PINS = {
    name.removeprefix("suppliers/"): digest
    for name, digest in LEDGER_INPUT_PINS.items()
    if name.startswith("suppliers/")
}
LANDED_REPORT_PINS = {
    "inputs/tight-gap-3794.json": "839827be782fb9acca00b8fcda316b52470c9fee778b5cf10eccbbb721eba23c",
    "inputs/finite-100-3795.json": "c5ae40b10c05ba2fe653cc29234240148939feee8c7eca0f6c9b8e591d847d09",
}


def read_pinned(path, digest):
    data = path.read_bytes()
    if sha256(data).hexdigest() != digest:
        raise ValueError(f"SHA-256 mismatch for {path}")
    return data


def log_box(box, math):
    """Outward natural-log enclosure via 12 terms of the atanh series."""
    I = math["I"]
    ceil_div = math["numbers"]["ceil_div"]
    assert 0 < box.lo <= box.hi
    x = (box - 1) / (box + 1)
    point = max(abs(x.lo), abs(x.hi))
    assert point * 2 <= GRID
    x2 = x.sq()
    term = x
    total = x
    for index in range(1, 12):
        term = term * x2
        total += term / (2 * index + 1)
    # The absolute omitted sum after multiplying by two is at most
    # 2 |x|^25 / (25 (1 - |x|^2)).
    pad = ceil_div(2 * point**25, 25 * GRID**22 * (GRID**2 - point**2))
    bound = 2 * total + I(-pad, pad)
    return bound.lo * LOG_GRID // GRID, ceil_div(bound.hi * LOG_GRID, GRID)


def models():
    replay_root = Path(__file__).resolve().parents[2]
    for name, digest in SOURCE_PINS.items():
        read_pinned(replay_root / name, digest)
    prefix = replay_root / "ch39-folded-pell-signed-endpoint"
    census = runpy.run_path(str(prefix / "native_census.py"))
    math = runpy.run_path(str(prefix / "signed_budget.py"))
    math["configure_grid"](GRID)
    # run_path's returned dictionary snapshots globals before grid configuration.
    math = math["configure_grid"].__globals__
    return census, math


def fixed_base(centers, length, low, high, I):
    """Enclose the exact range of (3/4)c^(k-s)((1+c)/2)^s."""
    sides = length - centers
    exponent = centers - sides
    endpoints = [low, high]
    if centers:
        stationary = Fraction(-exponent, centers)
        if low < stationary < high:
            endpoints.append(stationary)
    values = [Fraction(3, 4) * c**exponent * ((1 + c) / 2)**sides for c in endpoints]
    return I.make(min(values), max(values))


def context_table(width, math, c, e, prefix_length, mirror):
    I, broad = math["I"], math["BROAD"]
    histories = ["".join(chars) for n in range(width + 1) for chars in product(ROWS, repeat=n)]
    index = {history: number for number, history in enumerate(histories)}
    assert 0 < c.lo <= c.hi < GRID
    for row in ROWS:
        gain = math["gain"](row, broad[2], c, e)
        assert 0 < gain.lo and gain.hi * 5 <= 6 * GRID
    ratio = I.make(0, Fraction(3, 4) * Fraction(6, 5)**prefix_length)
    edges = []
    for history in histories:
        state = broad if history else (I.make(0),) * 3
        for row in history:
            _, image, *_ = math["row_data"](row, ratio, state, c, e)
            state = tuple(math["intersect"](a, b) for a, b in zip(image, broad, strict=True))
        moves = []
        for row in ROWS:
            if row == "3":
                lo, hi, balance = 0, 0, 0
            else:
                sign = 1 if row == "1" else -1
                lo, hi = log_box(1 + sign * e * state[2], math)
                previous = history[-1:]
                balance = 0 if previous in ("", "3") else (1 if row == previous else -1)
            moves.append((index[(history + row)[-width:]], int(row == "3"), balance,
                          lo, hi))
        edges.append(moves)
    # The gain of a row and its reflected context must be identical.
    for history, moves in zip(histories, edges, strict=True):
        for row, (new, *increments) in zip(ROWS, moves, strict=True):
            mirrored_edge = edges[index[history.translate(mirror)]][ROWS.index(row.translate(mirror))]
            assert histories[mirrored_edge[0]] == histories[new].translate(mirror)
            assert mirrored_edge[1:] == tuple(increments)
    return histories, edges


def prefix_groups(root, length, edges, transitions, retain_centers):
    # Key = (DFA state, trailing rows, center count, side balance).
    groups = {(root, 0, 0, 0): (1, 0, 0)}
    sizes = [1]
    for step in range(1, length + 1):
        next_groups = {}
        admissible_centers = {centers for centers in range(step + 1)
                              if any(centers <= k <= centers + length - step for k in retain_centers)}
        for (state, history, centers, balance), (count, lo, hi) in groups.items():
            for end, (new, center, increment, lower, upper) in zip(
                    transitions[state], edges[history], strict=True):
                next_centers = centers + center
                if next_centers not in admissible_centers:
                    continue
                key = end, new, next_centers, balance + increment
                low, high = lo + lower, hi + upper
                old = next_groups.get(key)
                if old is not None:
                    old_count, old_lo, old_hi = old
                    next_groups[key] = count + old_count, min(low, old_lo), max(high, old_hi)
                else:
                    next_groups[key] = count, low, high
        groups = next_groups
        sizes.append(len(groups))
        if step <= 7:
            direct = {}
            for chars in product(range(3), repeat=step):
                state, history, centers, balance, lo, hi = root, 0, 0, 0, 0, 0
                for char in chars:
                    state = transitions[state][char]
                    history, center, increment, lower, upper = edges[history][char]
                    centers += center
                    balance += increment
                    lo += lower
                    hi += upper
                if not any(centers <= keep <= centers + length - step for keep in retain_centers):
                    continue
                explicit_balance = sum((1 if a == b else -1) for a, b in zip(chars, chars[1:])
                                       if 2 not in (a, b))
                assert balance == explicit_balance and centers == chars.count(2)
                key = state, history, centers, balance
                count, old_lo, old_hi = direct.get(key, (0, lo, hi))
                direct[key] = count + 1, min(lo, old_lo), max(hi, old_hi)
            assert direct == groups
    return groups, sizes


def compute(inputs):
    report_name, science_name = "previous/report.json", "screen-input.json"
    report, science = (
        json.loads(read_pinned(inputs / name, LEDGER_INPUT_PINS[name]))
        for name in (report_name, science_name)
    )
    gap, finite = (
        json.loads(read_pinned(inputs / name, digest))
        for name, digest in LANDED_REPORT_PINS.items()
    )
    census, math = models()
    scope = science["scope"]
    assert scope == report["scope"]
    assert scope["closed_eta_bracket"] == gap["closed_eta_bracket"] == finite["eta_bracket"]
    assert scope["terminal_ratio_e105"] == gap["application_ratio_e105"] == finite["terminal_ratio_e105"]
    assert scope["physical_root"] == 0 and scope["depth"] == 110
    model = science["model"]
    assert model["row_alphabet"] == ROWS == census["ROWS"]
    assert model["prefix_ratio_seed"] == "3/4" and model["transverse_seed"] == ["0"] * 3
    assert model["signed_grid_denominator"] == GRID
    I = math["I"]
    eta_low, eta_high = map(Fraction, scope["closed_eta_bracket"])
    c = I.make(1 - eta_high, 1 - eta_low)
    e = (1 - c) / (1 + c)
    assert 0 < e.lo <= e.hi < GRID
    prior = report["pre_scanner"]["records"]
    depth = scope["depth"]
    suffix_length = scope["refinement_max_suffix_length"]
    length = depth - suffix_length
    mirror = census["SWAP"]
    preimages = census["preimages"]
    assert len(prior) == len({entry["suffix"] for entry in prior}) == 260
    assert {entry["suffix"] for entry in prior} == {
        row["suffix"] for row in report["refinement"]["records"] if row["action"] == "survive"
    }
    assert all(len(entry["suffix"]) == suffix_length for entry in prior)
    keep = {int(centers) for entry in prior for record in entry["groups_by_physical_tag"].values()
            for centers, count in record["overlap_by_centers"].items() if count}
    histories, edges = context_table(CONTEXT_WIDTH, math, c, e, length, mirror)
    groups, sizes = prefix_groups(scope["physical_root"], length, edges, census["TRANSITIONS"], keep)
    for centers in keep:
        assert sum(count for (_, _, k, _), (count, _, _) in groups.items() if k == centers
                   ) == comb(length, centers) * 2**(length - centers)

    bases = {k: fixed_base(k, length, 1 - eta_high, 1 - eta_low, I) for k in keep}
    edge_bounds = {}
    for moves in edges:
        for row, (_, _, balance, lo, hi) in zip(ROWS, moves, strict=True):
            if row == "3":
                continue
            low, high = edge_bounds.get(balance, (lo, hi))
            edge_bounds[balance] = min(low, lo), max(high, hi)
    assert edge_bounds[-1][1] < 0 < edge_bounds[1][0]
    by_end_and_centers = defaultdict(list)
    for (state, index, centers, balance), value in sorted(groups.items()):
        by_end_and_centers[state, centers].append((state, histories[index], balance, *value))

    ledger = []
    total_strata = 0
    witness = None
    for entry in prior:
        word = entry["suffix"]
        tag_groups = entry["groups_by_physical_tag"]
        for tag in (4, 10):
            physical = word.translate(mirror) if tag == 4 else word
            allowed = sorted(preimages(physical, tag))
            old_counts = tag_groups[str(tag)]
            assert old_counts["overlap"] == sum(old_counts["overlap_by_centers"].values())
            if not allowed:
                assert old_counts["overlap"] == 0
            for centers in sorted(keep):
                old = old_counts["overlap_by_centers"].get(str(centers), 0)
                # Audit the raw count also in every zero-cap stratum.
                entries = [cell for end in allowed for cell in by_end_and_centers[end, centers]]
                raw = sum(cell[3] for cell in entries)
                assert raw == old_counts["all_by_centers"].get(str(centers), 0)
                total_strata += 1
                if not old:
                    continue
                cuts, stats = {}, defaultdict(lambda: [0, 0, 0, 0])
                for state, history, balance, count, lo, hi in entries:
                    context = history[-3:]
                    canonical = context.translate(mirror) if tag == 4 else context
                    if canonical not in cuts:
                        cut = entry["conditioned_cuts_e105"].get(canonical, entry["broad_cut_e105"])
                        cuts[canonical] = log_box(I(*cut) / bases[centers], math)
                    lower, upper = cuts[canonical]
                    stats[balance][0] += count
                    stats[balance][2] += 1
                    if lo <= upper and lower <= hi:
                        stats[balance][1] += count
                        stats[balance][3] += 1
                    elif witness is None or count > witness["words"]:
                        witness = {
                            "canonical_suffix": word, "physical_tag": tag,
                            "prefix_centers": centers, "prefix_state": state,
                            "physical_trailing_rows": history, "balance": balance,
                            "words": count, "prefix_log_interval": [lo, hi],
                            "necessary_log_interval": [lower, upper],
                        }
                new = sum(row[1] for row in stats.values())
                ceiling = min(old, new)
                ledger.append({"canonical_suffix": word, "tag": tag, "prefix_centers": centers,
                               "raw": raw, "archived_ceiling": old, "balance_ceiling": new,
                               "combined_ceiling": ceiling,
                               "by_balance": [[b, *stats[b]] for b in sorted(stats)]})
    counts = {}
    for tag in (4, 10):
        counts[tag] = {key: sum(row[key] for row in ledger if row["tag"] == tag)
                       for key in ("archived_ceiling", "balance_ceiling", "combined_ceiling")}
        assert counts[tag]["archived_ceiling"] == report["pre_scanner"][
            "joins_upper_by_physical_tag"][str(tag)]
        counts[tag]["guaranteed_reduction"] = (counts[tag]["archived_ceiling"]
                                               - counts[tag]["combined_ceiling"])
    assert counts[4]["archived_ceiling"] == 584_825_971_711_795_072
    assert counts[10]["archived_ceiling"] == 0 and witness is not None
    assert counts[4]["combined_ceiling"] == 20_480_887_556_244_938
    return {"scope": scope, "inherited_conditions": science["inherited_conditions"],
            "input_sha256": LEDGER_INPUT_PINS, "context_width": CONTEXT_WIDTH,
            "log_grid": LOG_GRID, "prefix_group_counts_by_length": sizes,
            "side_log_edge_bounds": edge_bounds, "center_counts_charged": sorted(keep),
            "fixed_base_e105_by_prefix_centers": {k: [box.lo, box.hi] for k, box in bases.items()},
            "strata_audited": total_strata, "strata_with_positive_archived_charge": len(ledger),
            "by_balance_columns": ["balance", "raw_words", "charged_words",
                                   "raw_groups", "charged_groups"],
            "counts_by_physical_tag": counts, "excluded_group_witness": witness, "strata": ledger}


def main():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("inputs", type=Path, help="directory containing the four pinned report inputs")
    parser.add_argument("--expect", type=Path)
    args = parser.parse_args()
    report = compute(args.inputs)
    encoded = json.dumps(report, sort_keys=True, separators=(",", ":"), allow_nan=False) + "\n"
    if args.expect is None:
        print(encoded, end="")
    else:
        assert encoded.encode() == args.expect.read_bytes(), "Exact report mismatch"
        print(json.dumps(report["counts_by_physical_tag"], sort_keys=True))


if __name__ == "__main__":
    main()
