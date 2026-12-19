"""Replay and compare the depth-124 weak-hit ceiling at the archived crossing."""

from argparse import ArgumentParser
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
from types import SimpleNamespace


HERE = Path(__file__).resolve().parent
PHASE = HERE.parent
TIE = PHASE / "tie-124"
RATIO = PHASE / "ratio-2322"
ORIGINAL = HERE / "original"
GRID = 2**56


def encode(data):
    return (json.dumps(data, indent=2, sort_keys=True, allow_nan=False) + "\n").encode()


def load(path):
    return SimpleNamespace(**run_path(str(path)))


def compare(actual, expected, name):
    if actual != expected:
        raise ValueError(f"Exact comparison failed for {name}")


def checked_replay(script, expected_path):
    output = subprocess.check_output([sys.executable, "-IBS", str(script)])
    compare(output, expected_path.read_bytes(), expected_path)
    return json.loads(output)


def outward(bounds):
    return [floor(bounds[0] * GRID), ceil(bounds[1] * GRID)]


def check_early_cuts(landed, tie, arith, phase, audit, phase29, window):
    cuts, cells, _ = landed.depth_124_screen()
    # The landed receipt used its own narrower comparison window for 376 joins.
    # Reuse the exact routine with the enclosing tie window, without editing its source.
    direct = landed.test_single_side_run
    scope = direct.__globals__
    landed_window = scope["WINDOW"]
    try:
        scope["WINDOW"] = window
        one_run = direct(cuts, cells)
    finally:
        scope["WINDOW"] = landed_window
    compare(encode(one_run), encode(phase["uninterrupted_identical_side_run_test"]),
            "all #3807 one-run cuts with the enclosing window")

    ledger, bell = audit["ledger"], audit["bell"]
    suffix = ledger["physical_suffix"]
    eta = (landed.ETA_LO, landed.ETA_HI)
    cut = cuts[suffix.translate(landed.MIRROR)]
    assert list(cut) == [Q(n, 10**35) for n in bell["row50_cut_e35"]]
    guide = bell["guide_word"]
    ending = guide[300:]
    assert guide == "31" * 150 + ending and len(guide) == 424 and guide.count("3") == 192
    assert landed.follow("31") == 0 and landed.follow(ending) == 4
    error = arith.weighted(guide)
    assert error < Q("5e-116")
    assert phase29["Bell"]["same_terminal_ratio_window"] == bell["J"]
    inlets = tuple(map(Q, bell["guide_inlet_bracket"]))

    def matched(limits):
        box = arith.Enclosure(eta, limits, cut)
        left, right = (arith.trace(guide, arith.Interval(r), box.c, box.e)[-1][0] for r in inlets)
        assert left.hi < box.window.lo <= box.window.hi < right.lo
        guide_path = arith.trace(guide, arith.Interval(*inlets), box.c, box.e)
        bound = tie.matched_bound(arith, suffix, "", box, guide, guide_path, error)
        bound["guide_bracketing_gaps_lower_e100"] = [
            (box.window.lo - left.hi) * tie.SCORE_GRID // arith.GRID,
            (right.lo - box.window.hi) * tie.SCORE_GRID // arith.GRID,
        ]
        assert bound["contrast_e100"][1] < 0
        return bound

    exact = matched(landed_window)
    guide_margins = exact.pop("guide_bracketing_gaps_lower_e100")
    archived_margins = bell["independent_uniform"]["guide_bracketing_gaps_lower_e100"]
    assert all(0 < computed <= archived for computed, archived in zip(guide_margins, archived_margins, strict=True))
    compare(encode(exact), encode({
        "shared_rows": bell["shared_rows"],
        "backward_divisor_lower_e12": bell["independent_uniform"]["backward_denominator_lower_e12"],
        "contrast_e100": bell["independent_uniform"]["contrast_e100"],
    }), "R546 uniform Bell interval and divisor")
    widened = matched(window)
    assert widened["shared_rows"] == 70

    previous = tuple(ledger["prior_29_29_key"])
    expected = {previous: phase29["tag_counts_at_row_50"]}
    expected.update({tuple(row["key"]): row["cut_tag_counts"] for row in ledger["new_classes"]})
    assert tuple(phase29["ledger"]["class_key"]) == previous
    assert previous[0] == suffix and phase29["ledger"]["before"] == ledger["after_3807"]
    assert phase29["ledger"]["after"] == ledger["after_29_29"]
    assert all(key[0] == suffix for key in expected)
    centers = 42 - suffix.count("3")
    counts = tie.prefix_counts(landed.NATIVE_DFA.TRANSITIONS, centers, [key[1:] for key in expected])
    for (_, z, u), tags in expected.items():
        actual = Counter()
        for (tag, _), count in counts[z, u].items():
            assert landed.follow(suffix, tag) == 4
            actual[str(tag)] += count
        assert actual == tags
        assert sum(actual.values()) == landed.class_sizes(50, centers)[z, u]

    return widened


def tail_inputs(landed, tie, prior, audit, seed, window):
    residual = prior["independent_census"]["residual_phase_counts"]
    remaining = {(s, z, u): n for s, z, u, n in residual}
    seed_suffix = seed["physical_suffix"]
    for row in seed["census"]:
        assert remaining.pop((seed_suffix, row["z"], row["u"])) == row["residual"]
    assert sum(remaining.values()) == seed["conditional_ledger"]["after"]
    assert [[*key, n] for key, n in sorted(remaining.items())] == seed["conditional_ledger"]["remaining_phase_cells"]
    suffix, = {s for s, _, _ in remaining}
    assert suffix.startswith("1322") and seed_suffix.startswith("2322")
    assert suffix[1:] == seed_suffix[1:]
    depth, cut_row, centers, prefix_centers = (
        seed[name] for name in ("depth", "cut_row", "center_count", "prefix_centers")
    )
    assert (depth, cut_row, centers, prefix_centers) == (124, 50, 42, 17)
    assert len(suffix) == depth - cut_row and suffix.count("3") == centers - prefix_centers

    ledger = audit["ledger"]
    earlier = {tuple(row["key"]) for row in ledger["landed_one_run_keys"] + ledger["new_classes"]}
    earlier.update((tuple(ledger["landed_four_run_key"]), tuple(ledger["prior_29_29_key"])))
    whole = {(s, z, u) for s, row in prior["physical_suffix_results"].items()
             if row["whole_suffix_bound"]["contrast_e100"][1] < 0 for z, u, _ in row["phase_cells"]}
    samples = {tie.key_for_word(landed, row["word"]) for row in ledger["r541_sample_keys"]}
    partial, = [s for s, row in prior["physical_suffix_results"].items() if "prefix_ends_33" in row]
    assert partial == seed_suffix
    assert (len(earlier), len(whole), len(samples)) == (29, 32, 8)
    assert remaining.keys().isdisjoint(earlier | whole | samples)

    phases = sorted(((z, u) for _, z, u in remaining), reverse=True)
    edges = landed.NATIVE_DFA.TRANSITIONS
    counts = tie.prefix_counts(edges, prefix_centers, phases)
    phase_counts = []
    for z, u in phases:
        by_tag_context = [[tag, trailing, n] for (tag, trailing), n in sorted(counts[z, u].items())]
        assert remaining[suffix, z, u] == sum(counts[z, u].values())
        assert remaining[suffix, z, u] == landed.class_sizes(cut_row, prefix_centers)[z, u]
        phase_counts.append({"z": z, "u": u, "by_tag_context": by_tag_context})

    exchange = suffix.translate(landed.MIRROR)
    c = (landed.C_LO, landed.C_HI)
    e = (landed.E_LO, landed.E_HI)
    window_box = outward(window)
    assert window_box == seed["native_terminal_window"]
    fields = [*outward(c), *outward(e), *window_box, suffix, exchange,
              *(end for row in edges for end in row), len(phases),
              *(value for phase in phases for value in phase)]
    stdin = (" ".join(map(str, fields)) + "\n").encode("ascii")
    return stdin, {
        "depth": depth, "cut_row": cut_row, "centers": centers, "prefix_centers": prefix_centers,
        "strength_bracket": seed["closed_strength_bracket"], "ratio_window": seed["ratio_window"],
        "native_grid": GRID, "native_window": window_box, "phase_counts": phase_counts,
        "suffix": suffix, "exchange": exchange, "retention": list(map(str, c)),
        "ceiling": sum(remaining.values()), "seed_removed": seed["conditional_ledger"]["newly_excluded"],
        "seed_suffix": seed_suffix, "earlier_phase_keys": len(earlier),
        "earlier_whole_suffix_keys": len(whole), "earlier_sample_keys": len(samples),
        "earlier_partial_suffix": partial,
    }


def run_tail(capture, stdin, pins):
    capture.mkdir()
    includes = capture / "inputs"
    includes.mkdir()
    source = (RATIO / "census.cpp").read_bytes()
    chart, boundary = source.split(b"struct Boundary {", 1)
    marker = b"    void enumerate() {"
    enumeration = marker + boundary.split(marker, 1)[1].split(b"\n};\n\nint main()", 1)[0] + b"\n"
    for name, data in (("chart.inc", chart), ("enumerate.inc", enumeration)):
        compare(sha256(data).hexdigest(), pins[f"inputs/{name}"], name)
        (includes / name).write_bytes(data)
    tail = (HERE / "tail.cpp").read_bytes()
    compare(sha256(tail).hexdigest(), pins["tail.cpp"], "R553 native checker")
    (capture / "tail.cpp").write_bytes(tail)

    with (capture / "compiler.stdout").open("wb") as stdout, (capture / "compiler.stderr").open("wb") as stderr:
        compiler = subprocess.run(
            ["c++", "-std=c++17", "-O3", "-Wall", "-Wextra", "-Werror", "-fsanitize=undefined",
             "-fno-sanitize-recover=undefined", "tail.cpp", "-o", "tail"],
            cwd=capture, env={**os.environ, "LC_ALL": "C", "TMPDIR": str(capture)},
            stdout=stdout, stderr=stderr,
        )
    (capture / "compiler.exit").write_text(f"{compiler.returncode}\n", encoding="ascii")
    compiler.check_returncode()
    (capture / "tail.stdin").write_bytes(stdin)
    with (capture / "tail.stdout").open("wb") as stdout, (capture / "tail.stderr").open("wb") as stderr:
        run = subprocess.run([str(capture / "tail")], input=stdin, stdout=stdout, stderr=stderr)
    (capture / "tail.exit").write_text(f"{run.returncode}\n", encoding="ascii")
    for name in ("tail.stdout", "tail.stderr", "tail.exit"):
        compare((capture / name).read_bytes(), (ORIGINAL / name).read_bytes(), name)
    run.check_returncode()


def main():
    if not __debug__:
        raise RuntimeError("Replay requires Python assertions.")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("capture", type=Path, help="fresh directory for the native input and output")
    capture = parser.parse_args().capture.resolve()
    if capture.exists():
        parser.error("capture directory already exists")

    tie = load(TIE / "replay.py")
    for name, digest in tie.LANDED_PINS.items():
        tie.read_pinned(PHASE / name, digest)
    landed = load(PHASE / "replay.py")
    phase = checked_replay(PHASE / "replay.py", ORIGINAL / "3807-receipt.json")
    # The 2322 entry point reruns the tie stage and compares it byte for byte.
    seed = checked_replay(RATIO / "replay.py", RATIO / "receipt.json")
    prior = json.loads((TIE / "receipt.json").read_bytes())
    audit = json.loads(tie.read_pinned(TIE / "r546-phase-audit.json", tie.R546_SHA))
    phase29 = json.loads((ORIGINAL / "r544-phase29-receipt.json").read_bytes())
    endpoint = json.loads(tie.read_pinned(TIE / "endpoint-window.json", tie.ENDPOINT_SHA))
    window = tuple(Q(n, endpoint["dyadic_denominator"]) for n in endpoint["terminal_window_numerators"])
    assert seed["ratio_window"] == {
        "denominator": endpoint["dyadic_denominator"], "numerators": endpoint["terminal_window_numerators"],
    }
    widened = check_early_cuts(landed, tie, load(TIE / "matched.py"), phase, audit, phase29, window)
    stdin, args = tail_inputs(landed, tie, prior, audit, seed, window)

    expected = json.loads((ORIGINAL / "certificate.json").read_bytes())
    pins = expected.pop("files_sha256")
    del expected["disjointness"]["seed"]  # Historical path stored as receipt metadata.
    saved_stdin = (ORIGINAL / "tail.stdin").read_bytes()
    compare(sha256(saved_stdin).hexdigest(), pins["inputs/tail.stdin"], "R553 archived stdin")
    compare(sha256((ORIGINAL / "tail.stdout").read_bytes()).hexdigest(), pins["run/tail.stdout"],
            "R553 archived stdout")
    compare(stdin, saved_stdin, "reconstructed R553 stdin")
    run_tail(capture, stdin, pins)
    result = load(HERE / "verify.py").examine(args, capture, landed, tie)
    compare(encode(result), encode(expected), "every numerical and census field in the R553 certificate")
    assert result["conditional_ceiling_after"] == 0

    ceilings = [
        phase["depth_124"]["after_class_cut"], phase["depth_124"]["after_disjoint_run_cuts_upper"],
        audit["ledger"]["after_29_29"], audit["ledger"]["conditional_ceiling"],
        prior["independent_census"]["conditional_ceiling"], seed["conditional_ledger"]["after"],
        result["conditional_ceiling_after"],
    ]
    assert ceilings == [317140712, 38377936, 34773256, 34114754, 4278784, 3258624, 0]
    sys.stdout.buffer.write(encode({
        "conditional_ceilings": ceilings,
        "early_physical_1111_bound_on_outward_window": widened,
        "certified_stdin_sha256": sha256(stdin).hexdigest(),
        "reproduced_tail_stdout_sha256": pins["run/tail.stdout"],
        "terminal": result,
    }))


if __name__ == "__main__":
    main()
