#!/usr/bin/env python3
"""Reproduce the approved physical root-0 depth-101 tag-10 exclusion."""

import argparse
from fractions import Fraction
from hashlib import sha256
from itertools import product
import json
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
ROWS = "123"
ROOT, TAG = 0, 10
PREFIX, SUFFIX = 27, 74
DECIMAL_GRID = 10**105
GRID, SCAN_GRID = 2**448, 2**48


def require(condition, message):
    if not condition:
        raise ValueError(message)


def check_digest(data, expected, label):
    digest = sha256(data).hexdigest()
    require(digest == expected, f"{label} has unexpected SHA-256 {digest}")
    return digest


def read_ledger(path, digest):
    data = path.read_bytes()
    check_digest(data, digest, str(path))
    return json.loads(data)


def on_scan_grid(box):
    return box.lo * SCAN_GRID // GRID, -(-box.hi * SCAN_GRID // GRID)


def separation(lo, hi, target_lo, target_hi):
    return max(target_lo - hi, lo - target_hi)


def signed_survivors(gap, finite):
    signed = finite["signed"]
    e_over_d = gap["E_over_D"]["log_gain_e105"]
    require(gap["grid_denominator"] == finite["signed_grid"] == DECIMAL_GRID
            and gap["application_ratio_e105"] == finite["terminal_ratio_e105"]
            and list(map(Fraction, gap["closed_eta_bracket"]))
            == list(map(Fraction, finite["eta_bracket"])),
            "gap and finite strength or ratio bounds disagree")
    require(e_over_d[0] > 0 and signed["log_E_over_D_e105"] == e_over_d
            and all(signed[name] == gap["admitted_tails"][name] for name in ("D", "E")),
            "gap and finite D/E records disagree")
    frontier = {}
    mirror = str.maketrans("12", "21")
    for entry in gap["frontier"]:
        word, tag = entry["canonical"]
        require(tag == TAG and len(word) == SUFFIX and set(word) <= set(ROWS)
                and entry["mirror"] == [word.translate(mirror), 4] and word not in frontier,
                "invalid canonical/mirror frontier entry")
        frontier[word] = entry
    require(len(frontier) == 58 and frontier.keys() == signed["maps"].keys(),
            "gap and finite signed frontiers disagree")

    excluded, survivors = set(), []
    for word, entry in sorted(frontier.items()):
        evidence = signed["maps"][word]
        via_d = entry["upper_over_D_e105"] - e_over_d[0]
        direct = evidence["log_H_word_over_H_E_e105"][1]
        upper = Fraction(min(via_d, direct), DECIMAL_GRID)
        require(via_d == entry["upper_over_E_e105"]
                and Fraction(via_d, DECIMAL_GRID) == Fraction(evidence["upper_via_D"])
                and upper == Fraction(evidence["combined_upper"]),
                f"combined signed upper disagrees for {word}")
        # A zero upper permits score equality and excludes only strict excess.
        if upper <= 0:
            excluded.add(word)
        else:
            survivors.append(word)
    require(len(excluded) == len(survivors) == 29
            and excluded == set(signed["pruned_suffixes"]), "signed partition disagrees")
    return survivors


def finite_count(finite, dfa, follow, suffixes, residual):
    depth = str(PREFIX + SUFFIX)
    signed = finite["signed_ratio_depths"][depth]
    ratio_only = finite["ratio_only_depths"][depth]
    roots = {0: TAG, 2: 4}
    require(finite["root_to_physical_terminal_tag"] == {str(root): tag for root, tag in roots.items()}
            and int(depth) in finite["remaining_depths_through_120"]
            and signed["outcome"] == "overlap",
            "finite scope disagrees with the depth-101 residual")

    for root, physical_tag in roots.items():
        counts = [int(state == root) for state in range(len(dfa))]
        for _ in range(PREFIX):
            next_counts = [0] * len(dfa)
            for lanes, count in zip(dfa, counts, strict=True):
                for end in lanes:
                    next_counts[end] += count
            counts = next_counts

        def joined(words):
            return sum(count for start, count in enumerate(counts)
                       for word in words if follow(word, start) == TAG)

        tag_key = str(physical_tag)
        require(joined(residual) == signed["tags"][tag_key]["tagged_words"]
                and joined(suffixes) == ratio_only["tags"][tag_key]["tagged_words"],
                f"DFA join counts disagree with the finite replay at physical tag {physical_tag}")

    expected = signed["tags"][str(TAG)]["tagged_words"]
    total = ratio_only["tags"][str(TAG)]["tagged_words"]
    require(signed["tags"]["4"]["tagged_words"] == ratio_only["tags"]["4"]["tagged_words"] == 0
            and total - expected == signed["signed_excluded_words"],
            "finite two-orientation accounting disagrees")
    return expected


def scan_input(chart, c, e, target, dfa, residual, count):
    contexts = ["".join(rows) for length in range(4) for rows in product(ROWS, repeat=length)]
    context_index = {context: index for index, context in enumerate(contexts)}
    lines = []

    def emit(*values):
        lines.append(" ".join(map(str, values)))

    emit(*on_scan_grid(c), *on_scan_grid(e))
    emit(*on_scan_grid(target), count)
    for transitions in dfa:
        emit(*transitions)

    k, t, h_domain = chart.BROAD
    for context in contexts:
        h = h_domain if context else chart.ZERO
        for row in context:
            # The next h is independent of R and k. Reuse the full t domain at each row.
            _, image, *_ = chart.row_data(row, chart.ONE, (k, t, h), c, e)
            h = chart.intersect(image[2], h_domain)
        for row in ROWS:
            gain = chart.gain(row, h, c, e)
            emit(context_index[(context + row)[-3:]], *on_scan_grid(gain))

    for suffix in residual:
        mask = sum(1 << tag for tag in range(len(dfa)) if chart.follow(suffix, tag) == TAG)
        emit(suffix, mask)
        for context in contexts:
            ratios, _, _ = chart.matched_path(context + suffix, target, chart.BROAD, c, e, passes=7)
            emit(*on_scan_grid(ratios[len(context)]))
    return ("\n".join(lines) + "\n").encode("ascii")


def run_scan(source, scan_bytes, compiler):
    with TemporaryDirectory(prefix="depth101-", dir=Path.cwd()) as directory:
        executable = Path(directory) / "scan"
        env = dict(os.environ, TMPDIR=directory)
        flags = ["-std=c++20", "-Wall", "-Wextra", "-Werror", "-UNDEBUG"]
        subprocess.run([compiler, *flags, "-O3", source, "-o", executable], env=env, check=True)
        optimized = subprocess.check_output([executable], input=scan_bytes)
        subprocess.run([compiler, *flags, "-O2", "-fsanitize=undefined",
                        "-fno-sanitize-recover=all", source, "-o", executable], env=env, check=True)
        sanitized = subprocess.check_output([executable], input=scan_bytes)
        require(optimized == sanitized, "optimized and UBSan outputs differ")
    return optimized


def verify_terminal(output, chart, c, e, target, residual, expected):
    scan_target = on_scan_grid(target)
    candidates = {}
    counters, layers = {}, {}
    for line in output.decode("ascii").splitlines():
        key, *fields = line.split()
        if key == "candidate":
            word, low, high = fields
            require(len(word) == PREFIX + SUFFIX and set(word) <= set(ROWS)
                    and chart.follow(word, ROOT) == TAG and word[PREFIX:] in residual
                    and word not in candidates, f"invalid terminal candidate {word}")
            candidates[word] = int(low), int(high)
        elif key == "layer":
            depth, visited, retained = map(int, fields)
            layers[depth] = {"visited": visited, "retained": retained}
        else:
            counters[key] = int(fields[0])

    require(counters["charged"] == expected and counters["grid"] == SCAN_GRID
            and counters["inlet_hits"] == len(candidates) == 1047
            and counters["terminal_hits"] == 0, "unexpected scan totals")
    gaps, coarse_gaps = {}, []
    below = 0
    for word, coarse in candidates.items():
        ratio, state = chart.I.make(Fraction(3, 4)), (chart.ZERO,) * 3
        for row in word:
            gain, image, *_ = chart.row_data(row, ratio, state, c, e)
            ratio = ratio * gain
            state = tuple(chart.intersect(box, domain)
                          for box, domain in zip(image, chart.BROAD, strict=True))
        low, high = on_scan_grid(ratio)
        require(coarse[0] <= low <= high <= coarse[1],
                f"448-bit terminal ratio leaves scan box for {word}")
        gap = separation(ratio.lo, ratio.hi, target.lo, target.hi)
        coarse_gap = separation(*coarse, *scan_target)
        require(min(gap, coarse_gap) > 0, f"closed terminal overlap for {word}")
        gaps[word] = gap
        coarse_gaps.append(coarse_gap)
        below += ratio.hi < target.lo
    require(min(coarse_gaps) == counters["minimum_terminal_gap"], "minimum scan gap disagrees")
    closest = min(gaps, key=gaps.get)
    audit = {
        "high_precision_ratio_checks": len(candidates),
        "terminal_overlaps": 0,
        "minimum_ratio_separation": str(Fraction(gaps[closest], GRID)),
        "word_at_minimum_lower_separation": closest,
        "cpp_minimum_ratio_separation": str(Fraction(min(coarse_gaps), SCAN_GRID)),
    }
    return audit, below, layers, counters


def main():
    if not __debug__:
        raise RuntimeError("Evidence replay requires enabled assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("gap", type=Path, help="JSON report from #3794 tight_gap.py")
    parser.add_argument("finite", type=Path, help="JSON report from #3795 finite-100/replay.py")
    parser.add_argument("--cxx", default="g++")
    args = parser.parse_args()

    provenance = json.loads((HERE / "provenance.json").read_bytes())
    gap = read_ledger(args.gap, provenance["inputs"]["gap"]["sha256"])
    finite = read_ledger(args.finite, provenance["inputs"]["finite"]["sha256"])
    for name, digest in provenance["suppliers"].items():
        check_digest((HERE / name).read_bytes(), digest, name)

    sys.path.insert(0, str(HERE.parent))
    import signed_budget as chart

    chart.configure_grid(GRID)
    dfa = chart.native["TRANSITIONS"]
    residual = signed_survivors(gap, finite)
    count = finite_count(finite, dfa, chart.follow, finite["signed"]["maps"], residual)
    bounds = tuple(map(Fraction, gap["closed_eta_bracket"]))
    target_bounds = [Fraction(value, DECIMAL_GRID) for value in gap["application_ratio_e105"]]
    target = chart.I.make(*target_bounds)
    lower, upper = bounds
    c = chart.I.make(1 - upper, 1 - lower)
    e = chart.I.make(lower / (2 - lower), upper / (2 - upper))

    original = provenance["original_scan"]
    source = HERE / "scan.cpp"
    check_digest(source.read_bytes(), original["source"], source.name)
    scan_bytes = scan_input(chart, c, e, target, dfa, residual, count)
    input_hash = check_digest(scan_bytes, original["input"], "scan input")
    output = run_scan(source, scan_bytes, args.cxx)
    output_hash = check_digest(output, original["output"], "scan output")
    audit, below, layers, counters = verify_terminal(output, chart, c, e, target, residual, count)
    require(below == 402, "terminal miss directions disagree with the original scan")
    print(json.dumps({
        "depth": PREFIX + SUFFIX,
        "physical_root": ROOT,
        "physical_terminal_tag": TAG,
        "closed_strength_bracket": list(map(str, bounds)),
        "closed_target_J_e105": gap["application_ratio_e105"],
        "target_grid_denominator": DECIMAL_GRID,
        "strict_excess_threshold": "196/25",
        "residual_suffixes": residual,
        "prefix_layers": layers,
        "scan_counters": counters,
        "terminal_ratio_below_J": below,
        "terminal_ratio_above_J": audit["high_precision_ratio_checks"] - below,
        "terminal_audit": audit,
        "reproduced_sha256": {"scan_input": input_hash, "scan_output": output_hash},
        "ubsan_output_byte_identical": True,
    }, indent=2))


if __name__ == "__main__":
    main()
