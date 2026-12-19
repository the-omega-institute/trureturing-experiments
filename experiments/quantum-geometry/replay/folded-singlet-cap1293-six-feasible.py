"""Replay the exact R159 ordered six-record continuous feasibility witness."""

import argparse
from collections import Counter
from fractions import Fraction
from functools import cache
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import subprocess
import sys

LAB_REPLAY = Path("experiments/quantum-geometry/replay/folded-singlet-cap1293-six-record.py")
LAB_SCRIPT_SHA256 = "e5733bd6247cad9b639989bdaef41f1bd4643cf07b342ff325e47842dea565c7"
ADDITION_SHA256 = "4d7cf0662a6e56815ac7c69b98eb7855bdd6a2e3078c73a92c40b7f5dcbd80ea"
R159_WITNESS_SHA256 = "9e16d3c95a9b25d0f58effba6c339125327d90182f7ad754232eeb66ee1238a0"


def checked_bytes(data, digest, description):
    if sha256(data).hexdigest() != digest:
        raise ValueError(f"{description} hash mismatch")
    return data


def verify(lab, base, prior_replay, addition):
    cap, leaf, parent, q = (lab[key] for key in ("CAP", "LEAF", "PARENT", "Q"))
    horizons = range(leaf, parent + 1)
    prefixes = lab["PREFIXES"]
    weights = lab["grid_weights"]()
    extra_grid = addition["grid_additions"]
    assert set(extra_grid) == set(base["grid_cells"]) == set(map(str, horizons))
    envelopes = {}
    for h in horizons:
        original = dict(base["grid_cells"][str(h)])
        pairs = extra_grid[str(h)]
        extra = dict(pairs)
        assert len(extra) == len(pairs) and not original.keys() & extra.keys()
        assert all(type(j) is type(c) is int and 0 <= j < len(weights) and 0 <= c <= lab["U"]
                   for j, c in pairs)
        cells = original | extra
        envelopes[h] = lab["Envelope"]([(weights[j], c) for j, c in sorted(cells.items())])

    rows = lab["physical_rows"]()
    null, signal = rows
    ratios = tuple(n / s for n, s in zip(null, signal, strict=True))
    masses = lab["tilted_masses"](rows)[-1]

    @cache
    def nested(terminal, h, slope):
        ordinary = envelopes[h].support(slope)
        if h == terminal:
            return ordinary
        pasted = sum(s * nested(terminal, h - 1, slope * ratio)
                     for s, ratio in zip(signal, ratios, strict=True))
        return max(ordinary, pasted)

    cuts = [("inherited", Fraction(v), Fraction(c)) for v, c in base["inherited_cuts"]]
    for slope, old in zip(lab["SLOPES"], prior_replay["cuts"], strict=True):
        assert slope == Fraction(old["slope"])
        depth4, depth5, depth6 = (nested(h, parent, slope) for h in (1287, 1286, leaf))
        flat = sum(mass * envelopes[leaf].support(slope * ratio)
                   for ratio, mass in masses.items())
        interpolated = Fraction(old["floors"]["interpolated6"], q)
        for label, bound in (("nested5", depth5), ("nested6", depth6), ("flat6", flat)):
            assert q * bound // 1 == old["floors"][label]
        assert interpolated <= flat <= depth6 and depth4 < depth5 < depth6
        cuts.extend((family, slope, value) for family, value in (
            ("R153_nested4", depth4), ("R155_nested5", depth5), ("R157_nested6", depth6),
            ("R157_flat6", flat), ("R157_interpolated6", interpolated),
        ))

    witness = addition["witness"]
    canonical = json.dumps(witness, sort_keys=True, separators=(",", ":"), allow_nan=False) + "\n"
    checked_bytes(canonical.encode(), R159_WITNESS_SHA256, "original R159 witness")
    sizes, misses = witness["size_numerators"], witness["miss_numerators"]
    assert witness["denominator"] == q and witness["leaf_likelihood_ratio_groups"] == len(masses) == 210
    assert sizes == base["witness"]["size_numerators"]
    assert len(misses) == 9 and all(len(branch) == 9 for branch in misses)
    layers = {int(h): nodes for h, nodes in witness["layers_by_horizon"].items()}
    assert sorted(layers) == list(horizons)
    dispatch = witness["parent_dispatch_row_major"]
    assert len(dispatch) == len(prefixes) == 81

    stored, expanded, grid_slacks, pasting_slacks = {}, {}, {}, {}
    usage = Counter(dispatch)
    for h in reversed(horizons):
        nodes = layers[h]
        assert set(usage) == set(range(len(nodes))) and all(type(i) is int for i in usage)
        assert len(nodes) == len({(a, b, tuple(children)) for a, b, children in nodes})
        stored[h] = len(nodes)
        expanded[h] = sum(usage.values())
        assert expanded[h] == 81 * 9**(parent - h)
        next_usage = Counter()
        grid_minimum = Fraction(1)
        pasting_minimum = [Fraction(1), Fraction(1)]
        for i, (a, b, children) in enumerate(nodes):
            assert type(a) is type(b) is int and 0 <= a <= q and 0 <= b <= q
            grid_minimum = min(grid_minimum, Fraction(b, q) - envelopes[h].ordinate(Fraction(a, q)))
            if h == leaf:
                assert children == []
                continue
            child_layer = layers[h - 1]
            assert len(children) == 9
            assert all(type(j) is int and 0 <= j < len(child_layer) for j in children)
            for coordinate, row in enumerate(rows):
                weighted = sum(p * child_layer[j][coordinate]
                               for p, j in zip(row, children, strict=True))
                slack = ((a, b)[coordinate] - weighted) / q
                assert slack >= 0
                pasting_minimum[coordinate] = min(pasting_minimum[coordinate], slack)
            for j in children:
                next_usage[j] += usage[i]
        assert grid_minimum >= 0
        grid_slacks[h] = str(grid_minimum)
        if h > leaf:
            pasting_slacks[h] = list(map(str, pasting_minimum))
        usage = next_usage
    assert not usage

    prior_misses = base["witness"]["miss_numerators"]
    edited = []
    local_minima, root_minima = [Fraction(1)] * len(cuts), [Fraction(1)] * len(cuts)
    for (i, j), k, (al, ah, bl, bh) in zip(prefixes, dispatch, base["incumbent_bounds"], strict=True):
        a, b, _ = layers[parent][k]
        size, miss, before = sizes[i][j], misses[i][j], prior_misses[i][j]
        assert 0 <= a <= size == ah <= q and 0 <= b <= miss <= q
        if before < bl:
            assert (a, b) == (size, miss) and before < b < bl
            edited.append([i, j])
        else:
            assert (a, b, miss, before) == (al, bl, bh, bh)
        for cut_index, (_, slope, rhs) in enumerate(cuts):
            local = (slope * a + b) / q - rhs
            root = (slope * size + miss) / q - rhs
            assert 0 <= local <= root
            local_minima[cut_index] = min(local_minima[cut_index], local)
            root_minima[cut_index] = min(root_minima[cut_index], root)
    assert len(edited) == 12 and sorted(edited) == sorted(
        p for old in prior_replay["cuts"] for p in old["excluded"]
    )

    banks, denominator = base["banks"], base["bank_denominator"]
    assert tuple(map(len, banks)) == (6, 6)
    risks = [lab["root_risk"](matrix, bank, denominator)
             for matrix, bank in zip((sizes, misses), banks, strict=True)]
    target = lab["TARGET"]
    assert max(risks) < target

    return dict(
        outcome="EXACT_FEASIBLE_CONTINUOUS_DEPTH_SIX_OUTER_RELAXATION",
        deterministic_cap1293="open",
        paid_cap=cap,
        denominator=q,
        ordered_parents=len(dispatch),
        ordered_leaves_per_parent=9**(parent - leaf),
        leaf_groups=len(masses),
        stored_nodes_by_horizon=stored,
        expanded_nodes_by_horizon=expanded,
        minimum_grid_slacks=grid_slacks,
        minimum_pasting_slacks=pasting_slacks,
        edited_prefixes=edited,
        unchanged_parent_count=len(prefixes) - len(edited),
        pre_active_no_call_charge=str(lab["CHARGE"]),
        charged_risks=list(map(str, risks)),
        charged_slacks=[str(target - risk) for risk in risks],
        cut_checks=[dict(family=family, slope=str(slope), rhs_floor_numerator=q * rhs // 1,
                         local_min_slack_floor_numerator=q * local // 1,
                         root_min_slack_floor_numerator=q * root // 1)
                    for (family, slope, rhs), local, root in zip(cuts, local_minima, root_minima, strict=True)],
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--lab-root", type=Path, default=Path(__file__).resolve().parents[3])
    args = parser.parse_args()
    if sys.flags.optimize:
        parser.error("run Python with assertions enabled")
    supplier = (args.lab_root / LAB_REPLAY).resolve()
    try:
        checked_bytes(supplier.read_bytes(), LAB_SCRIPT_SHA256, "corrected Lab #3232 replay")
        lab = run_path(str(supplier))
        data = decompress(supplier.with_suffix(".json.gz").read_bytes())
        base = json.loads(checked_bytes(data, lab["FIXTURE_SHA256"], "Lab #3232 fixture"))
        data = decompress(Path(__file__).with_suffix(".json.gz").read_bytes())
        addition = json.loads(checked_bytes(data, ADDITION_SHA256, "R159 replay fixture"))
        # The pinned replay authenticates its signed Born-law source sections.
        previous = subprocess.run(
            [sys.executable, "-IB", str(supplier), "--lab-root", str(args.lab_root.resolve())],
            check=True, stdout=subprocess.PIPE,
        )
    except (OSError, ValueError, EOFError, subprocess.CalledProcessError) as exc:
        parser.error(str(exc))
    result = verify(lab, base, json.loads(previous.stdout), addition)
    print(json.dumps(result, indent=2, sort_keys=True, allow_nan=False))


if __name__ == "__main__":
    main()
