"""Extract unrounded decimal enclosures from the Cycle 12 certificate snapshot."""
from decimal import Decimal, localcontext
from itertools import combinations_with_replacement
import json
from math import gcd
from pathlib import Path
import re

from flint import arb, ctx

from algebra import ap, lattices, reciprocal_normalized
from quadrature import jobs, tail

ROOT = Path(__file__).resolve().parent
BLOCKS = ("block1", "block2", "block3", "block4", "residues")
PAIR = re.compile(r"\[(.*?)\s*\+/-\s*(\S+)\s*\]")
SIGMAS = ("1.25", "0.75", "0.5")
ZERO_BLOCKS = ("L2", "L3", "L4", "L6", "L7a", "L7b", "L8", "L9")
WINDOW_SIZES = (2, 4, 8, 16, 32)
WINDOW_NODES = {"L2": [1, 2, 3], "L2b": [1, 2, 3, 4, 9]}


def split(ball):
    match = PAIR.fullmatch(ball)
    return [match[1].strip() or "0", match[2]] if match else [ball, "0"]


def saved(block, bits):
    return json.loads((ROOT / f"{block}-{bits}.json").read_text())


def derived(ball):
    assert ball.is_finite(), ball
    return split(ball.str(ctx.dps + 8, more=True))


def decimal_ball(ball):
    return tuple(map(Decimal, split(ball)))


def cross_precision(left, right):
    assert left.keys() == right.keys()
    records = []
    for key, value in left.items():
        mid_256, rad_256 = decimal_ball(value)
        mid_320, rad_320 = decimal_ball(right[key])
        gap = abs(mid_256 - mid_320)
        assert gap <= rad_256 + rad_320, (key, left[key], right[key])
        records.append((key, gap, rad_256, rad_320))
    result = {"pairs": len(records), "disjoint": 0}
    for index, metric in enumerate(("max_midpoint_gap", "max_radius_256", "max_radius_320"), 1):
        key, *values = max(records, key=lambda row: row[index])
        result[metric] = {"value": str(values[index - 1].normalize()), "key": key}
    return result


def combined_stats(tables):
    total = {"pairs": sum(t["pairs"] for t in tables.values()), "disjoint": 0}
    for metric in ("max_midpoint_gap", "max_radius_256", "max_radius_320"):
        source = max(tables, key=lambda label: Decimal(tables[label][metric]["value"]))
        total[metric] = tables[source][metric] | {"source": source}
    return total


def windows(block):
    by_precision = {256: {}, 320: {}}
    engines = {}
    for line in (ROOT / f"certified-integrals-{block}.jsonl").read_text().splitlines():
        row = json.loads(line)
        bits, *job = row["job"]
        key = tuple(job)
        assert key not in by_precision[bits]
        by_precision[bits][key] = row
        engine = row["engine"]
        if engine not in engines:
            engines[engine] = {
                tuple(c["job"]): c
                for c in map(json.loads, (ROOT / engine).read_text().splitlines())
            }
        source = engines[engine][tuple(row["job"])]
        assert all(row[k] == source[k] for k in ("finite", "L", "elapsed"))
        ctx.prec = bits
        family, sigma, height, sign, *_ = job
        bound = tail(arb(sigma), height, row["L"], sign == "-", family == "mock")
        assert bound.str(ctx.dps + 8, more=True) == row["tail"]
        full = arb(row["finite"]) + arb(0, bound.upper())
        assert full.str(ctx.dps + 8, more=True) == row["full"]
    assert {(bits, *key) for bits, items in by_precision.items() for key in items} == set(
        jobs(str(block), [256, 320])
    )
    left, right = by_precision[256], by_precision[320]
    common = {key for key in left if left[key]["L"] == right[key]["L"]}
    metrics = {"finite": "finite", "tail": "tail"}
    aux = [
        {f"{'/'.join(map(str, key))}/{name}": rows[key][field]
         for key in sorted(common) for name, field in metrics.items()}
        for rows in (left, right)
    ]
    return cross_precision(*aux) | {"frequencies_at_different_cutoffs": len(left) - len(common)}


def wavefronts(data):
    selected = {"theta1": split(data["theta1"]), "theta2": split(data["theta2"]),
                "4theta1^2/pi^2": split(data["limitRatio"])}
    theta2 = arb(data["theta2"])
    selected["4theta2^2/pi^2"] = derived(4 * theta2**2 / arb.pi()**2)
    for key, val in data.items():
        if key.endswith("/ratio") or key.startswith(("L6/", "L9/")):
            selected[key] = split(val)
    return selected


def arithmetic(left, right):
    layouts = {
        label: {"A": a, "B": b, "I": separator, "V": nodes or sorted(set(a + b + separator))}
        for label, a, b, separator, nodes in lattices()
    }
    pairs = {pair for layout in layouts.values()
             for pair in combinations_with_replacement(sorted(layout["V"]), 2)}
    # H[m,n] depends only on q = mn / gcd(m,n)^2.
    ratios = sorted({m * n // gcd(m, n)**2 for m, n in pairs})
    kernel = {}
    for sigma in SIGMAS:
        h, c = reciprocal_normalized(arb(sigma))
        kernel[sigma] = {}
        for q in ratios:
            ball = h(1, q)
            if not ball.is_zero():
                kernel[sigma][str(q)] = derived(ball)
        assert arb(right[f"{sigma}/L1/S1,3"]).overlaps(-c(3) * (1 - c(2)**2))
    zero_stats = {}
    for label in ZERO_BLOCKS:
        prefixes = tuple(f"{sigma}/{label}/S" for sigma in SIGMAS)
        tables = [{k: v for k, v in data.items() if k.startswith(prefixes)}
                  for data in (left, right)]
        assert all(decimal_ball(v)[0].copy_abs() <= decimal_ball(v)[1]
                   for table in tables for v in table.values())
        zero_stats[label] = cross_precision(*tables)
    return {
        "layouts": layouts,
        "H_lookup": "Use q = m*n/gcd(m,n)^2. Omitted products have the exact ball [0,0].",
        "H_by_reduced_product": kernel,
        "schur_summaries": {k: split(v) for k, v in right.items() if
                            k.endswith(("/correlation", "/condition", "/maxSAB", "/L1/S1,3"))},
        "zero_schur_cross_blocks": combined_stats(zero_stats) | {"by_lattice": zero_stats},
    }


def max_entry_key(data, prefix, nodes):
    keys = [f"{prefix}/difference{m},{n}" if f"{prefix}/difference{m},{n}" in data
            else f"{prefix}/difference{n},{m}"
            for m, n in combinations_with_replacement(nodes, 2)]
    balls = {key: abs(arb(data[key])) for key in keys}
    winner = max(balls, key=lambda key: balls[key].upper())
    assert all(balls[winner] > ball for key, ball in balls.items() if key != winner)
    return winner.rsplit("/difference", 1)[1]


def gaussian(data):
    limits, rows, comparisons = {}, {}, {}
    for sigma in SIGMAS[:2]:
        s = arb(sigma)
        limits[sigma] = {}
        for sign in ("-", "+"):
            limits[sigma][sign] = {
                f"{m},{n}": derived(ap(s, m, n, sign == "-"))
                for m, n in combinations_with_replacement(WINDOW_NODES["L2b"], 2)
            }
        for height in WINDOW_SIZES:
            sizes = {}
            for sign in ("-", "+"):
                prefix = f"window/{sigma}/{height}/{sign}"
                sizes[sign] = {
                    lattice: max_entry_key(data, prefix, nodes)
                    for lattice, nodes in WINDOW_NODES.items()
                }
            rows[f"{sigma}/{height}"] = sizes
            if sigma == "1.25":
                near = 2**s * (arb.pi() / 2).sqrt() * ((2*s - 1).zeta() - 1)
                far = s.zeta()**2 * (-(arb(height) * arb(2).log())**2 / 2).exp()
                bound = 2 * (near / height + far)
                maxima = {}
                for sign in ("-", "+"):
                    prefix = f"window/{sigma}/{height}/{sign}"
                    for lattice in WINDOW_NODES:
                        key = f"{prefix}/{lattice}/maxAPDifference"
                        assert arb(data[key]) < bound
                        maxima[f"{sign}/{lattice}"] = split(data[key])
                comparisons[str(height)] = {"bound": derived(bound), "actual_maxima": maxima}
    return {
        "signs": {"-": "reciprocal", "+": "direct"},
        "nodes": WINDOW_NODES,
        "AP_limits": limits,
        "window_entries_and_differences": {key: split(value) for key, value in data.items()
                                           if "/unconditionalBound" not in key and not key.endswith("/window")},
        "max_entry_nodes": rows,
        "explicit_bound_at_1.25": comparisons,
    }


def zero_sensitivity(data, residues):
    keys = ("real/1/gamma", "real/1/slope", "real/1/weight", "mock/slope", "mock/R11",
            "mock/trace", "mock/R22", "mock/R33", "real/partial40/G11",
            "real/partial40/trace", "real/partial40/sumMinimumTrace")
    return {
        "T": 10,
        "delta_to_sigma": {
            "0.1": {"real": "3/5", "mock": "17/20"},
            "0.01": {"real": "51/100", "mock": "19/25"},
            "0.001": {"real": "501/1000", "mock": "751/1000"},
            "0.0001": {"real": "5001/10000", "mock": "7501/10000"},
        },
        "residue_data": {key: split(residues[key]) for key in keys},
        "delta_table": {key: split(value) for key, value in data.items() if not key.endswith("/window")},
    }


def main():
    earlier = {block: saved(block, 256) for block in BLOCKS}
    later = {block: saved(block, 320) for block in BLOCKS}
    with localcontext() as context:
        context.prec = 10000
        primary = {block: cross_precision(earlier[block], later[block]) for block in BLOCKS}
        auxiliary = {f"block{block}": windows(block) for block in (3, 4)}
        ctx.prec = 320
        manifest = {
            "ball_format": ["decimal midpoint", "outward decimal radius"],
            "working_precision_bits": 320,
            "cross_precision": {
                "primary": combined_stats(primary) | {"by_file": primary},
                "auxiliary": combined_stats(auxiliary) | {"by_file": auxiliary},
                "total_pairs": sum(t["pairs"] for t in (*primary.values(), *auxiliary.values())),
            },
            "block1_wavefronts": wavefronts(later["block1"]),
            "block2_normalized_AP": arithmetic(earlier["block2"], later["block2"]),
            "block3_gaussian_windows": gaussian(later["block3"]),
            "block4_zero_sensitivity": zero_sensitivity(later["block4"], later["residues"]),
        }
    print(json.dumps(manifest, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
