#!/usr/bin/env python3
"""Replay the first 961 positive zeta ordinals in the natural coherent CKM model."""
import json
from collections import Counter, defaultdict
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx

ROOT = Path(__file__).resolve().parent
BASE_NAME = "ch39-natural-coherent-two-prime-five-zeros.py"
ARC_NAME = "ch39-coherent-prime-ckm.py"
MATRIX_NAME = "ch39-two-prime-schur-ckm.py"
END = 961
HEIGHT_DENOMINATOR = 2**70


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def load(name):
    return run_path(str(ROOT / name))


def hardy_sign(t):
    theta = acb(arb(1)/4, t/2).lgamma().imag - t*arb.pi().log()/2
    value = (acb(0, theta).exp()*acb(arb(1)/2, t).zeta()).real
    require(value > 0 or value < 0, "strict Hardy sign")
    return 1 if value > 0 else -1


def certified_zero(n, z, outward):
    require(z.real == arb(1)/2 and z.imag > 0, f"critical zero {n}")
    h = z.imag
    left = int((h.lower()*HEIGHT_DENOMINATOR).floor().unique_fmpz())
    right = int((h.upper()*HEIGHT_DENOMINATOR).ceil().unique_fmpz())
    lo, hi = arb(left)/HEIGHT_DENOMINATOR, arb(right)/HEIGHT_DENOMINATOR
    require(lo.is_exact() and hi.is_exact() and lo < h < hi, f"strict dyadic box {n}")
    require((lo.zeta_nzeros(), hi.zeta_nzeros()) == (n-1, n), f"full-strip counts {n}")
    signs = [hardy_sign(lo), hardy_sign(hi)]
    require(signs[0] == -signs[1], f"Hardy crossing {n}")
    return h, {"method": "acb.zeta_zeros and independent endpoint tests",
               "dyadic_numerators": [left, right], "counts": [n-1, n],
               "hardy_signs": signs, "height": outward(h)}


def arc_check(height, arcs, scale, outward):
    """Independent of the light-column interval subdivision."""
    inside, ambiguous = set(), set()
    minimum_gap = None
    for arc in arcs:
        p, q = arc["pair"]
        cosine = (height*(arb(q)/p).log()).cos()
        endpoints = [tuple(arb(x)/scale for x in bound)
                     for bound in arc["cosine_endpoints"]]
        (lo0, lo1), (hi0, hi1) = endpoints
        if cosine < lo0:
            gap = lo0-cosine
        elif cosine > hi1:
            gap = cosine-hi1
        elif lo1 < cosine < hi0:
            inside.add((p, q))
            gap = min(cosine-lo1, hi0-cosine)
        else:
            ambiguous.add((p, q))
            continue
        lower = gap.lower()
        if minimum_gap is None or lower < minimum_gap:
            minimum_gap = lower
    return inside, ambiguous, outward(minimum_gap)[0] if minimum_gap is not None else None


def determinant_for_pair(height, p, q):
    """det(K) forced by normalized eigenvalues (0, 1/2500, 1)."""
    a = arb(1)/(p*q)
    s = arb(1)/p+arb(1)/q
    b = s+2*a.sqrt()*(height*(arb(q)/p).log()).cos()
    gram_det = (2*s-b)*(1+a+b)
    require(gram_det > 0, "two independent source columns")
    return arb(1)/2500/gram_det


def collapse(records):
    counts = Counter(r["status"] for r in records)
    return {"first": records[0]["ordinal"], "last": records[-1]["ordinal"],
            "inside": counts["inside"], "outside": counts["outside"],
            "unresolved": counts["unresolved"],
            "unresolved_ordinals": [r["ordinal"] for r in records if r["status"] == "unresolved"]}


def case_signature(candidate):
    return candidate["p"], candidate["q"], tuple(candidate["permutation"]), candidate["status"]


def pair_rank(pair):
    p, q = pair
    return p*q, p


def main():
    ctx.prec, ctx.threads = 192, 1
    base = load(BASE_NAME)
    arc = load(ARC_NAME)
    matrix = load(MATRIX_NAME)["matrix"]
    axes = tuple(map(base["interval"], base["ANGLE_BOX"]))
    target = base["light_squared"](axes)
    require(all(x > arb(1)/40000 for x in target), "finite product bound for every row allocation")
    primes, pairs = base["prime_pairs"]()
    survivors = base["endpoint_filter"](pairs, target)
    box, windows, arcs = arc["classify"]()
    require(tuple(map(tuple, box[:4])) == base["ANGLE_BOX"], "same four angle inputs")
    outward = base["outward"]
    results, occurrences = [], defaultdict(list)
    angle_margins, determinants, residuals, phase_margins, arc_margins = [], [], [], [], []
    zeros = acb.zeta_zeros(1, END)
    require(len(zeros) == END, "complete consecutive zero list")
    for n, z in enumerate(zeros, 1):
        height, evidence = certified_zero(n, z, outward)
        result = base["scan"](n, height, evidence, survivors, target, axes, matrix)
        inside, ambiguous, gap = arc_check(height, arcs, arc["SCALE"], outward)
        direct = {(c["p"], c["q"], tuple(c["permutation"])) for c in result["component_survivors"]
                  if c["status"] == "inside"}
        direct_unknown = {(c["p"], c["q"]) for c in result["component_survivors"]
                          if c["status"] == "unresolved"}
        require(all(perm == (2, 1, 0) for _, _, perm in direct), "same surviving allocation")
        hit_pairs = {(p, q) for p, q, _ in direct}
        require(inside <= hit_pairs | direct_unknown and hit_pairs <= inside | ambiguous,
                f"independent phase and direct witness disagreement at {n}")
        require(not ambiguous or ambiguous <= hit_pairs | direct_unknown,
                f"unclassified phase boundary at {n}")
        result["independent_arc"] = {"inside": sorted(inside), "ambiguous": sorted(ambiguous),
                                     "minimum_strict_cosine_gap_scaled": gap}
        smallest = min(hit_pairs, key=pair_rank, default=None)
        result["smallest_witness_pair"] = smallest
        result["smallest_witness_proven_minimal"] = smallest is not None and all(
            pair_rank(pair) >= pair_rank(smallest) for pair in direct_unknown | ambiguous
        )
        if gap is not None:
            arc_margins.append(gap)
        phase_gap = result["phase_minimum_separating_squared_gap"]
        if phase_gap is not None:
            phase_margins.append(phase_gap[0])
        for c in result["component_survivors"]:
            if c["status"] != "inside":
                continue
            w = c["witness"]
            p, q = c["p"], c["q"]
            forced = outward(determinant_for_pair(height, p, q))
            require(max(forced[0], w["det_K"][0]) <= min(forced[1], w["det_K"][1]),
                    f"independent determinant enclosure {n}, {p}, {q}")
            c["forced_normalized_kernel_determinant"] = forced
            occurrences[p, q].append({"ordinal": n, "determinant": forced})
            for (lo, hi), (al, ah) in zip(w["readout_angles"], base["ANGLE_BOX"]):
                lower = Fraction(al)*base["SCALE"]
                upper = Fraction(ah)*base["SCALE"]
                margin = min(lo-lower, upper-hi)
                require(margin > 0, "strict rounded readout angle margin")
                angle_margins.append(int(margin))
            determinants.append(w["det_K"][0])
            residuals.append(w["gram_residual_abs_upper"])
        results.append(result)

    published = json.loads((ROOT / BASE_NAME.replace(".py", ".json")).read_text())["ordinals"][0]
    first = results[0]
    require(first["status"] == published["status"] == "inside", "published first-zero status")
    first_cases = first["component_survivors"]
    published_cases = published["component_survivors"]
    require([case_signature(c) for c in first_cases] ==
            [case_signature(c) for c in published_cases], "published first-zero classification")
    witness = next(c for c in first_cases if c["status"] == "inside")
    previous = next(c for c in published_cases if c["status"] == "inside")
    require(witness["free_coordinates"] == previous["free_coordinates"]
            and witness["witness"] == previous["witness"], "published first-zero witness")
    pair_counts = []
    for pair, rows in sorted(occurrences.items()):
        ordered = sorted(rows, key=lambda row: row["determinant"])
        gaps = [b["determinant"][0]-a["determinant"][1] for a, b in zip(ordered, ordered[1:])]
        pair_counts.append({"pair": pair, "count": len(rows), "ordinals": [r["ordinal"] for r in rows],
                            "minimum_distinct_normalized_det_gap_scaled": min(gaps) if gaps else None,
                            "all_normalized_kernels_distinct": all(gap > 0 for gap in gaps)})
    summary = collapse(results)
    summary["heldout"] = collapse(results[1:])
    summary["segments"] = [collapse(results[start:start+32]) for start in range(1, END, 32)]
    summary["all_hit_ordinals"] = [r["ordinal"] for r in results if r["status"] == "inside"]
    summary["first_heldout_hits"] = summary["all_hit_ordinals"][1:11]
    summary["first_heldout_exclusions"] = [r["ordinal"] for r in results[1:] if r["status"] == "outside"][:10]
    summary["pair_occurrences"] = sum(row["count"] for row in pair_counts)
    summary["pair_frequencies"] = pair_counts
    summary["hits_by_number_of_pairs"] = dict(sorted(Counter(
        sum(c["status"] == "inside" for c in r["component_survivors"]) for r in results).items()))
    summary["all_pair_checks_closed"] = all(not r["independent_arc"]["ambiguous"] and
        all(c["status"] != "unresolved" for c in r["component_survivors"]) for r in results)
    summary["strict_margins_scaled"] = {
        "min_phase_squared_gap": min(phase_margins), "min_independent_cosine_gap": min(arc_margins),
        "min_readout_angle_margin": min(angle_margins), "min_kernel_det": min(determinants),
        "max_gram_residual_upper": max(residuals),
    }
    files = [BASE_NAME, BASE_NAME.replace(".py", ".json"), ARC_NAME, MATRIX_NAME,
             "ch39-integer-prime-clock-ckm.py", Path(__file__).name]
    header = {"precision_bits": 192, "bounds_denominator": base["SCALE"],
              "height_denominator": HEIGHT_DENOMINATOR, "angles_closed": base["ANGLE_BOX"],
              "rho": "1/2500", "prime_count": len(primes), "pair_count": len(pairs),
              "endpoint_permutation_survivors": len(survivors),
              "endpoint_permutation_exclusions": 6*len(pairs)-len(survivors),
              "all_height_pair_count": len(arcs),
              "source_sha256": {name: sha256((ROOT/name).read_bytes()).hexdigest() for name in files}}
    # Keep each ordinal on its own line so an individual certificate is easy to recover.
    print("{")
    for key, value in (("inputs", header), ("summary", summary)):
        print(f'  "{key}": {json.dumps(value, ensure_ascii=False)},')
    print('  "ordinals": [')
    for index, row in enumerate(results):
        print("    " + json.dumps(row, ensure_ascii=False) + ("," if index+1 < len(results) else ""))
    print("  ]\n}")


if __name__ == "__main__":
    main()
