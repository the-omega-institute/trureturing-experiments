"""Replay a uniform physical residual bound outside the thirteen-tower net-zero cover."""

from argparse import ArgumentParser
from collections import defaultdict
from fractions import Fraction
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
import runpy
from unittest.mock import patch

ROOT = Path(__file__).resolve().parent
SOURCES = {
    "free-torus-root-index-zero": "0c1d5ccc1fe9783459d4d6602a59945edbe8924694c49440e70f5614a4b7d1ef",
    "global-joint-reference-partition": "4c4f8238d67f6a228344c0a042a63432ba5c1b6c1607b642584e2ac708947cc5",
    "light-yukawa-full-magnetic-rectangles": "bc4cf51fffac80a062daf363561473ba775498501b47d489771d5343cc81a250",
    "light-yukawa-magnetic-targets": "eb962ae1bfddc446e89c88b872428d2b1bc3801f79dfd2e2baf3fcb92bc4bbfc",
    "flavour-symmetry-gap": "bfc33ba61b9a55088cdb2018405986e2f63d34ba9969fd3f66289afdff4f6990",
}
SPREAD = Fraction(1, 10**7)
TRACE_SHA = "65fa393722b9a9111dba7c1a36da8651768e91495918a59f41c05719e5851ef3"


def source(name):
    return ROOT / f"ch39-{name}.py"


def load(name):
    return runpy.run_path(str(source(name)))


def residual_padding(rows, epsilon, arb):
    # For an exact zero-sum row, subtract the midpoint of min(A), max(A).
    return [arb(0, (epsilon*sum(abs(c) for c in row)/2).upper()) for row in rows]


def feedback_bound(free, refined, bands, arb):
    homotopy = load("light-yukawa-full-magnetic-rectangles")
    point = load("light-yukawa-magnetic-targets")
    ckm = load("flavour-symmetry-gap")["ckm"]
    flow = refined["GaugeFlow"](free)
    homotopy["check_inputs"](flow, point, ckm)
    logs = point["bands_as_logs"](bands, free["CHARGES"])
    # Match the published full-angle tube subdivision, with t now in [0, 1].
    w = [-arb(9)/20, -arb(17)/40, -arb(2)/5]
    lengths = [12*flow.log10, arb(25)/2*flow.log10, 13*flow.log10]
    boxes = [(w[i].union(w[i+1]), lengths[j].union(lengths[j+1]))
             for i, j in product(range(2), repeat=2)]
    pair_rows = ((1, -1, 0), (1, 0, -1), (0, 1, -1))
    results = [homotopy["normalized_feedback"](
        flow, point, logs, logs, box, pair_rows, arb(0).union(1),
    ) for box in boxes]
    pure_light_floor = min(floor for _, _, floor in results)
    assert pure_light_floor > 3*10**12
    cap_ticks = max(int((abs(v)*10**12).upper().ceil().unique_fmpz())
                    for _, projection, _ in results for v in projection)
    assert cap_ticks > 0
    return {
        "strength_tube": ["0", "1"],
        "boxes": len(boxes),
        "steps_per_segment": homotopy["STEPS"],
        "inverse_alpha_floor_e12": pure_light_floor,
        "spread_of_difference_cap_e12": cap_ticks,
        "explicit_t_star": str(min(Fraction(1), SPREAD*10**12/cap_ticks)),
    }


def baseline(free, bands, model, epsilon, arb):
    rows = free["ROWS"]
    specs = [free["gauge"]["projection"](row) for row in rows]
    weights = tuple(spec[2] for spec in specs)
    spectral = free["SpectralProjection"]
    reference = free["free_support"](spectral(model, bands, 256, weights))
    offsets = free["parameter_offsets"](free["make_tables"](bands, bands), specs, 8, 256)
    support = [v+p for v, p in zip(reference, residual_padding(rows, epsilon, arb), strict=True)]
    target = spectral(model, bands, 512, weights)
    return free["cover"](target, free["gauge_windows"](offsets, support))


def target_newton(up, free, refined, reps, epsilon, arb):
    original = refined["newton"]
    rows = refined["GaugeFlow"](free).rows

    def relaxed_newton(box, point, values, jac, inverse):
        image, matrix = original(box, point, values, jac, inverse)
        physical_rows = [[refined["dot"](row, col) for col in zip(*rows, strict=True)]
                         for row in inverse]
        padding = residual_padding(physical_rows, epsilon, arb)
        return tuple(v+p for v, p in zip(image, padding, strict=True)), matrix

    with patch.dict(refined, {"newton": relaxed_newton}):
        report = up["cover"]([(2*i, 2*j, 2) for i, j in reps], free, refined, None)
    return report


def last_cover(up, free, refined, original, partition, ranks, records, epsilon, arb):
    class RelaxedSearch(original["Search"]):
        def __init__(self):
            super().__init__(up, free, refined, ranks, partition["LOCAL_BUDGET"])
            self.padding = residual_padding(self.flow.rows, epsilon, arb)

        def context(self, target, reference, box):
            point, jac, offset, terms = super().context(target, reference, box)
            # Both the sign test and Newton map consume these offsets. The
            # symmetric padding encloses H(p) minus its allowed residual.
            return point, jac, [v+p for v, p in zip(offset, self.padding, strict=True)], terms

    grouped = defaultdict(list)
    for cell, _, box in records:
        i, j, width = cell
        assert width == 1
        grouped[i//4, j//4].append((tuple(cell), box))
    search = partition["instrument"](RelaxedSearch)()
    cover = partition["cover"]
    full = (0, 0, up["SIZE"])
    reflect = partition["reflect"]
    unresolved = []
    for members in grouped.values():
        deleted, surviving = search.group(members)
        leaves = [tuple(tile) for tile, _, _ in deleted]
        cover(leaves+[tuple(tile) for tile, _ in surviving], full, "relaxed reference group")
        for cell, box in members:
            cell_leaves = list(leaves)
            for tile, inherited in surviving:
                final = search.refine_parent(cell, box, tile, inherited)
                children = [tuple(t) for t, _, _ in final["excluded"]]
                pending = [tuple(t) for t, _ in final["residual"]]
                cover(children+pending, tile, f"relaxed reference cell {cell}")
                cell_leaves.extend(children+pending)
                unresolved.extend((cell, t) for t in pending)
            cover(cell_leaves, full, f"relaxed reference cell {cell}")
            cover([reflect(t) for t in cell_leaves], full, f"reflected cell {cell}")
    return {"groups": len(grouped), "checks": dict(search.statistics),
            "minimum_gap_by_predicate_ticks_2pow40": search.minimum_gap,
            "unresolved": unresolved}


def main():
    if not __debug__:
        raise RuntimeError("Replay requires assertions")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("baseline", type=Path)
    parser.add_argument("refinement", type=Path)
    parser.add_argument("newton", type=Path)
    parser.add_argument("remainder", type=Path)
    parser.add_argument("reference_trace", type=Path)
    parser.add_argument("--audit-only", action="store_true", help="Audit the old cover and the flow bound")
    args = parser.parse_args()

    for name, digest in SOURCES.items():
        assert sha256(source(name).read_bytes()).hexdigest() == digest, name
    audit = load("free-torus-root-index-zero")
    partition = load("global-joint-reference-partition")
    original = load("newton-remainder-reference")
    stages = ("baseline", "refinement", "newton", "remainder")
    reports = [audit["read_input"](name, getattr(args, name)) for name in stages]
    trace = partition["pinned_bytes"](args.reference_trace, TRACE_SHA)
    targets = {tuple(cell) for cell, _, _ in reports[2]["remaining"]}
    coverage = partition["audit"](json.loads(trace), targets)
    free, up = audit["fixed_sources"]()
    arb, ctx = up["arb"], up["ctx"]
    ctx.prec, ctx.threads = 160, 1
    magnetic, _ = audit["magnetic_partition"](free)
    pure_cover = audit["partition"](*reports, magnetic, arb)
    pure_cover["full_kernel_gap"] = audit["gap_bounds"](free, arb, up["acb"], ctx)
    print(json.dumps({"pure_cover": pure_cover, "reference_cover": coverage}, sort_keys=True), flush=True)

    refined = load("refined-340-gauge")
    model = free["same"]["load_model"]()
    bands = free["tower"]["rank_bounds"](model)
    flow_bound = feedback_bound(free, refined, bands, arb)
    print(json.dumps({"feedback_tube": flow_bound}, sort_keys=True), flush=True)
    if args.audit_only:
        return

    epsilon = arb(SPREAD.numerator)/SPREAD.denominator
    reps, tally = baseline(free, bands, model, epsilon, arb)
    assert len(reps)+sum(tally.values()) == 512**2//2
    assert tally["prior_magnetic"] == len(magnetic)//2
    assert not set(reps) & magnetic and len(reps) == len(set(reps))
    print(json.dumps({"relaxed_baseline": dict(tally, survivors=len(reps)),
                      "survivors_sha256": up["digest"](reps)}, sort_keys=True), flush=True)

    # Pass every baseline survivor to Newton on the full parameter window.
    # This bypasses the old, unrelaxed intermediate projection filter.
    newton = target_newton(up, free, refined, reps, epsilon, arb)
    records = newton["remaining"]
    print(json.dumps({"relaxed_newton_proof_boxes": newton["proof_boxes"],
                      "remaining_fine_cells": newton["remaining_full_fine_cells"],
                      "remaining_sha256": newton["remaining_sha256"]}, sort_keys=True), flush=True)
    _, ranks = original["read_candidate"](args.newton, up["digest"], up["SIZE"])
    remainder = last_cover(up, free, refined, original, partition, ranks, records, epsilon, arb)
    print(json.dumps({
        "physical_spread_strict_lower": None if remainder["unresolved"] else str(SPREAD),
        "t_star": None if remainder["unresolved"] else flow_bound["explicit_t_star"],
        "relaxed_reference_search": remainder,
    }, sort_keys=True, separators=(",", ":")), flush=True)
    if remainder["unresolved"]:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
