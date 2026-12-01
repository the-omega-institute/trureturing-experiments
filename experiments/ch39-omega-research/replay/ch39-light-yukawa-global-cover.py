"""Bound the continuous thirteen-tower root locus with nine light Yukawas."""

from argparse import ArgumentParser
from collections import Counter, deque
from fractions import Fraction
from hashlib import sha256
from itertools import product
import json
import os
from pathlib import Path
import runpy
from unittest.mock import patch

for variable in (
    "BLIS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS",
    "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS",
):
    os.environ[variable] = "1"

from flint import arb, ctx


ROOT = Path(__file__).resolve().parent
GRID = 1024
PARTS = 8
FEEDBACK_PARTS = 2
STRIP_STEPS = 256
FEEDBACK_STEPS = 512
JACOBIAN_STEPS = 64
ROOT_REFERENCE = (0, 0, GRID)
ROOT_TARGETS = ((0, 0, GRID // 2), (0, GRID // 2, GRID // 2))
CORNERS = tuple(product(range(2), repeat=2))


def compact(value):
    return json.dumps(value, sort_keys=True, separators=(",", ":"), allow_nan=False)


def reflect(tile):
    i, j, width = tile
    return GRID-i-width, GRID-j-width, width


def split(tile):
    i, j, width = tile
    half = width//2
    assert half > 0
    return [(i+a*half, j+b*half, half) for a, b in CORNERS]


def partition_units(tiles, root):
    """Check an exact disjoint partition of interiors via Morton intervals."""
    def interval(tile):
        i, j, width = tile
        assert width > 0 and width & (width-1) == 0
        assert i % width == j % width == 0
        assert 0 <= i < i+width <= GRID and 0 <= j < j+width <= GRID
        start = sum((((i >> bit) & 1)*2 + ((j >> bit) & 1)) << (2*bit)
                    for bit in range(GRID.bit_length()-1))
        return start, start+width**2

    cursor, end = interval(root)
    for first, last in sorted(map(interval, tiles)):
        assert first == cursor and first < last <= end
        cursor = last
    assert cursor == end
    return root[2]**2


def gap_ticks(left, right):
    if left.overlaps(right):
        return 0
    gap = max((left.lower()-right.upper()).lower(),
              (right.lower()-left.upper()).lower())
    return int((gap*10**12).floor().unique_fmpz())


class Cover:
    def __init__(self, free, refined, spectral, light):
        self.light = light
        self.refined = refined
        self.spectral = spectral
        self.flow = spectral["flow_with_sensitivities"](refined, free)
        self.dot = refined["dot"]
        model = free["same"]["load_model"]()
        bands = free["tower"]["rank_bounds"](model)
        self.all_logs = light["bands_as_logs"](bands, free["CHARGES"])
        self.target_bands, self.projection = spectral["spectral_tools"](
            free, model, bands, self.flow.weights,
        )
        self.support = self.flow.reference_support(model, bands)
        self.stats = Counter()
        self.local_logs = {}
        tubes = [self.feedback(self.all_logs, self.all_logs, box, self.flow.rows)
                 for box in self.parameter_grid(FEEDBACK_PARTS)]
        self.common_delta, self.common_projection = [
            [refined["hull"](column) for column in zip(*rows, strict=True)]
            for rows in zip(*tubes, strict=True)
        ]
        # The strip identity uses S without the -log(32) part.
        self.normalization = [9*arb(32).log()*sum(row) for row in self.flow.weights]
        raw_support = [s+n for s, n in zip(self.support, self.normalization, strict=True)]
        specs = [free["gauge"]["projection"](row) for row in self.flow.rows]
        assert all(a.overlaps(b) for spec, weights in zip(specs, self.flow.weights, strict=True)
                   for a, b in zip(spec[2], weights, strict=True))
        offsets = free["parameter_offsets"]
        with patch.dict(offsets.__globals__, {"ROWS": self.flow.rows}):
            base = offsets(free["make_tables"](bands, bands), specs, PARTS, STRIP_STEPS)
        assert len(base) == PARTS**2
        self.strips = free["gauge_windows"](base, [
            s+d for s, d in zip(raw_support, self.common_projection, strict=True)
        ])

    def parameter_grid(self, parts):
        w = [-arb(9)/20+arb(i)/(20*parts) for i in range(parts+1)]
        length = [(12+arb(i)/parts)*self.flow.log10 for i in range(parts+1)]
        return [(w[i].union(w[i+1]), length[j].union(length[j+1]))
                for i, j in product(range(parts), repeat=2)]

    def feedback(self, target, reference, box, rows):
        self.stats["feedback_tubes"] += 1
        return self.light["feedback"](
            self.flow, target, reference, *box, rows, steps=FEEDBACK_STEPS,
        )

    def logs(self, tile):
        if tile == ROOT_REFERENCE:
            return self.all_logs
        if tile not in self.local_logs:
            self.local_logs[tile] = self.spectral["mass_bands"](self.target_bands(tile))
        return self.local_logs[tile]

    def strip_cover(self, width):
        stack = list(reversed(ROOT_TARGETS))
        survivors, excluded = [], []
        while stack:
            tile = stack.pop()
            self.stats["strip_tiles"] += 1
            scores = [s+n for s, n in
                      zip(self.projection.cell(*tile), self.normalization, strict=True)]
            gaps = []
            for window in self.strips:
                row_gaps = [gap_ticks(a, b) for a, b in zip(scores, window, strict=True)]
                axis = max(range(len(row_gaps)), key=row_gaps.__getitem__)
                if row_gaps[axis] <= 0:
                    break
                gaps.append([axis, row_gaps[axis]])
            if len(gaps) == PARTS**2:
                excluded.append({"target": tile, "strip_gaps_e12": gaps})
            elif tile[2] > width:
                stack.extend(reversed(split(tile)))
            else:
                survivors.append(tile)
        return survivors, excluded

    def contract(self, target_tile, reference_tile, initial, *, local_feedback, passes):
        target, reference = self.logs(target_tile), self.logs(reference_tile)
        target_projection = self.projection.cell(*target_tile)
        reference_projection = (self.support if reference_tile == ROOT_REFERENCE
                                else self.projection.cell(*reference_tile))
        box = initial
        trace = []
        ticks = self.light["outward_bounds"]
        for _ in range(passes):
            self.stats["newton_images_attempted"] += 1
            point = tuple(v.mid() for v in box)
            jacobian, responses = self.flow.enclosure(target, reference, *box, JACOBIAN_STEPS)
            inverse = self.refined["preconditioner"](jacobian)
            if inverse is None:
                break
            offset = self.spectral["taylor_offset"](
                self.flow, target, reference, point, responses, self.dot,
            )
            values = [a+12*t+r for a, t, r in
                      zip(offset, target_projection, reference_projection, strict=True)]
            image, _ = self.refined["newton"](box, point, values, jacobian, inverse)
            delta = [self.dot(row, self.common_projection) for row in inverse]
            if local_feedback:
                rows = [tuple(self.dot(row, column) for column in zip(*self.flow.rows))
                        for row in inverse]
                _, delta = self.feedback(target, reference, box, rows)
            image = tuple(v-d for v, d in zip(image, delta, strict=True))
            record = {"input_e12": ticks(box), "image_e12": ticks(image),
                      "projected_feedback_e12": ticks(delta)}
            trace.append(record)
            for axis, (a, b) in enumerate(zip(box, image, strict=True)):
                gap = gap_ticks(a, b)
                if gap > 0:
                    record["separation"] = [axis, gap]
                    return None, trace
            if any(not a.overlaps(b) for a, b in zip(box, image, strict=True)):
                # Discard a sub-tick contraction rather than emit an unauditable gap.
                break
            box = tuple(a.intersection(b) for a, b in zip(box, image, strict=True))
        return box, trace

    def target_cover(self, candidates, minimum_width, budget):
        stack = deque((tile, self.flow.window) for tile in candidates)
        survivors, excluded, traces = [], [], []
        while stack and budget:
            target, initial = stack.popleft()
            budget -= 1
            box, trace = self.contract(target, ROOT_REFERENCE, initial,
                                       local_feedback=False, passes=2)
            traces.append({"target": target, "trace": trace})
            if box is None:
                excluded.append(target)
            elif target[2] > minimum_width:
                stack.extend((child, box) for child in split(target))
            else:
                survivors.append((target, box))
        return sorted(survivors + list(stack)), excluded, traces

    def reference_cover(self, targets, minimum_width, budget):
        queue = deque((tile, ROOT_REFERENCE, box) for tile, box in targets)
        excluded, pending, traces = [], [], []
        while queue and budget:
            target, ref, box = queue.popleft()
            if ref[2] == minimum_width or budget < 4:
                pending.append((target, ref, box))
                continue
            for child in split(ref):
                budget -= 1
                narrowed, trace = self.contract(target, child, box,
                                                local_feedback=True, passes=2)
                traces.append({"target": target, "reference": child, "trace": trace})
                if narrowed is None:
                    excluded.append((target, child))
                else:
                    queue.append((target, child, narrowed))
        return excluded, sorted(pending + list(queue)), traces


def report(cover, args):
    candidates, strip_excluded = cover.strip_cover(args.strip_width)
    print("strip survivors in the representative half", len(candidates), flush=True)
    targets, target_excluded, target_trace = cover.target_cover(
        candidates, args.target_width, args.target_budget,
    )
    print("target survivors in the representative half", len(targets), flush=True)
    reference_excluded, pending, ref_trace = cover.reference_cover(
        targets, args.reference_width, args.reference_budget,
    )
    target_tiles = [*[r["target"] for r in strip_excluded], *target_excluded,
                    *(tile for tile, _ in targets)]
    for root in ROOT_TARGETS:
        subset = [tile for tile in target_tiles if root[1] <= tile[1] < root[1]+root[2]]
        partition_units(subset, root)

    reference_tiles = {tile: [] for tile, _ in targets}
    for target, ref in [*reference_excluded, *((a, b) for a, b, _ in pending)]:
        reference_tiles[target].append(ref)
    for refs in reference_tiles.values():
        partition_units(refs, ROOT_REFERENCE)

    possible_targets = sorted({target for target, _, _ in pending})
    target_units = sum(tile[2]**2 for tile in possible_targets)
    pair_units = sum(target[2]**2*ref[2]**2 for target, ref, _ in pending)
    ticks = cover.light["outward_bounds"]
    return {
        "status": "partial-cover" if pending else "global-exclusion",
        "grid": GRID, "parameters_initial_e12": ticks(cover.flow.window),
        "projection_rows": [["115/128", "-333/128", "218/128"], ["0", "-1", "1"]],
        "common_feedback_e12": ticks(cover.common_delta),
        "common_projected_feedback_e12": ticks(cover.common_projection),
        "two_projection_strips_e12": [ticks(row) for row in cover.strips],
        "parameter_partition": {"strip_parts_per_axis": PARTS,
                                "feedback_parts_per_axis": FEEDBACK_PARTS,
                                "order": "w index, then L index"},
        "steps_per_segment": {"feedback": FEEDBACK_STEPS, "strip": STRIP_STEPS,
                              "jacobian_tail": JACOBIAN_STEPS},
        "budget": vars(args),
        "target_partition": {
            "strip_excluded": strip_excluded, "newton_excluded": target_excluded,
            "reference_exhausted": sorted(set(reference_tiles)-set(possible_targets)),
            "remaining": possible_targets,
        },
        "pair_partition": {
            "reference_excluded": reference_excluded,
            "remaining": [{"target": target, "reference": ref, "parameters_e12": ticks(box)}
                          for target, ref, box in pending],
        },
        "target_trace": target_trace, "reference_trace": ref_trace,
        "reflection": "(i,j,s) -> (1024-i-s,1024-j-s,s) for both towers",
        "target_area_upper": str(Fraction(2*target_units, GRID**2)),
        "pair_area_upper": str(Fraction(2*pair_units, GRID**4)),
        "stats": dict(cover.stats),
    }


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--strip-width", type=int, choices=(4, 8, 16, 32), default=16)
    parser.add_argument("--target-width", type=int, choices=(1, 2, 4, 8, 16, 32), default=8)
    parser.add_argument("--target-budget", type=int, default=384)
    parser.add_argument("--reference-width", type=int, choices=(32, 64, 128, 256, 512), default=256)
    parser.add_argument("--reference-budget", type=int, default=96)
    args = parser.parse_args()
    if not __debug__ or args.target_width > args.strip_width:
        parser.error("assertions must be enabled and target width at most strip width")
    if min(args.target_budget, args.reference_budget) < 0:
        parser.error("budgets must be nonnegative")
    ctx.threads = 1
    with ctx.workprec(160):
        spectral = runpy.run_path(str(ROOT / "ch39-free-torus-newton-cover.py"))
        sources = {"ch39-free-torus-newton-cover.py":
                   sha256((ROOT / "ch39-free-torus-newton-cover.py").read_bytes()).hexdigest()}
        with patch.object(runpy, "run_path", spectral["source_loader"](sources)):
            free, refined, light = [
                runpy.run_path(str(ROOT / f"ch39-{name}.py"))
                for name in ("free-reference-chiral-gauge", "refined-340-gauge",
                             "light-yukawa-magnetic-targets")
            ]
            result = report(Cover(free, refined, spectral, light), args)
        result["source_sha256"] = dict(sorted(sources.items()))
    print(compact(result), flush=True)


if __name__ == "__main__":
    main()
