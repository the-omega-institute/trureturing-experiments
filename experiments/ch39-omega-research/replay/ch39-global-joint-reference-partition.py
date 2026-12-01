"""Record the pinned remainder search's terminal leaves and audit their cover."""

from argparse import ArgumentParser
from collections import Counter, defaultdict
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
import runpy
from unittest.mock import patch


ROOT = Path(__file__).resolve().parent
SOURCE_SHA = "6c5ff2ba6124dfd04ae863147f1e6d6b0705fafaf2d11a3b53bd0b6688072fec"
INPUT_SHA = "054bb67648f8a98e05504200f244638f9fbad4f9fc227daf467cb79c61cd56ee"
TARGET_SHA = "819cca9e5ff5241149b1df850f6aef51331e0f45e415d2220f4c89522407bc4b"
SIZE = 1024
SCALE = 1 << 40
START = 64
MINIMUM_WIDTH = 4
LOCAL_BUDGET = 1024
FLOW_TESTS = ("upper_boundary", "separated_0", "separated_1")
INHERITED = "separate_inherited_boxes"


def compact(data):
    return json.dumps(data, separators=(",", ":"), sort_keys=True).encode()


def digest(data):
    return sha256(compact(data)).hexdigest()


def pinned_bytes(path, expected):
    raw = path.read_bytes()
    if sha256(raw).hexdigest() != expected:
        raise ValueError(f"SHA-256 differs for {path}")
    return raw


def require(condition, detail):
    if not condition:
        raise ValueError(detail)


def reflect(tile):
    i, j, width = tile
    return SIZE-i-width, SIZE-j-width, width


def morton_interval(tile):
    i, j, width = tile
    require(all(type(v) is int for v in tile)
            and 0 < width <= SIZE and width & (width-1) == 0
            and 0 <= i <= SIZE-width and 0 <= j <= SIZE-width
            and i % width == j % width == 0,
            f"invalid aligned dyadic tile {tile}")
    start = 0
    for bit in range(SIZE.bit_length()-2, -1, -1):
        quadrant = ((i >> bit) & 1) * 2 + ((j >> bit) & 1)
        start = 4*start + quadrant
    return start, start+width**2


def cover(tiles, root, label):
    """Verify exact ownership of integer unit squares in one quadtree node."""
    start, stop = morton_interval(root)
    cursor = start
    ordered = sorted((morton_interval(tile), tile) for tile in tiles)
    for (lo, hi), tile in ordered:
        require(lo == cursor and hi <= stop,
                f"{label}: tile {tile} starts at {lo}, expected {cursor}; root ends at {stop}")
        cursor = hi
    require(cursor == stop, f"{label}: coverage stops at {cursor}, expected {stop}")


def gap_ticks(gap):
    mantissa, exponent = gap
    require(type(mantissa) is int and type(exponent) is int and mantissa > 0,
            f"expected a strictly positive dyadic lower bound, got {gap}")
    shift = exponent+40
    return mantissa << shift if shift >= 0 else mantissa >> -shift


def audit(trace, expected_targets, stats=None):
    require(trace["input_sha256"] == INPUT_SHA and trace["source_sha256"] == SOURCE_SHA,
            "trace source or input digest differs")
    seen, expanded = set(), set()
    scope_counts = {"group": Counter(), "individual": Counter()}
    scope_areas = {"group": Counter(), "individual": Counter()}
    incidence, area, minimum = Counter(), Counter(), {}

    def excluded_tiles(leaves, scope, multiplicity):
        for tile, test, gap in leaves:
            require(test in FLOW_TESTS or (scope == "individual" and test == INHERITED),
                    f"invalid terminal predicate {test!r} for {tile} in {scope}")
            ticks = gap_ticks(gap)
            minimum[test] = min(minimum.get(test, ticks), ticks)
            squares = tile[2]**2
            scope_counts[scope][test] += 1
            scope_areas[scope][test] += squares
            incidence[test] += multiplicity
            area[test] += multiplicity*squares
            yield tile

    for group in trace["groups"]:
        targets = [tuple(tile) for tile in group["targets"]]
        require(targets and len(targets) == len(set(targets))
                and set(targets) <= expected_targets - seen,
                f"unknown or repeated target in {targets}")
        seen.update(targets)
        excluded = list(excluded_tiles(group["excluded"], "group", len(targets)))
        surviving = group["surviving"]
        root = (0, 0, SIZE)
        cover([*excluded, *surviving], root, f"group {targets}")
        require(len(group["individual"]) == (len(targets) if surviving else 0),
                f"missing or extra individual results in group {targets}")
        for index, target in enumerate(targets):
            leaves = list(excluded)
            if surviving:
                final = group["individual"][index]
                require(tuple(final["target"]) == target
                        and len(final["refinements"]) == len(surviving),
                        f"missing or misidentified refinement for {target}")
                for parent, refinement in zip(surviving, final["refinements"], strict=True):
                    require(refinement["parent"] == parent and not refinement["residual"],
                            f"unresolved or mismatched path at {target}, {parent}: {refinement}")
                    children = list(excluded_tiles(refinement["excluded"], "individual", 1))
                    cover(children, parent, f"target {target}, parent {parent}")
                    leaves.extend(children)
            cover(leaves, root, f"target {target}")
            cover([reflect(tile) for tile in leaves], root, f"reflected target {target}")
            expanded.update((target[:2], reflect(target)[:2]))
    require(seen == expected_targets, f"missing targets {sorted(expected_targets - seen)}")
    require(len(expanded) == 718 and digest(sorted(expanded)) == TARGET_SHA,
            "reflected target set differs from the pinned 718 cells")
    require(sum(area.values()) == len(expected_targets)*SIZE**2, "total area differs")
    if stats is not None:
        for test in (*FLOW_TESTS, INHERITED):
            count = sum(scope[test] for scope in scope_counts.values())
            require(count == stats[test], f"terminal {test}: trace {count}, original {stats[test]}")
    return {
        "representative_targets": len(seen),
        "reflected_targets_included": len(expanded),
        "terminal_leaves_by_scope_and_predicate": scope_counts,
        "recorded_unit_squares_by_scope_and_predicate": scope_areas,
        "representative_leaf_incidences_by_predicate": incidence,
        "representative_unit_squares_by_predicate": area,
        "full_unit_squares": 2*sum(area.values()),
        "smallest_strict_gap_floor_2pow40_by_predicate": minimum,
        "groups": len(trace["groups"]),
        "group_survivors": sum(len(group["surviving"]) for group in trace["groups"]),
        "trace_sha256": digest(trace),
    }


def instrument(search_class):
    class RecordingSearch(search_class):
        def group(self, records):
            self.leaves = []
            self.start_tiles = tuple(product(range(0, self.size, START), repeat=2))
            # The pinned run_group passes width 128. Replace its whole root
            # traversal by entering the same visit method at width 64.
            residual = self.run_group(records, MINIMUM_WIDTH)
            return self.leaves, residual

        def visit(self, target, projection, tile, box, context, reference, minimum_width, residual):
            if tile[2] == 128:
                tile = (*tile[:2], START)
            super().visit(target, projection, tile, box, context, reference, minimum_width, residual)

        def record_gap(self, kind, gap):
            require(self.trigger is None and kind in FLOW_TESTS and gap > 0,
                    f"unexpected source predicate {kind} or gap {gap}")
            super().record_gap(kind, gap)
            self.trigger = kind, tuple(map(int, gap.lower().man_exp()))

        def check(self, reference, target_projection, tile, box, context):
            self.trigger = None
            narrowed = super().check(reference, target_projection, tile, box, context)
            require((narrowed is None) == (self.trigger is not None),
                    f"unrecorded or spurious source exclusion at reference tile {tile}")
            if self.trigger is not None:
                kind, gap = self.trigger
                self.leaves.append([tile, kind, gap])
            return narrowed

        def refine_parent(self, cell, ticks, tile, group_ticks):
            self.leaves = []
            count_before = self.statistics[INHERITED]
            final = self.finish_cell(cell, ticks, [(tile, group_ticks)])
            increment = self.statistics[INHERITED]-count_before
            if increment:
                require(increment == 1 and not self.leaves and not final,
                        f"ambiguous inherited exclusion at target {cell}, reference {tile}")
                original = self.unpack_box(ticks)
                inherited = self.unpack_box(group_ticks)
                for a, b in zip(original, inherited, strict=True):
                    if not a.overlaps(b):
                        gap = max((a.lower()-b.upper()).lower(), (b.lower()-a.upper()).lower())
                        require(gap > 0, f"nonpositive inherited separation at {cell}, {tile}")
                        self.leaves.append([tile, INHERITED, tuple(map(int, gap.man_exp()))])
                        break
                require(self.leaves, f"source counted an inherited exclusion without disjoint axes at {cell}, {tile}")
            return {"parent": tile, "excluded": self.leaves, "residual": final}

    return RecordingSearch


def positive_control(free, refined, expected_targets):
    model = free["same"]["load_model"]()
    acb, arb = refined["acb"], refined["arb"]
    heights = tuple(acb.zeta_zero(n) for n in (48067, 35))
    require(all(z.real == arb(1)/2 for z in heights), "unexpected positive-control zero")
    flow = refined["GaugeFlow"](free)
    spectra = [flow.charged["phase_spectra"](model, model["phases"](z.imag)) for z in heights]
    root = refined["witness"](flow, *spectra, -.43761, 28.70821)
    require(root is not None, "published gauge-only positive control did not certify a root")
    slopes = [(model["theta"](square)-model["theta"](244))/(2*arb.pi())
              for square in (724, 804)]
    cells = []
    for z in heights:
        index = [(s*z.imag*SIZE).floor().unique_fmpz() for s in slopes]
        require(all(i is not None for i in index), "positive-control angle overlaps a grid seam")
        cells.append((*[int(i) % SIZE for i in index], 1))
    target, reference = cells
    require(target not in expected_targets and reflect(target) not in expected_targets,
            f"gauge-only positive control has target in the remainder at {target}")
    return {"target_zero": 48067, "reference_zero": 35,
            "target_cell": target, "reference_cell": reference, **root}


def record(candidate, expected_targets):
    source = ROOT/"ch39-newton-remainder-reference.py"
    pinned_bytes(source, SOURCE_SHA)
    original = runpy.run_path(str(source))
    upstream = ROOT/"ch39-free-torus-newton-cover.py"
    pinned_bytes(upstream, original["UPSTREAM"])
    up = runpy.run_path(str(upstream))
    records, ranks = original["read_candidate"](candidate, up["digest"], up["SIZE"])
    require(up["SIZE"] == SIZE and up["SCALE"] == SCALE, "source grid or scale differs")
    up["ctx"].prec, up["ctx"].threads = 160, 1
    grouped = defaultdict(list)
    for cell, ticks in records:
        grouped[cell[0]//4, cell[1]//4].append((cell, ticks))
    loaded = {}
    groups = []
    with patch.object(runpy, "run_path", up["source_loader"](loaded)):
        free = runpy.run_path(str(ROOT/"ch39-free-reference-chiral-gauge.py"))
        refined = runpy.run_path(str(ROOT/"ch39-refined-340-gauge.py"))
        search = instrument(original["Search"])(up, free, refined, ranks, LOCAL_BUDGET)
        control = positive_control(free, refined, expected_targets)
        for members in grouped.values():
            excluded, residual = search.group(members)
            group = {"targets": [cell for cell, _ in members], "excluded": excluded,
                     "surviving": [tile for tile, _ in residual], "individual": []}
            if residual:
                for cell, ticks in members:
                    refinements = [search.refine_parent(cell, ticks, tile, group_ticks)
                                   for tile, group_ticks in residual]
                    group["individual"].append({"target": cell, "refinements": refinements})
            groups.append(group)
    require(len(loaded) == 37 and up["digest"](sorted(loaded.items())) == up["SOURCE_SHA"],
            "loaded dependency set differs from the pinned search")
    trace = {"input_sha256": INPUT_SHA, "source_sha256": SOURCE_SHA, "groups": groups}
    return trace, control, search.statistics, search.minimum_gap, up["SOURCE_SHA"]


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("candidate", type=Path)
    output = parser.add_mutually_exclusive_group()
    output.add_argument("--write-trace", type=Path, help="Write terminal records to a new JSON file")
    output.add_argument("--verify-trace", type=Path, help="Audit saved records with integer arithmetic")
    args = parser.parse_args()
    raw = pinned_bytes(args.candidate, INPUT_SHA)
    expected = {tuple(tile) for tile, _, _ in json.loads(raw.splitlines()[-1])["remaining"]}
    require(len(expected) == 359, "expected 359 representative target cells")

    if args.verify_trace:
        result = audit(json.loads(args.verify_trace.read_bytes()), expected)
    else:
        if not __debug__:
            parser.error("The pinned replay requires Python assertions")
        trace, control, stats, source_gaps, dependencies = record(args.candidate, expected)
        if args.write_trace:
            with args.write_trace.open("xb") as output_file:
                output_file.write(compact(trace)+b"\n")
        result = audit(trace, expected, stats)
        gaps = result["smallest_strict_gap_floor_2pow40_by_predicate"]
        require({test: gaps[test] for test in FLOW_TESTS if test in gaps} == source_gaps,
                "audited strict flow margins differ from the original callbacks")
        result.update({"reference_start_width": START, "minimum_width": MINIMUM_WIDTH,
                       "local_budget": LOCAL_BUDGET, "runtime_checks": stats,
                       "dependencies_sha256": dependencies, "positive_control": control})
    print(compact(result).decode())


if __name__ == "__main__":
    main()
