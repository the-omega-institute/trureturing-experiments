"""Refine the published full-strength joint cover with local Arb feedback."""

from argparse import ArgumentParser
from collections import Counter
from contextlib import redirect_stdout
from fractions import Fraction
from functools import cache
from hashlib import sha256
from itertools import combinations, pairwise
import json
from pathlib import Path
import runpy
import sys
from unittest.mock import patch

ROOT = Path(__file__).resolve().parent
SOURCE = "ch39-global-all-strength-joint-torus.py"
SOURCE_SHA = "d4dc1a09c5a32522e231c45900cc629be3d89cb303c369140afeb352700da3eb"
INPUT_SHA = "f61059d98ea252fae5b8d04ff542773676ffc2401a4e8ba281d4f98401e3e061"
GEOMETRY_SHA = "f571719a27a472d097c33d48d6688fedb6b7cad000fe932175236980cb4a15f4"
GRID, FINE = 1024, 32768
TICKS = 10**12
FULL = (Fraction(0), Fraction(1))
FIRST = (268, 248, 4)


def encode(value):
    return json.dumps(value, sort_keys=True, separators=(",", ":"), allow_nan=False)


def digest(value):
    return sha256(encode(value).encode("ascii")).hexdigest()


def emit(value):
    print(encode(value))


def rectangle_area(rectangles):
    return sum((b-a)*(d-c) for a, b, c, d in rectangles)


def cover_area(units):
    return str(Fraction(2*units, FINE**2))


def read_cover(path):
    raw = path.read_bytes()
    assert sha256(raw).hexdigest() == INPUT_SHA, "unexpected parent replay bytes"
    report = json.loads(raw.splitlines()[-1])
    rows = report["remaining"]
    assert report["schema"] == "ch39-global-all-strength-joint-torus-v1"
    assert report["remaining_sha256"] == digest(rows) == GEOMETRY_SHA
    assert tuple(map(Fraction, report["strength"])) == FULL
    assert (report["angle_denominator"], report["rectangle_denominator"]) == (GRID, FINE)
    assert (len(rows), sum(len(row["target_closed_rectangles"]) for row in rows),
            sum(len(row["reference_parameter_branches"]) for row in rows)) == (120, 247, 24054)
    assert len({tuple(row["target"]) for row in rows}) == len(rows)
    unit = FINE//GRID
    for row in rows:
        i, j, width = row["target"]
        assert width == 4 and i % width == j % width == 0
        assert 0 <= i < i+width <= GRID//2 and 0 <= j < j+width <= GRID
        rects = row["target_closed_rectangles"]
        assert rects and all(i*unit <= a < b <= (i+width)*unit
                             and j*unit <= c < d <= (j+width)*unit for a, b, c, d in rects)
        assert all(max(a, e) >= min(b, f) or max(c, g) >= min(d, h)
                   for (a, b, c, d), (e, f, g, h) in combinations(rects, 2))
        refs = row["reference_parameter_branches"]
        assert refs and len({tuple(ref) for ref, _ in refs}) == len(refs)
        for (u, v, side), box in refs:
            assert side == 64 and u % side == v % side == 0
            assert 0 <= u < u+side <= GRID and 0 <= v < v+side <= GRID
            assert len(box) == 2 and all(type(lo) is type(hi) is int and lo <= hi
                                         for lo, hi in box)
    target_units = sum(rectangle_area(row["target_closed_rectangles"]) for row in rows)
    assert cover_area(target_units) == report["target_area_upper"] == "115815/33554432"
    pair_units = sum(rectangle_area(row["target_closed_rectangles"])
                     *sum(ref[2]**2 for ref, _ in row["reference_parameter_branches"])
                     for row in rows)
    assert str(Fraction(2*pair_units, FINE**2*GRID**2)) == report["angle_pair_area_upper"]
    return report, sorted(rows, key=lambda row: (len(row["reference_parameter_branches"]),
                                                row["target"]))


def local_gauge(upstream, pins):
    # The parent class supplies the spectral score and necessary-image check.
    # The local feedback tube uses only inherited boxes, so no strip archive is needed.
    from flint import arb, ctx

    source = upstream["source"]
    spectral = source("free-torus-newton-cover")
    loaded = {}
    with patch.object(runpy, "run_path", spectral["source_loader"](loaded)):
        free, refined, light, homotopy, flavour = [
            source(name) for name in ("free-reference-chiral-gauge", "refined-340-gauge",
                                      "light-yukawa-magnetic-targets",
                                      "light-yukawa-full-magnetic-rectangles",
                                      "flavour-symmetry-gap")]
        model = free["same"]["load_model"]()
        bands = free["tower"]["rank_bounds"](model)
    assert all(pins.get(name) == value for name, value in loaded.items())
    ctx.prec, ctx.threads = 160, 1
    assert homotopy["STEPS"] == 512
    ball = upstream["ball"]

    class LocalGauge(upstream["Gauge"]):
        def __init__(self):
            self.flow = spectral["flow_with_sensitivities"](refined, free)
            homotopy["check_inputs"](self.flow, light, flavour["ckm"])
            self.bands, _ = spectral["spectral_tools"](free, model, bands, self.flow.weights)
            self.all_logs = light["bands_as_logs"](bands, free["CHARGES"])
            self.mass_bands = spectral["mass_bands"]
            self.bounds = light["outward_bounds"]
            self.dot = refined["dot"]
            jac, _ = self.flow.enclosure(self.logs((255, 767, 1)), self.logs((512, 0, 1)),
                                         -arb(2)/5, arb(28), 64)
            transform = refined["preconditioner"](jac)
            assert transform is not None
            self.rows = self.transform(transform, self.flow.rows)
            self.weights = self.transform(transform, self.flow.weights)
            _, self.direct_projection = spectral["spectral_tools"](free, model, bands, self.weights)
            self.pure = source("newton-remainder-reference")["tight_flow"](refined, free, arb)
            self.pure.rows, self.pure.weights = self.rows, self.weights
            self.direct_support = self.pure.reference_support(model, bands)
            self.minimum_inverse = None

        @cache
        def pure_context_at(self, target, reference, box):
            w, length = tuple(ball(*p).intersection(v)
                              for p, v in zip(box, self.flow.window, strict=True))
            point = w.upper(), length.mid()
            tar, ref = self.logs(target), self.logs(reference)
            jac, responses = self.pure.enclosure(tar, ref, w, length, 64)
            offset = spectral["taylor_offset"](self.pure, tar, ref, point, responses, self.dot)
            return (w, length), point, jac, offset

        def test(self, target, reference, box, interval):
            w_l, point, jac, offset = self.pure_context_at(target, reference,
                                                           tuple(map(tuple, box)))
            strength = upstream["strength_ball"](interval)
            _, signed, floor = homotopy["normalized_feedback"](
                self.pure, light, self.logs(target), self.logs(reference), w_l, self.rows, strength)
            self.minimum_inverse = floor if self.minimum_inverse is None else min(
                self.minimum_inverse, floor)
            local = [a+strength*b for a, b in zip(offset, signed, strict=True)]
            narrower, proof = self.check(target, reference, box, (point, jac, local))
            return narrower, {"normalized_projection_e12": self.bounds(signed),
                              "minimum_inverse_alpha_lower_e12": floor, **proof}

    return LocalGauge(), dict(sorted({**upstream["SOURCES"], **loaded}.items()))


def parameter_hull(refs):
    return [[min(box[axis][0] for _, box in refs),
             max(box[axis][1] for _, box in refs)] for axis in range(2)]


def in_box(inner, outer):
    return all(c <= a <= b <= d for (a, b), (c, d) in zip(inner, outer, strict=True))


def covers_strength(leaves):
    """The half-open interiors partition [0,1]; each leaf is used closed."""
    cursor = Fraction(0)
    for lo, hi in sorted(leaves):
        assert lo == cursor < hi
        cursor = hi
    assert cursor == 1


class Refiner:
    def __init__(self, gauge, slabs, emit_trace):
        self.gauge = gauge
        self.slabs = slabs
        self.trace = emit_trace
        self.counts = Counter()
        self.gap = None

    def test(self, target, ref, box, interval, method):
        result, proof = self.gauge.test(target, ref, box, interval)
        self.counts[method] += 1
        if result is None:
            gap = proof["gap_e12"]
            assert gap > 0
            self.gap = gap if self.gap is None else min(self.gap, gap)
        else:
            assert in_box(result, box)
        self.trace({"target": target, "reference": ref, "strength": list(map(str, interval)),
                    "input_e12": box, "output_e12": result, "method": method, **proof})
        return result

    def refine(self, row):
        target = tuple(row["target"])
        pending = []
        inherited = row["reference_parameter_branches"]
        root = (0, 0, GRID)
        hull = parameter_hull(inherited)
        contracted = self.test(target, root, hull, FULL, "parameter-hull")
        if contracted is None:
            return None
        for interval in self.slabs:
            narrowed = contracted if interval == FULL else self.test(
                target, root, contracted, interval, "parameter-hull-slab")
            if narrowed is None:
                continue
            strength = list(map(str, interval))
            for ref, old_box in inherited:
                box = [[max(lo, a), min(hi, b)] for (lo, hi), (a, b)
                       in zip(old_box, narrowed, strict=True)]
                gap = max(lo-hi for lo, hi in box)
                if gap > 0:
                    self.counts["inherited-intersection"] += 1
                    self.gap = gap if self.gap is None else min(self.gap, gap)
                    self.trace({"target": target, "reference": ref, "strength": strength,
                                "input_e12": old_box, "output_e12": None, "gap_e12": gap,
                                "method": "inherited-intersection"})
                    continue
                assert in_box(box, old_box)
                if box != old_box:
                    self.counts["inherited-contractions"] += 1
                pending.append([ref, box, strength])
        if pending:
            return {**row, "reference_parameter_branches": pending}
        return None


def untouched(row):
    return {**row, "reference_parameter_branches": [
        [ref, box, ["0", "1"]] for ref, box in row["reference_parameter_branches"]]}


def summarize(parent, remaining, excluded, first, refiner, pins, args):
    units = sum(rectangle_area(row["target_closed_rectangles"]) for row in remaining)
    old = Fraction(parent["target_area_upper"])
    new = Fraction(cover_area(units))
    excluded_units = sum(rectangle_area(rects) for _, rects in excluded)
    assert old-new == Fraction(2*excluded_units, FINE**2) > 0
    pair_units = 0
    reference_branches = 0
    time_pair_units = Fraction(0)
    for row in remaining:
        area = rectangle_area(row["target_closed_rectangles"])
        refs = {tuple(ref) for ref, _, _ in row["reference_parameter_branches"]}
        reference_branches += len(refs)
        pair_units += area*sum(ref[2]**2 for ref in refs)
        time_pair_units += area*sum(ref[2]**2*(Fraction(hi)-Fraction(lo))
                                    for ref, _, (lo, hi) in row["reference_parameter_branches"])
    return dict(schema="ch39-all-strength-refined-joint-cells-v1",
                input_sha256=INPUT_SHA, parent_geometry_sha256=GEOMETRY_SHA,
                source_sha256={SOURCE: SOURCE_SHA, **pins}, strength=["0", "1"],
                strength_parts=args.strength_parts, target_limit=args.targets, first_target=first,
                angle_denominator=GRID, rectangle_denominator=FINE,
                parameter_denominator=TICKS, excluded_targets=excluded,
                target_area_upper=str(new), target_area_removed=str(old-new),
                angle_pair_area_upper=str(Fraction(2*pair_units, FINE**2*GRID**2)),
                angle_pair_strength_measure_upper=str(2*time_pair_units/(FINE**2*GRID**2)),
                representative_target_leaves=len(remaining),
                representative_closed_rectangles=sum(len(r["target_closed_rectangles"])
                                                     for r in remaining),
                representative_reference_branches=reference_branches,
                representative_reference_strength_branches=sum(
                    len(r["reference_parameter_branches"]) for r in remaining),
                minimum_inverse_alpha_lower_e12=refiner.gauge.minimum_inverse,
                minimum_exclusion_gap_e12=refiner.gap, checks=dict(refiner.counts),
                remaining_sha256=digest(remaining), remaining=remaining)


def main():
    if not __debug__:
        raise SystemExit("Replay requires Python assertions")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("cover", type=Path, nargs="?", default=Path("all-strengths-final.jsonl"))
    parser.add_argument("--targets", type=int, default=1,
                        help="number of lowest-branch target cells to test")
    parser.add_argument("--strength-parts", type=int, default=1,
                        help="equal closed slabs used after the full-strength target test")
    args = parser.parse_args()
    parent, rows = read_cover(args.cover)
    if not 1 <= args.targets <= len(rows) or args.strength_parts < 1:
        parser.error("require 1 <= targets <= 120 and positive strength parts")
    assert tuple(rows[0]["target"]) == FIRST
    assert len(rows[0]["reference_parameter_branches"]) == 43
    source = ROOT/SOURCE
    assert sha256(source.read_bytes()).hexdigest() == SOURCE_SHA
    # Keep diagnostic text from the public loaders outside the JSONL stream.
    with redirect_stdout(sys.stderr):
        upstream = runpy.run_path(str(source))
        gauge, pins = local_gauge(upstream, parent["source_sha256"])
    slabs = tuple(pairwise(Fraction(i, args.strength_parts)
                           for i in range(args.strength_parts+1)))
    covers_strength(slabs)
    refiner = Refiner(gauge, slabs, emit)
    remaining, excluded = [], []
    first = None
    for index, row in enumerate(rows):
        if index < args.targets:
            candidate = refiner.refine(row)
        else:
            candidate = untouched(row)
        if candidate is None:
            excluded.append([row["target"], row["target_closed_rectangles"]])
        else:
            remaining.append(candidate)
        if index == 0:
            assert candidate is None, "the first whole-cell exclusion did not replay"
            first = {"target": row["target"], "inherited_branches": 43,
                     "closed_rectangles": row["target_closed_rectangles"],
                     "minimum_exclusion_gap_e12": refiner.gap,
                     "checks": dict(refiner.counts)}
    remaining.sort(key=lambda row: row["target"])
    emit(summarize(parent, remaining, excluded, first, refiner, pins, args))


if __name__ == "__main__":
    main()
