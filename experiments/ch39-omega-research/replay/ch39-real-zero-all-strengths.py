"""Certify the nine actual magnetic lookups on the entire feedback interval."""

from argparse import ArgumentParser
from collections import Counter
from contextlib import redirect_stdout
from hashlib import sha256
from itertools import pairwise
from pathlib import Path
import json
import runpy
import sys

ROOT = Path(__file__).resolve().parent
NUMBERS = (1809, 7270, 9207, 38678, 40986, 48147, 53668, 61817, 76784)
PINS = {
    "real-zero-full-feedback": "7a142d2b858543a0e1a562b981a2bb7067c3fa22fe97ffd85cf4e72dc5bcb731",
    "light-yukawa-full-magnetic-rectangles": "bc4cf51fffac80a062daf363561473ba775498501b47d489771d5343cc81a250",
    "light-feedback-joint-cover": "6c6e8f77580e9377140e115cbf2bfdf507ff0ad04d01580e227f18c07df8129a",
    "flavour-symmetry-gap": "bfc33ba61b9a55088cdb2018405986e2f63d34ba9969fd3f66289afdff4f6990",
    "high-branch-light-yukawa": "5c3bc910f85d29d631f729fbb98fc3461c9215782d929e895f94757d880470a0",
}
COARSE_SHA = "4dbdd444f9d9bd9e70f1ad99a63b422658836169e4e8ba0f575e5a7d948ac571"
TICKS = 10**12
STRENGTH_GRID = 64
REF = (0, 0, 1024)
IDENTITY = ((1, 0), (0, 1))


def read_pinned(path, expected):
    raw = path.read_bytes()
    actual = sha256(raw).hexdigest()
    if actual != expected:
        raise ValueError(f"{path}: expected SHA-256 {expected}, got {actual}")
    return raw


def load(name, expected):
    path = ROOT / f"ch39-{name}.py"
    read_pinned(path, expected)
    return runpy.run_path(str(path))


def magnetic_inputs(directory, table):
    if table is not None:
        return table, None
    complete = directory/"magnetic.jsonl"
    if complete.is_file():
        return complete, None
    return directory/"magnetic-prefix64.jsonl", directory/"full-magnetic-index"


def intersection(left, right):
    return [[max(a, c), min(b, d)] for (a, b), (c, d) in zip(left, right, strict=True)]


def separation(left, right):
    gaps = [max(a-d, c-b) for (a, b), (c, d) in zip(left, right, strict=True)]
    axis = max(range(len(gaps)), key=gaps.__getitem__)
    return [axis, gaps[axis]] if gaps[axis] > 0 else None


def boxes_for_children(tile, strength, split, axis):
    if axis == "reference":
        return [(child, strength) for child in split(tile)]
    lo, hi = strength
    midpoint = (lo+hi)//2
    assert lo < midpoint < hi
    return [(tile, (lo, midpoint)), (tile, (midpoint, hi))]


class Search:
    def __init__(self, direct, old, homotopy):
        self.direct = direct
        self.pure = old["ReferenceRefinement"](direct)
        self.coarse_flow = direct.refined["GaugeFlow"](direct.flow.free)
        self.homotopy = homotopy
        self.arb = old["arb"]
        self.bounds = homotopy["bounds"]
        self.window = self.bounds(self.pure.flow.window)
        self.global_score = self.pure.flow.reference_support(direct.model, direct.bounds)

    def balls(self, ticks):
        return tuple((self.arb(a)/TICKS).union(self.arb(b)/TICKS) for a, b in ticks)

    def context(self, target, reference, box, strength, previous_feedback=None):
        # Reuse the compensated PURE Jacobian and offset. The final return
        # from the fixed-strength helper is unused.
        point, jac, offset, terms, _ = self.pure.context(target, reference, box, local=False)
        if previous_feedback is not None:
            return point, jac, offset, terms, previous_feedback, None
        lo, hi = (self.arb(k)/STRENGTH_GRID for k in strength)
        t = lo.union(hi)
        normalized, projected, inverse_floor = self.homotopy["normalized_feedback"](
            self.pure.flow, self.direct.light, target, reference, box, self.pure.flow.rows, t,
        )
        feedback = [self.direct.refined["hull"](
            a*b for a in (lo, hi) for b in (z.lower(), z.upper())
        ) for z in projected]
        proof = {
            "normalized_e12": self.bounds(normalized),
            "normalized_projected_e12": self.bounds(projected),
            "strength_times_projected_e12": self.bounds(feedback),
            "inverse_coupling_floor_e12": inverse_floor,
        }
        return point, jac, offset, terms, feedback, proof

    def check(self, tile, input_box, target_score, reference, context):
        point, jac, offsets, terms, feedback, _ = context
        reference_score = self.global_score
        if tile != REF:
            reference_score = [wide.intersection(local) for wide, local in zip(
                reference_score, self.pure.projection.cell(*tile), strict=True)]
        box = self.balls(input_box)
        displacement = [p-m for p, m in zip(box, point, strict=True)]
        values = []
        for constant, target, score, response in zip(
                offsets, target_score, reference_score, terms, strict=True):
            values.append(constant+12*target+score+sum(
                derivative*(level-center)
                for levels, row in zip(reference, response, strict=True)
                for level, (derivative, center) in zip(levels, row, strict=True)
            ))
        values = [v+d for v, d in zip(values, feedback, strict=True)]
        residual = self.bounds(
            v+self.pure.dot(row, displacement) for v, row in zip(values, jac, strict=True)
        )
        gap = separation(residual, [[0, 0], [0, 0]])
        if gap:
            return None, {"residual_e12": residual, "residual_gap": gap}
        image, _ = self.direct.refined["newton"](box, point, values, jac, IDENTITY)
        image_bounds = self.bounds(image)
        gap = separation(input_box, image_bounds)
        if gap:
            return None, {"image_e12": image_bounds, "image_gap": gap}
        return intersection(input_box, image_bounds), {"image_e12": image_bounds}

    def run(self, target, score, ref_min, strength_min):
        split = self.pure.split
        nodes = []

        def cover(tile, strength, box, masses, inherited, parent):
            index = len(nodes)
            node = {"reference": tile, "strength": strength, "input_e12": box,
                    "parent": parent, "steps": []}
            nodes.append(node)
            local_masses = self.pure.masses(tile) if tile[2] <= 64 else masses
            context = inherited
            if tile == REF:
                t = self.arb(strength[0])/STRENGTH_GRID
                t = t.union(self.arb(strength[1])/STRENGTH_GRID)
                for _ in range(4):
                    _, coarse = self.homotopy["parameter_image"](
                        self.coarse_flow, self.direct.refined, self.direct.light, target,
                        local_masses, self.direct.support, self.balls(box), t,
                    )
                    image = coarse["all_strengths_image_e12"]
                    gap = separation(box, image)
                    step = {"image_e12": image, "coarse_flow": coarse}
                    if gap:
                        step["image_gap"] = gap
                    node["steps"].append(step)
                    box = None if gap else intersection(box, image)
                    if box is None:
                        break
            if context is not None:
                box, evidence = self.check(tile, box, score, local_masses, context)
                node["steps"].append(evidence)
            for _ in range(3 if tile == REF else 1):
                if box is None:
                    break
                previous_feedback = None
                if context is not None and tile != REF:
                    if tile[2] != ref_min and tile[2] not in (16, 64):
                        break
                    if tile[2] != ref_min:
                        previous_feedback = context[-2]
                context = self.context(
                    target, local_masses, self.balls(box), strength, previous_feedback,
                )
                box, evidence = self.check(tile, box, score, local_masses, context)
                if context[-1] is not None:
                    evidence["flow"] = context[-1]
                node["steps"].append(evidence)
            if box is None:
                node["status"] = "excluded"
                return
            node["remaining_e12"] = box
            lo, hi = strength
            if tile[2] > ref_min:
                axis = "reference"
            elif hi-lo > strength_min:
                axis = "strength"
            else:
                node["status"] = "unresolved"
                return
            node.update(status="split", axis=axis)
            for child, band in boxes_for_children(tile, strength, split, axis):
                # A fresh tube on each smaller t interval preserves its
                # dependence on the coupled orbit.
                if axis == "strength":
                    cover(child, band, box, local_masses, None, index)
                else:
                    cover(child, band, box, local_masses, context, index)

        cover(REF, (0, STRENGTH_GRID), self.window, self.direct.all_logs, None, None)
        return nodes


def audit(nodes, window, split):
    children = [[] for _ in nodes]
    for index, node in enumerate(nodes):
        if index:
            assert 0 <= node["parent"] < index
            children[node["parent"]].append(index)
        else:
            assert node["parent"] is None
            assert tuple(node["reference"]) == REF and tuple(node["strength"]) == (0, STRENGTH_GRID)
            assert node["input_e12"] == window
        remaining = node["input_e12"]
        for step in node["steps"]:
            assert remaining is not None
            if "residual_e12" in step:
                assert separation(step["residual_e12"], [[0, 0], [0, 0]]) == step["residual_gap"]
                remaining = None
            else:
                gap = separation(remaining, step["image_e12"])
                assert gap == step.get("image_gap")
                remaining = None if gap else intersection(remaining, step["image_e12"])
            if "flow" in step:
                assert step["flow"]["inverse_coupling_floor_e12"] > 3*TICKS
            if "coarse_flow" in step:
                assert step["coarse_flow"]["minimum_inverse_alpha_lower_e12"] > 3*TICKS
        assert (remaining is None) == (node["status"] == "excluded")
        assert remaining == node.get("remaining_e12")

    faces = Counter()
    volumes = Counter()
    gaps = []
    for index, node in enumerate(nodes):
        tile, strength = tuple(node["reference"]), tuple(node["strength"])
        if node["status"] == "split":
            expected = boxes_for_children(tile, strength, split, node["axis"])
            assert [(tuple(nodes[c]["reference"]), tuple(nodes[c]["strength"]))
                    for c in children[index]] == expected
            assert all(nodes[c]["input_e12"] == node["remaining_e12"] for c in children[index])
            continue
        assert not children[index]
        status = node["status"]
        volumes[status] += tile[2]**2 * (strength[1]-strength[0])
        if strength[0] == 0:
            faces["t0_"+status] += tile[2]**2
        if strength[1] == STRENGTH_GRID:
            faces["t1_"+status] += tile[2]**2
        i, j, width = tile
        for face, endpoint, boundary in (
            ("u0", i, 0), ("u1", i+width, REF[2]),
            ("v0", j, 0), ("v1", j+width, REF[2]),
        ):
            if endpoint == boundary:
                faces[face+"_"+status] += width * (strength[1]-strength[0])
        if status == "excluded":
            terminal = node["steps"][-1]
            gaps.append((terminal.get("residual_gap") or terminal["image_gap"])[1])
    assert sum(volumes.values()) == REF[2]**2*STRENGTH_GRID
    for face in ("t0", "t1"):
        assert faces[face+"_excluded"]+faces[face+"_unresolved"] == REF[2]**2
    for face in ("u0", "u1", "v0", "v1"):
        assert faces[face+"_excluded"]+faces[face+"_unresolved"] == REF[2]*STRENGTH_GRID
    return {"terminal_volume_units": volumes, "boundary_face_area_units": faces,
            "minimum_terminal_gap_e12": min(gaps) if gaps else None,
            "unresolved": [i for i, n in enumerate(nodes) if n["status"] == "unresolved"]}


def main():
    if not __debug__:
        raise SystemExit("Replay requires Python assertions")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--inputs", type=Path, default=Path("feedback-inputs"))
    parser.add_argument("--extension", type=Path)
    parser.add_argument("--magnetic-points", type=Path)
    parser.add_argument("--magnetic-table", type=Path)
    parser.add_argument("--ref-min", type=int, choices=(1, 2, 4, 8, 16, 32, 64), default=8)
    parser.add_argument("--strength-min", type=int, choices=(1, 2, 4, 8, 16, 32, 64), default=4)
    parser.add_argument("--number", action="append", type=int, choices=NUMBERS)
    args = parser.parse_args()

    old = load("real-zero-full-feedback", PINS["real-zero-full-feedback"])
    joint = load("light-feedback-joint-cover", PINS["light-feedback-joint-cover"])
    homotopy = load("light-yukawa-full-magnetic-rectangles", PINS["light-yukawa-full-magnetic-rectangles"])
    old["ctx"].prec, old["ctx"].threads = 160, 1
    read_pinned(args.inputs/"feedback-deep-1664.out", old["INPUTS"]["feedback-deep-1664.out"])
    archive, _ = joint["read_global"](args.inputs/"feedback-deep-1664.out")
    with redirect_stdout(sys.stderr):
        direct = old["Direct"](joint, archive)
    ckm = load("flavour-symmetry-gap", PINS["flavour-symmetry-gap"])["ckm"]
    read_pinned(ROOT/"ch39-high-branch-light-yukawa.py", PINS["high-branch-light-yukawa"])
    homotopy["check_inputs"](direct.flow, direct.light, ckm)
    search = Search(direct, old, homotopy)

    rows = list(map(json.loads, read_pinned(
        args.inputs/"finite-287-all-strengths.jsonl", COARSE_SHA).splitlines()))
    assert tuple(rows[-1]["remaining"]) == NUMBERS and rows[-1]["covered"] == 287
    assert len(rows[:-1]) == 287 and len({r["n"] for r in rows[:-1]}) == 287
    assert set(rows[-1]["remaining"]).isdisjoint(rows[-1]["excluded"])
    assert set(rows[-1]["remaining"]) | set(rows[-1]["excluded"]) == {r["n"] for r in rows[:-1]}

    zeros, codes = joint["read_heights"](args.extension or args.inputs/"extension.u96be")
    assert len(codes) == old["COUNT"] and all(a < b for a, b in pairwise(codes))
    slopes = zeros["arb_slopes"]()
    floors = zeros["integer_slope_floors"]()
    arb = old["arb"]
    assert all(arb(f)/2**96 < s < arb(f+1)/2**96 for f, s in zip(floors, slopes, strict=True))
    point = args.magnetic_points or args.inputs
    table, shards = magnetic_inputs(point, args.magnetic_table)
    points, _, _ = joint["point_indices"](point/"candidates.json", table, shards, full_rows=True)

    emit = lambda record: print(joint["encode"](record), flush=True)
    emit({"stage": "input", "source_sha256": PINS, "coarse_sha256": COARSE_SHA,
          "extension_sha256": joint["EXTENSION_SHA"], "strength_denominator": STRENGTH_GRID,
          "reference_denominator": REF[2], "parameter_window_e12": search.window,
          "ref_min": args.ref_min, "strength_min": args.strength_min})
    summaries = []
    for n in sorted(set(args.number or NUMBERS)):
        assert points[n]["I"] == 3
        height = zeros["height_ball"](codes[n-1])
        turns = [s*height for s in slopes]
        target, score = direct.target(turns, eigenvalues=True, weights=search.pure.flow.weights)
        nodes = search.run(target, score, args.ref_min, args.strength_min)
        stats = audit(nodes, search.window, search.pure.split)
        summary = dict(number=n, nodes=len(nodes), **stats)
        summaries.append(summary)
        emit({"stage": "target", "height_code": str(codes[n-1]), "magnetic": points[n],
              "target_log_mass_e12": [search.bounds(row) for row in target],
              "target_projection_e12": search.bounds(score), "summary": summary, "tree": nodes})

    strength = arb(0).union(1)
    control = homotopy["positive_control"](
        search.coarse_flow, direct.refined, direct.light, direct.model, strength,
    )
    emit({"stage": "complete", "targets": summaries, "positive_control": control,
          "unresolved": [s["number"] for s in summaries if s["unresolved"]]})
    if any(s["unresolved"] for s in summaries):
        raise SystemExit(1)


if __name__ == "__main__":
    main()
