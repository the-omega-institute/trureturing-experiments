"""Rebuild the exact overlap of the e7f5d941 gauge remainder and the depth-three mask."""

from argparse import ArgumentParser
from collections import defaultdict
from contextlib import redirect_stdout
from fractions import Fraction
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
import runpy
import sys

ROOT = Path(__file__).resolve().parent
FINE, GRID, DEPTH3 = 32768, 1024, 8192
SOURCE_SHA = "d4dc1a09c5a32522e231c45900cc629be3d89cb303c369140afeb352700da3eb"
REMAINDER_SHA = "f571719a27a472d097c33d48d6688fedb6b7cad000fe932175236980cb4a15f4"
MASK_SHA = "e378ecff967ba74329ca95277b8393a012e8627a25a1c99444332f6d9a2c62b4"


def rectangle_area(rectangles):
    return sum((b-a)*(d-c) for a, b, c, d in rectangles)


def area(units):
    return str(Fraction(2*units, FINE**2))


def overlap(left, right):
    a, b, c, d = left
    e, f, g, h = right
    box = (max(a, e), min(b, f), max(c, g), min(d, h))
    return box if box[0] < box[1] and box[2] < box[3] else None


def grouped_rectangles(rows, side):
    groups = defaultdict(list)
    for row in rows:
        i, j, _ = row["target"]
        groups[(i//side*side, j//side*side, side)].extend(
            map(tuple, row["target_closed_rectangles"]))
    return groups


def audit_geometry(args):
    path = ROOT / "ch39-global-all-strength-joint-torus.py"
    assert sha256(path.read_bytes()).hexdigest() == SOURCE_SHA
    source = runpy.run_path(str(path))
    from flint import ctx

    ctx.prec, ctx.threads = 160, 1
    joint = source["source"]("light-feedback-joint-cover")
    final = json.loads(args.final.read_bytes().splitlines()[-1])
    assert joint["digest"](final["remaining"]) == final["remaining_sha256"] == REMAINDER_SHA
    assert final["magnetic_excluded"] == 0
    for name, value in {
        "strength": ["0", "1"], "rectangle_denominator": FINE, "angle_denominator": GRID,
        "steps": 96, "target_width": 8, "deep_target_width": 4, "reference_width": 64,
        "local_width": 64, "tube_budget": 16,
    }.items():
        assert final[name] == value, name
    original_units = sum(map(rectangle_area, grouped_rectangles(final["remaining"], 8).values()))
    assert area(original_units) == final["target_area_upper"] == "115815/33554432"

    slab, branches, masked, _ = source["load_inputs"](args, joint)
    old, magnetic = joint["old_and_magnetic"](args.magnetic)
    six = joint["six_rectangles"](args.six, magnetic[3])
    four = {joint["square"](*tile) for tile in source["FOUR"]}
    fixed = old | magnetic[0] | magnetic[2] | six | four | {joint["reflect"](r) for r in four}
    plain = joint["masks_for_targets"](masked, fixed)
    affected = sorted((8*i, 8*j, 8) for i, j in masked if masked[i, j] != plain[i, j])

    gauge = source["Gauge"](slab, args.strength, args.steps)
    part = source["Partition"](gauge, joint, plain, args)
    for tile in affected:
        start = len(part.target_leaves)
        part.target(tile, branches[tile])
        part.audit(part.target_leaves[start:], tile)
    rows = []
    for row in part.remaining:
        leaves = part.refine_target_children(row["target"], row["reference_parameter_branches"], rows)
        part.audit(leaves, row["target"])

    rebuilt_masked = []
    part.masks = masked
    for row in rows:
        rects = part.closed_remainder(row["target"])
        if rects:
            rebuilt_masked.append(dict(row, target_closed_rectangles=rects))
    expected = [row for row in final["remaining"]
                if tuple(x//8*8 for x in row["target"][:2]) + (8,) in affected]
    assert joint["encode"](sorted(rebuilt_masked, key=lambda row: row["target"])) == joint["encode"](expected)

    by_parent = grouped_rectangles(rows, 8)
    raw = joint["pinned"](args.refined, MASK_SHA)
    leaves = []
    for line in raw.splitlines()[1:-1]:
        i, j, side, index, gap, method = json.loads(line)["box"]
        if index != 2:
            continue
        leaf = joint["square"](i, j, side, DEPTH3)
        parent = (i//64*8, j//64*8, 8)
        pieces = sorted(piece for room in by_parent[parent] if (piece := overlap(leaf, room)))
        if pieces:
            assert rectangle_area(pieces) == (4*side)**2
            leaves.append({"leaf": [i, j, side], "rectangles": pieces,
                           "old_method": method, "old_margin_e12": gap})

    by_parent_masked = grouped_rectangles(rebuilt_masked, 8)
    units = rectangle_area(rect for leaf in leaves for rect in leaf["rectangles"])
    assert units == sum(rectangle_area(by_parent[tile])-rectangle_area(by_parent_masked[tile])
                        for tile in affected)
    return source, {
        "affected_parents": affected,
        "replayed_gauge_tiles": [row["target"] for row in rows],
        "necessary_leaves": leaves,
        "intersection_area": area(units),
        "unmasked_target_area": str(Fraction(final["target_area_upper"])+Fraction(area(units))),
        "original_target_area": final["target_area_upper"],
        "original_remainder_sha256": REMAINDER_SHA,
    }


class PositiveSpace:
    """A fixed 516-column trial space with a small Schur block."""

    def __init__(self, implementation, kernel, center, radius):
        from flint import acb_mat, arb
        import numpy as np

        self.kernel, self.center = kernel, center
        self.as_arb = implementation["as_arb"]
        self.norm = implementation["norm_upper"]
        self.error = self.as_arb(Fraction(1, 10**9))
        a, b = center
        values, vectors = np.linalg.eigh(kernel.numeric_matrix(a, b))
        if len(values) != 1036 or not np.isfinite(vectors).all():
            raise ValueError("invalid subspace proposal")

        # NumPy only picks columns, the size of the small block, and a
        # dyadic comparison diagonal. All three are verified below.
        variation = kernel.variation(radius, radius)
        low_count = max(1, int(np.count_nonzero(values[520:] < max(0.095, 3.5*float(variation)))))
        low_count = min(low_count, 80)
        trial = acb_mat(vectors[:, 520:].tolist())
        adjoint = trial.conjugate().transpose()
        self.metric = self.norm(adjoint*trial)
        compressed = adjoint*(kernel.matrix(a, b)*trial)
        diagonal = [arb(float(value)) for value in values[520:]]
        self.low = acb_mat([[compressed[i, j] for j in range(low_count)]
                            for i in range(low_count)])
        for i, value in enumerate(diagonal):
            compressed[i, i] -= value
        self.residual = self.norm(compressed)
        self.high = min(diagonal[low_count:])
        low_columns = acb_mat(vectors[:, 520:520+low_count].tolist())
        low_adjoint = low_columns.conjugate().transpose()
        diff_a, _ = kernel.changes(a, b, Fraction(1), Fraction(0), low_columns)
        diff_b, _ = kernel.changes(a, b, Fraction(0), Fraction(1), low_columns)
        self.low_a, self.low_b = low_adjoint*diff_a, low_adjoint*diff_b
        if not self.high > 0:
            return

        high_columns = acb_mat(vectors[:, 520+low_count:].tolist())
        weighted_adjoint = high_columns.conjugate().transpose()
        for i, value in enumerate(diagonal[low_count:]):
            scale = 1/value.sqrt()
            for j in range(weighted_adjoint.ncols()):
                weighted_adjoint[i, j] *= scale
        cross_a = weighted_adjoint*diff_a
        cross_b = weighted_adjoint*diff_b
        adj_a = cross_a.conjugate().transpose()
        adj_b = cross_b.conjugate().transpose()
        mixed = adj_a*cross_b
        self.derivative_gram = (adj_a*cross_a, mixed+mixed.conjugate().transpose(),
                                adj_b*cross_b)

        # Each Taylor remainder lies between plus and minus a diagonal
        # matrix of edge row sums. Compress its three quadratic coefficients.
        self.edge_weights = [[0]*kernel.n for _ in range(3)]
        for i, j, _, p, q in kernel.links:
            for weights, value in zip(self.edge_weights, (p*p, 2*p*q, q*q), strict=True):
                for k in range(4):
                    weights[i+k] += value
                    weights[j+k] += value
        self.weighted_remainders = []
        for weights in self.edge_weights:
            weighted_low = acb_mat([[low_columns[i, j]*value for j in range(low_count)]
                                    for i, value in enumerate(weights)])
            self.weighted_remainders.append(low_adjoint*weighted_low)
        self.round_gap = implementation["round_gap"]
        self.vertices = {}
        self.edge_weights = list(zip(*(weights[::4] for weights in self.edge_weights), strict=True))

    def evaluate_vertex(self, dx, dy):
        key = dx, dy
        if key in self.vertices:
            return self.vertices[key]

        scale = self.kernel.tau**2/2
        du, dv = int(32*dx), int(32*dy)
        assert (Fraction(du, 32), Fraction(dv, 32)) == key
        row_bound = max(a*du*du+b*du*dv+c*dv*dv for a, b, c in self.edge_weights)
        weight = (scale*row_bound/32**2).upper()
        x, y = self.as_arb(dx), self.as_arb(dy)
        compression = self.low+self.low_a*x+self.low_b*y
        low = min((compression[i, i].real
                   - sum(abs(compression[i, j]) for j in range(compression.ncols()) if i != j)
                   ).lower() for i in range(compression.nrows()))
        if not low > 0:
            self.vertices[key] = None
            return None

        xx, xy, yy = x*x, x*y, y*y
        gram_a, gram_ab, gram_b = self.derivative_gram
        weight_a, weight_ab, weight_b = self.weighted_remainders
        action = self.norm(gram_a*xx+gram_ab*xy+gram_b*yy).sqrt().upper()
        remainder = self.norm((weight_a*xx+weight_ab*xy+weight_b*yy)*scale)
        self.vertices[key] = low, weight, action, remainder
        return self.vertices[key]

    def certify(self, box):
        a, b = self.center
        x0, x1, y0, y1 = (Fraction(v, FINE//GRID) for v in box)
        offsets = list(product((x0-a, x1-a), (y0-b, y1-b)))
        # variation() is centered. Use the smallest centered rectangle
        # containing all four endpoints to bound the high block.
        u = max(abs(x0-a), abs(x1-a))
        v = max(abs(y0-b), abs(y1-b))
        shift = self.residual + self.metric*(self.kernel.variation(u, v) + self.error)
        if not self.high > shift:
            return 0
        factor = (1-shift/self.high).lower()
        vertices = []
        for dx, dy in offsets:
            proof = self.evaluate_vertex(dx, dy)
            if proof is None:
                return 0
            vertices.append(proof)
        maximum_weight = max(weight for _, weight, _, _ in vertices)
        lower = None
        for low, _, action, low_remainder in vertices:
            cross = ((self.residual+self.metric*self.error)/self.high.sqrt()+action
                     + (self.metric*maximum_weight*low_remainder/self.high).sqrt())
            # The action and square root of the low remainder are norms
            # of linear maps of the offset. The Schur lower bound is concave.
            gap = (low-low_remainder-self.metric*self.error-cross**2/factor).lower()
            lower = gap if lower is None else min(lower, gap)
        return self.round_gap(lower)


def magnetic_replay(source, geometry, args):
    from flint import ctx

    ctx.prec, ctx.threads = 128, 1
    implementation = source["source"]("newton-remainder-magnetic")
    kernel = implementation["Kernel"](implementation["prepare"]())
    leaves = geometry["necessary_leaves"]
    ranked = sorted(leaves, key=lambda row: (-rectangle_area(row["rectangles"]),
                                            -row["old_margin_e12"], row["leaf"]))
    certified = set()
    removed = 0
    certificates = []
    for proposal in ranked:
        i, j, side = proposal["leaf"]
        if (i, j, side) in certified:
            continue
        if len(certificates) >= args.anchors:
            break
        center = (Fraction(2*i+side, 16), Fraction(2*j+side, 16))
        trial = PositiveSpace(implementation, kernel, center, Fraction(side, 16))
        anchor = {"proposal_leaf": [i, j, side],
                  "center_in_1024_units": [str(t) for t in center],
                  "low_dimension": trial.low.nrows()}
        boxes = []
        for record in ranked:
            x, y, width = record["leaf"]
            key = (x, y, width)
            if key in certified:
                continue
            # Nearby closed leaves may use the same verified trial space.
            if max(abs(2*x+width-2*i-side)+width,
                   abs(2*y+width-2*j-side)+width) > 3*side:
                continue
            rectangle = (4*x, 4*(x+width), 4*y, 4*(y+width))
            if margin := trial.certify(rectangle):
                boxes.append({"leaf": record["leaf"], "schur_margin_e12": margin})
                certified.add(key)
                removed += rectangle_area(record["rectangles"])
        certificates.append(dict(anchor, certified=boxes))
        print(f"Arb anchor {(i, j, side)}: {len(boxes)} closed leaves, area {area(removed)}",
              file=sys.stderr, flush=True)
    residual = [row for row in leaves if tuple(row["leaf"]) not in certified]
    remaining_units = sum(rectangle_area(row["rectangles"]) for row in residual)
    assert area(removed+remaining_units) == geometry["intersection_area"]
    return {"certificates": certificates, "certified_representative_leaves": len(certified),
            "remaining_binary64_leaves": residual, "independently_excluded_area": area(removed),
            "remaining_binary64_area": area(remaining_units), "independent_target_area_upper":
                str(Fraction(geometry["original_target_area"])+Fraction(area(remaining_units)))}


def main():
    if not __debug__:
        raise SystemExit("Replay requires Python assertions")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--final", required=True, type=Path)
    parser.add_argument("--cover", required=True, type=Path)
    parser.add_argument("--collar", required=True, type=Path)
    parser.add_argument("--magnetic", required=True, type=Path)
    parser.add_argument("--six", required=True, type=Path)
    parser.add_argument("--refined", required=True, type=Path)
    parser.add_argument("--audit-only", action="store_true")
    parser.add_argument("--anchors", type=int, default=32, help="limit the number of trial spaces")
    args = parser.parse_args()
    if args.anchors < 1:
        parser.error("--anchors must be positive")
    args.strength = [Fraction(0), Fraction(1)]
    args.steps, args.target_width, args.deep_target_width = 96, 8, 4
    args.reference_width, args.local_width, args.tube_budget = 64, 64, 16
    with redirect_stdout(sys.stderr):
        source, geometry = audit_geometry(args)
        if not args.audit_only:
            geometry.update(magnetic_replay(source, geometry, args))
    print(json.dumps(geometry, sort_keys=True, separators=(",", ":"), allow_nan=False))


if __name__ == "__main__":
    main()
