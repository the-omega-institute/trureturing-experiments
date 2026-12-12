"""Rebuild the 14.332 East arithmetic with the Python standard library."""
from fractions import Fraction as F
from hashlib import sha256
from itertools import pairwise, product
import json
from pathlib import Path
from runpy import run_path
import sys

if not __debug__:
    raise RuntimeError("Run the replay with assertions enabled")

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parent / "14332-mixed-core")]
from core_floor import S, H, A, B, G, ZERO, SCALE, bracket, tile
from east_floor import C_PRE, EAST, PIVOT, retained_credit, signed_evaluator, tiny_evaluator, trace_lower

# Closed coordinates y, f, q, L. Interior cuts are the R275 and R278 inputs.
MIDDLE = (
    ".357 .359 .361 .363 .366",
    "0 .0001 .0003 .0006 .001 .0015 .002 .0025 .003",
    ".40 .41 .42 .43 .44 .45 .46 .47 .48",
    "0 .00025 .0005 .001 .002 .003 .004 .006 .008 .0105",
)
TINY = (".356 .385", "0 .008", ".48 .49", "0 .0005")
MODERATE = (".357 .366", "0 .003", ".48 .49", ".0005 .0105")
JOINT = (".36 .3601", ".005 .0051", ".35 .3502", "0 .0005")
# A node gives its axis, cut and two closed children.
TINY_CUTS = [0, "3/8", [1, "1/1000", None, [0, "183/500", [1, "3/500", [1, "1/250",
    [1, "1/500", None, [2, "97/200", [2, "193/400", None, None], None]], None], None],
    [1, "3/500", [1, "1/250", [0, "37/100", None, [1, "1/500", None, None]], None], None]]],
    [1, "3/10000", None, [1, "1/1000", None, [1, "1/250", [1, "1/500", None, None], None]]]]
MODERATE_CUTS = [1, "1/1000", None, [1, "1/500", [0, "361/1000", None, None],
                 [3, "1/500", [0, "361/1000", None, None], None]]]


def endpoints(axes):
    return tuple(tuple(map(F, axis.split())) for axis in axes)


def closed_box(axes):
    return tuple((axis[0], axis[-1]) for axis in endpoints(axes))


def split(box, axis, cut):
    lo, hi = box[axis]
    assert lo < cut < hi
    return box[:axis]+((lo, cut),)+box[axis+1:], box[:axis]+((cut, hi),)+box[axis+1:]


def cells(box, cuts):
    if cuts is None:
        yield box
        return
    axis, cut, left, right = cuts
    for child, subtree in zip(split(box, axis, F(cut)), (left, right), strict=True):
        yield from cells(child, subtree)


def ordered_part(box):
    (al, au), (bl, bu) = box
    if al > bu:
        return None
    return ((al, min(au, bu)), (max(bl, al), bu))


def certify(box, mode, target, depth_limit):
    flat = sum(box[:3], ())
    if mode == "tiny":
        cap, evaluate = tiny_evaluator(flat, box[3])
    else:
        cap, evaluate = signed_evaluator(flat, box[3], refined=mode == "refined")
    pending = [("", ((ZERO, cap),)*2)]
    leaves = {}
    while pending:
        path, raw = pending.pop()
        ordered = ordered_part(raw)
        if ordered is None:
            leaves[path] = None
            continue
        value = evaluate(ordered)
        bounds = bracket(value)
        assert F(bounds[0], SCALE) <= value <= F(bounds[1], SCALE)
        if bounds[0] >= target:
            leaves[path] = bounds[0]
            continue
        assert len(path) < depth_limit, (mode, box, path, ordered, bounds)
        axis = len(path)%2
        lo, hi = raw[axis]
        left, right = split(raw, axis, (lo+hi)/2)
        pending.extend(((path+"1", right), (path+"0", left)))
    assert leaves and all(path == "" or path[:-1] not in leaves for path in leaves)
    minimum = min(value for value in leaves.values() if value is not None)
    return dict(box=box, floor_down_1e12=minimum,
                positive_leaves=sum(value is not None for value in leaves.values()),
                reflected_leaves=sum(value is None for value in leaves.values()),
                depth=max(map(len, leaves)), trace_t_lower=trace_lower(flat),
                tree_sha256=sha256(json.dumps(leaves, sort_keys=True, separators=(",", ":")).encode()).hexdigest())


def summarize(rows):
    return dict(cells=len(rows), floor_down_1e12=min(row["floor_down_1e12"] for row in rows),
                positive_leaves=sum(row["positive_leaves"] for row in rows),
                depth=max(row["depth"] for row in rows))


def boundaries():
    y, q = (F(".3599"), F(".3601")), (F(".48"), F(".49"))
    f_step, l_step = F("0.00002"), F("0.000001")
    zero, positive = (ZERO, ZERO), (f_step/2, f_step)
    samples = {}
    for label, f in (("f_zero", zero), ("f_positive", positive)):
        flat = y+f+q
        data = tile(flat, PIVOT, domain=EAST)
        first = retained_credit(flat, data)
        assert (first == 0) == (f == zero)
        samples[label] = dict(retained_credit_bracket_1e12=bracket(first))
        for name, mode, band in (
            ("tiny_below", "tiny", (PIVOT-l_step, PIVOT)),
            ("tiny_face", "tiny", (PIVOT, PIVOT)),
            ("moderate_face", "moderate", (PIVOT, PIVOT)),
            ("moderate_above", "moderate", (PIVOT, PIVOT+l_step)),
        ):
            samples[label][name] = certify((y, f, q, band), mode, 1, 12)
    assert ordered_part(((F(1), F(1)), (ZERO, F(1)))) == ((F(1), F(1)),)*2
    for mode in ("tiny", "moderate", "refined"):
        try:
            certify((y, (-f_step, ZERO), q, (PIVOT, PIVOT)), mode, 1, 12)
        except ValueError:
            continue
        raise AssertionError("negative f reached arithmetic")
    # For each f, P(u,v) has four retained diagonal entries proportional to u
    # and bottom entry sqrt(f)*u + sqrt(q)*v. The coefficient norm of the
    # bottom entry is sqrt(f+q), so the product cap follows for complex u,v.
    # At the positive f control the displayed bottom singular square is smallest.
    w0_y, q0 = F(".36"), F(".485")
    controls, scalar_probes = [], []
    for f in (ZERO, f_step):
        retained = (F(1), F(1), S, H-w0_y-f)
        assert 0 <= f < min(retained) <= max(retained) <= 1 and f+q0 <= 1
        controls.append(dict(f=f, q=q0, retained_squares=retained, bottom_coefficient_norm_square=f+q0,
                             gram_trace=sum(retained)+f+q0))
        for slack in (PIVOT-l_step, PIVOT, PIVOT+l_step):
            # Set a=A, delta=L and z=Delta=0. These are scalar guard probes.
            w = H-w0_y-f
            r1, r2, r3 = F(1), 1-slack, w+slack
            r = w+f
            f4 = 2+r*r-(r1*r1+r2*r2+r3*r3+f*f)
            kappa = 1-q0/(1-f)
            assert r1 >= r2 > max(S, r3) > min(S, r3) > f >= 0 and kappa > 0
            margin = B-G*w0_y**2-C_PRE*r-f4
            assert margin > 0
            scalar_probes.append(dict(y=w0_y, f=f, q=q0, L=slack, a=A, delta=slack,
                                      z=ZERO, Delta=ZERO, unmarked_squares=(r1, r2, r3, f),
                                      shifted_deficits=(kappa/4, 3*kappa/4), preliminary_margin=margin))
    trace_probes = []
    f0, q0, center = F(".0034"), F(".485"), F(".378")
    for step in (-l_step, ZERO, l_step):
        y0 = center+step
        result = certify(((y0, y0), (f0, f0), (q0, q0), (ZERO, PIVOT)), "tiny", 1, 12)
        assert result["trace_t_lower"] == -step/2
        trace_probes.append(result)
    return dict(negative_f="rejected by the tiny and both signed branches", samples=samples,
                tiny_trace_sign_probes=trace_probes, preliminary_scalar_probes=scalar_probes,
                rank_at_most_two_diagonal_contraction_controls=controls)


def geometry():
    """Check the projected patch and its mask on every endpoint and open stratum."""
    middle, tiny, moderate, joint = map(closed_box, (MIDDLE, TINY, MODERATE, JOINT))
    joined = middle[:2]+((middle[2][0], moderate[2][1]), middle[3])
    ylo, yhi = tiny[0]
    qmin, qlow, qeast = F(".18"), F(".3"), middle[2][0]
    qjoin, qmax = tiny[2]
    lmax = middle[3][1]
    rows = ((qmin, qlow, F(".012")), (qlow, qeast, F(".011")), (qeast, qmax, lmax))

    cuts = [{endpoint for box in (middle, tiny, moderate, joint) for endpoint in box[i]}
            for i in range(4)]
    cuts[2].update((qmin, qlow))
    cuts[3].update((F(-1), F(47, 4000), *(limit for _, _, limit in rows)))

    def reps(ends):
        return ends | {(a+b)/2 for a, b in pairwise(sorted(ends))}

    def inside(point, box):
        return all(a <= x <= b for x, (a, b) in zip(point, box, strict=True))

    strata = slack_face = q_face = 0
    for point in product(*map(reps, cuts)):
        y, f, q, slack = point
        m, t, d, j = (inside(point, box) for box in (middle, tiny, moderate, joint))
        common = inside((y, f), middle[:2])
        assert (m or t or d) == (inside(point, joined) or t)
        # Intersect this projection mask with the full inherited E267 predicate.
        admitted = (ylo <= y < yhi and ZERO <= f < tiny[1][1] and qmin < q < qmax and ZERO <= slack
                    and all(slack < limit for lo, hi, limit in rows if lo <= q <= hi))
        survives = admitted and ((q < qeast and not j) or
                                 (q >= qeast and not common and (q < qjoin or slack > PIVOT)))
        assert survives == (admitted and not (m or t or d or j))
        if common and qjoin <= q <= qmax and slack == PIVOT:
            assert t and d
            slack_face += 1
        if common and q == qjoin and ZERO <= slack <= lmax:
            assert m and t == (slack <= PIVOT) and d == (slack >= PIVOT)
            q_face += 1
        strata += 1
    return dict(strata=strata, closed_tiny_moderate_face_strata=slack_face, closed_middle_join_strata=q_face,
                closed_joined_box=joined, closed_tiny_box=tiny, prior_joint_box=joint,
                inherited_q_rows=rows)


def main(selection):
    shared = run_path(str(HERE.parent / "14332-connected-core" / "verify.py"))
    polarization = run_path(str(HERE.parent / "14332-mixed-core" / "verify_mixed_core.py"))
    polarization["check_polarization"]()
    assert shared["first_order_identity"]() == 25
    result = {"scale": SCALE, "geometry": geometry()}
    if selection in ("all", "compact"):
        tiny = [certify(box, "tiny", 30446, 12) for box in cells(closed_box(TINY), TINY_CUTS)]
        moderate = [certify(box, "moderate", 133858, 12)
                    for box in cells(closed_box(MODERATE), MODERATE_CUTS)]
        result.update(tiny={**summarize(tiny), "rows": tiny},
                      moderate={**summarize(moderate), "rows": moderate}, boundaries=boundaries())
    if selection in ("all", "middle"):
        rows = [certify(box, "refined", 1, 12) for box in product(*map(pairwise, endpoints(MIDDLE)))]
        seam = [row for row in rows if row["box"][2][1] == F(".48")]
        assert all(row["floor_down_1e12"] > 0 for row in rows)
        result.update(middle={**summarize(rows), "closed_box": closed_box(MIDDLE),
                              "seam_adjacent_cells": summarize(seam),
                              "rows_sha256": sha256(json.dumps(rows, default=str, sort_keys=True).encode()).hexdigest()},
                      joint=certify(closed_box(JOINT), "refined", 1, 12))
    return result


if __name__ == "__main__":
    if len(sys.argv) > 2 or (len(sys.argv) == 2 and sys.argv[1] not in ("all", "compact", "middle")):
        sys.exit("Usage: python3 -IBS verify.py [all|compact|middle]")
    print(json.dumps(main(sys.argv[1] if len(sys.argv) == 2 else "all"),
                     default=str, sort_keys=True, indent=2, allow_nan=False))
