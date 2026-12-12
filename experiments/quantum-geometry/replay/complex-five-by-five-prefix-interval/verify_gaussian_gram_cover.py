"""Verify the all-q original-mark Gaussian Gram exclusions at trial 3583/250."""

from fractions import Fraction as Q
from hashlib import sha256
import json
from itertools import combinations
from math import prod
from pathlib import Path
from runpy import run_path

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")

DONOR = Path(__file__).with_name("verify_two_coupled_directions.py")
DONOR_SHA = "76bad746f6e0080a2969f9443602742b9548571d0c1163ad248667bbc4423379"
assert sha256(DONOR.read_bytes()).hexdigest() == DONOR_SHA
ref = run_path(str(DONOR))
a, s, k, c = (ref[key] for key in ("A", "S_MARK", "K4", "C4"))
residual, budget, sqrt_up = (ref[key] for key in ("residual", "budget", "sqrt_up"))
K, J, MU = 2+k, 2+k*(1+2*s), Q(25, 24)
L_CAP = Q(47, 4000)
REGIONS = (
    ("south_low_f", ".300", ".334", ".010", ".080", ".0005"),
    ("south_upper_f", ".300", ".334", ".080", ".1384", ".002"),
    ("middle_low_f", ".334", ".4107", ".010", ".080", ".0005"),
    ("north", ".4107", ".4181", "0", ".1384", ".001"),
    ("upper_f", ".334", ".4107", ".130", ".1384", ".002"),
    ("middle_f", ".334", ".4107", ".080", ".130", ".002"),
)


def clamp(x, lo, hi):
    return max(lo, min(hi, x))


def marked_base(y, f):
    return (K*s+J*f)*residual(y)-J*f*f-budget(y)


def panel_kind(panel, floor):
    yl, yh, fl, fh, zl, zh = panel
    # The fourth square after removing s is ordered below r3.
    zl = max(zl, 4*fl-2*residual(yl)-2*L_CAP)
    if zl > zh:
        return "ordering"

    rlo = residual(yh)+zl
    rho = max(fl, min(s, rlo-fh), min(s, rlo/2))
    grid = ref["RHO_GRID"]
    deficit = ref["deficit"](Q(rho*grid // 1, grid))
    assert 0 < deficit <= Q(1, 5)

    # Concavity in f and exact convex minimization in y for the intercept.
    intercept = min(marked_base(clamp((K*s+J*f)/(2*MU), yl, yh), f) for f in (fl, fh))
    slope = K*s+J*fl
    packing_cut = 2*fl-residual(yl)
    packing_weight = (2+k*(s+fh+s*fh))*(1-fh)

    alpha = 16/(2+s+residual(yl)+zh+8*fh)
    side_mass = (3-a-sqrt_up(yh*yh+L_CAP-zl/2)-fh)/4
    assert alpha > 2 and side_mass > Q(1, 2)
    gram_slope = 5*k*s*(1+alpha*(side_mass-Q(1, 2)))
    intercept += gram_slope*(residual(yh)-fh)
    slope += gram_slope

    def marked_floor(z):
        return intercept+slope*z+packing_weight*max(0, packing_cut-z)

    nodes = sorted({zl, zh} | {x for x in (packing_cut,) if zl < x < zh})
    trace_weight = c*(1-deficit)
    trace_intercept = 2*deficit-2*a+yl/2
    for lo, hi in list(zip(nodes, nodes[1:])) or [(zl, zh)]:
        mlo, mhi = marked_floor(lo), marked_floor(hi)
        if min(mlo, mhi) > floor:
            continue
        affine_slope = (mhi-mlo)/(hi-lo) if hi > lo else Q(0)
        if max(mlo, mhi) > floor:
            cross = lo+(floor-mlo)/affine_slope
            lower, upper = (lo, cross) if mlo <= floor else (cross, hi)
        else:
            lower, upper = lo, hi
        h1 = affine_slope/trace_weight-Q(1, 2)
        h0 = trace_intercept+(mlo-floor-affine_slope*lo)/trace_weight
        if min(h0+h1*lower, h0+h1*upper) <= 0:
            return None
        # h(z)^2 - (5/4)z(2*yl-z) is a convex quadratic.
        quad = h1*h1+Q(5, 4)
        linear = 2*h0*h1-Q(5, 2)*yl
        vertex = clamp(-linear/(2*quad), lower, upper)
        if (quad*vertex+linear)*vertex+h0*h0 <= 0:
            return None
    return "excess"


def cover(name, yl, yh, fl, fh, floor):
    assert Q(3, 10) <= yl < yh <= 4*a and 0 <= fl < fh < min(s, residual(yh))
    assert 2*L_CAP <= yl/3
    max_r = residual(yl)+2*L_CAP
    assert max(s, max_r) < 1-L_CAP
    assert 1-max_r+fl-2*L_CAP > 0
    assert 2+s+max_r+8*fh < 8
    # alpha < 2/max(s, r3): verify the s branch and the r3 branch.
    assert 2+s > 8*s
    assert 2+s-7*max_r-L_CAP > 0
    assert (3-a-sqrt_up(yh*yh+L_CAP)-fh)/4 > Q(1, 2)
    assert k < 2
    reciprocal_v = Q(37, 200)
    scale = 24*6/(3+2*reciprocal_v)
    assert 6*reciprocal_v**2 > budget(yl)
    assert k == scale*Q(1, 6)**4 and 5*k == scale*Q(1, 6)**3*Q(5, 6)
    assert c == scale*Q(5, 6)**4/35 and Q(1, 35) == Q(24, 4*5*6*7)

    root = (yl, yh, fl, fh, Q(0), 2*L_CAP)
    stack = [(root, "")]
    leaves = []
    volume = {"ordering": Q(0), "excess": Q(0)}
    while stack:
        panel, path = stack.pop()
        spans = tuple(panel[i+1]-panel[i] for i in (0, 2, 4))
        decision = panel_kind(panel, floor)
        if decision:
            leaves.append((path, decision))
            volume[decision] += spans[0]*spans[1]*spans[2]
            continue
        assert len(path) < 33, (name, panel, path)
        axis = 2*spans.index(max(spans))
        midpoint = (panel[axis]+panel[axis+1])/2
        stack.append((panel[:axis]+(midpoint,)+panel[axis+1:], path+"1"))
        stack.append((panel[:axis+1]+(midpoint,)+panel[axis+2:], path+"0"))
    assert sum(volume.values()) == (yh-yl)*(fh-fl)*2*L_CAP
    assert sum(Q(1, 2**len(path)) for path, _ in leaves) == 1
    return {
        "name": name,
        "closed_box": {"y": (yl, yh), "f": (fl, fh), "L": (Q(0), L_CAP), "q": "0 <= q <= 1-f"},
        "strict_excess_floor": floor,
        "auxiliary_z_enclosure": (Q(0), 2*L_CAP),
        "leaf_volume_y_f_z": volume,
        "excess_leaves": sum(kind == "excess" for _, kind in leaves),
        "ordering_leaves": sum(kind == "ordering" for _, kind in leaves),
        "max_depth": max(len(path) for path, _ in leaves),
        "cover_sha256": sha256(json.dumps(leaves, separators=(",", ":")).encode()).hexdigest(),
    }


def scalar_control():
    # This point is strictly below both lower faces of the R341 domain.
    y, f, z, q, d = map(Q, (".302", ".030", ".021", ".250", ".125"))
    L = z/2
    assert Q(".300") < y < Q(".334") and Q(".010") < f < Q(".080")
    assert Q(7, 50000) < L < L_CAP and 0 < q < 1-f
    R = residual(y)+z
    r3 = R-f
    assert 0 < f < s < r3 < 1 and y < 4*a
    marked = (Q(1), Q(1), r3, s, f)
    witness = (Q(1), Q(1), 1-d, Q(0), Q(0))
    (mark_F, mark_E), (witness_F, witness_E) = (
        (2*sum(prod(part) for part in combinations(spectrum, 2))-4*sum(spectrum)+6,
         sum(prod(part) for part in combinations(spectrum, 4)))
        for spectrum in (marked, witness)
    )
    assert witness_F == witness_E == 0
    D = ref["deficit"](s)
    assert 0 < D < d < Q(1, 5)
    x0, x1 = -y+z, a-d
    x2 = -(x0+2*x1)/2
    trace_reserve = 5*y*y/4-x0*x0-2*x1*x1-2*x2*x2
    assert sum(marked) == 3-a+x0 and sum(witness) == 3-a+x1
    assert trace_reserve > 0
    # Completing the diagonal by x2 +/- sqrt(trace_reserve/2)
    # gives exactly the required centered norm and zero trace.
    assert 2*d-2*a+(y-z)/2 < ref["sqrt_down"](Q(5, 4)*z*(2*y-z))
    old_marked = mark_F+k*mark_E+2*c*witness_E-budget(y)
    old_witness = witness_F+(k+c)*witness_E+c*mark_E-budget(y)
    assert max(old_marked, old_witness) < 0
    H = (3-a-y-f)/4
    alpha = 16/(2+s+R+8*f)
    assert H > Q(1, 2) and 2 < alpha < 2/r3
    all_q_marked = old_marked+5*k*s*r3*(1+alpha*(H-Q(1, 2)))
    assert all_q_marked > Q(1, 100)
    return dict(y=y, f=f, L=L, delta=0, Delta=0, z=z, example_q=q,
                marked_squares=marked, each_witness_squares=witness,
                fourth_square=s, selected_deficit_floor=D, witness_deficit=d,
                centered_trace_diagonal_midpoints=(x0, x1, x1, x2, x2),
                centered_trace_squared_reserve=trace_reserve,
                old_marked_excess=old_marked, each_old_witness_excess=old_witness,
                new_all_q_excess_lower_bound=all_q_marked)


if __name__ == "__main__":
    covers = [cover(name, *map(Q, endpoints)) for name, *endpoints in REGIONS]
    print(json.dumps({"trial": Q(3583, 250), "marked_square": s, "donor_sha256": DONOR_SHA,
                      "covers": covers, "scalar_control": scalar_control()},
                     default=str, sort_keys=True, indent=2))
