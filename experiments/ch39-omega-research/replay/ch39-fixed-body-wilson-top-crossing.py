#!/usr/bin/env python3
"""Validate the fixed-body-mass Wilson angle box with the SM top flow."""

from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
from runpy import run_path

from flint import arb, ctx

HERE = Path(__file__).resolve().parent
TOP_SOURCE = "ch39-periodic-scalars-top-yukawa-flow.py"
INPUTS = {
    TOP_SOURCE:
        "ce31a123d507a7384b80d99e5ee72d307c1a74bd30935a60f3d734eefbffce34",
    "ch39-complete-scalar-families-stabilize-the-wilson-crossing.py":
        "ee1663da286502a8f597f81a4b0b65ab93f8729e23744fe8ecefde309f9b4470",
}
M0, KK, FAMILY_MASS = 1000, 2*10**16, 10**9
GAP = "0.11999"
# The decimal coordinate s is the signed angle in units of 10^-12 turns.
TURN = F("1e-12")
RADIUS = F("5.19")*TURN
H_MASS = ("13673.79465", "13673.79467")


def checked_source(name, digest):
    if sha256((HERE/name).read_bytes()).hexdigest() != digest:
        raise RuntimeError(f"source digest: {name}")
    return run_path(str(HERE/name))


top = checked_source(TOP_SOURCE, INPUTS[TOP_SOURCE])
ball, box, dot, project, require, P, D23, UNIT = (
    top[key] for key in ("ball", "box", "dot", "project", "require", "P", "D23", "UNIT")
)
ROWS = (*UNIT, P, D23)


def scalar_coefficients(rep, copies, source):
    index, casimir = source["invariants"](*rep)
    beta = tuple(F(copies, 3)*ti for ti in index)
    matrix = tuple(tuple(copies*index[i] * (
        4*casimir[j] + (F(2, 3)*source["ADJOINT"][i] if i == j else 0))
        for j in range(3)) for i in range(3))
    return beta, matrix


class AngleTopFlow(top["TopFlow"]):
    """Reuse the time jets and first-exit Taylor step of d56617034."""

    def __init__(self, scalar_reps, sectors, angle, y_top, c, d,
                 scalar_tail, fermion_tail, tail):
        self.two_pi = 2*arb.pi()
        self.norm = 2*self.two_pi**2
        self.initial_gauge = tuple(2*self.two_pi/ball(g)**2 for g in top["GAUGE_INPUT"])
        self.initial_top = 2*y_top.log()
        self.mass_squared = tuple(
            (mass/M0)**2 + 2*(q*(KK//M0)*angle)**2
            for (q, _, _), mass in zip(scalar_reps, (arb(FAMILY_MASS),)*5 + (box(*H_MASS),),
                                        strict=True)
        )
        self.betas = tuple(tuple(ball(dot(row, b))/self.two_pi for row in ROWS)
                           for b, _ in sectors[:7])
        self.matrices = tuple(tuple(tuple(ball(x)/self.norm for x in project(row, B))
                                    for row in ROWS) for _, B in sectors[:7])
        self.c = tuple(ball(dot(row, c))/(2*self.two_pi*self.norm) for row in ROWS)
        self.d = tuple(2*self.two_pi*ball(x)/self.norm for x in d)
        self.self_top = ball(F(9, 2))/self.norm
        self.tail = tail
        for row, c_i in zip(ROWS, self.c, strict=True):
            projected = tuple(project(row, B) for _, B in sectors)
            omitted = sum(k*(abs(ball(dot(row, b)))/self.two_pi
                             + sum(abs(ball(x)) for x in m)/(10*self.norm))
                          for k, (b, _), m in zip(
                              (scalar_tail,)*6 + (fermion_tail,)*5,
                              sectors[1:], projected[1:], strict=True))
            require(omitted < tail, "split full-spectrum forcing")
            lipschitz = sum(abs(ball(x)) for m in projected[:7] for x in m)/(100*self.norm)
            require(lipschitz + abs(c_i) < ball("0.25"), "split gauge Lipschitz")
        require(self.self_top + sum(self.d)/100 < ball("0.25"), "top Lipschitz")


def certify_faces(make_flow, y_top, angles, times, common, label):
    # Time faces cover the entire parameter rectangle. Angle faces use a single
    # starting state each and a first-exit tube in time for the D23 signs.
    lo, hi = map(ball, times)
    left, right = make_flow(box(*angles), y_top).evolve((lo, hi))
    print(label, "P faces", left[3].lower().str(9), right[3].upper().str(9), flush=True)
    require(left[3] > 0 and right[3] < 0, label+" time faces")
    for s, sign in zip(angles, (-1, 1), strict=True):
        flow = make_flow(ball(s), y_top)
        state, = flow.evolve((lo,))
        _, _, speed = flow.tube(lo, hi-lo, state)
        residual = state[4] + arb(0, 1)*(hi-lo)*(speed[4]+arb(0, flow.tail))
        print(label, "D23 face", s, residual.lower().str(9), residual.upper().str(9), flush=True)
        require(sign*residual > 0, label+" angle face")
    flow = make_flow(box(*angles), y_top)
    _, _, speed = flow.tube(lo, hi-lo, left)
    color = left[2] + arb(0, 1)*(hi-lo)*(speed[2]+arb(0, flow.tail))
    require(ball(common[0]) < color < ball(common[1]), label+" common inverse coupling")
    print(label, "s", angles, "t", times, "mu (GeV)", (M0*lo.union(hi).exp()).str(12),
          "common A in", common, flush=True)


def certify_to_kk(state, sectors, family, window, trace_five):
    # At fixed d the positivity bounds use each tower's independent heat bound.
    # The reference at d=0 is used only to estimate p', via the winding moment.
    _, momentum = window["lattice_shells"]()
    require(window["CUBE"] == 8 and sum(momentum.values()) == 17**4, "theta cube")

    def theta_upper(a):
        x = (-a).exp()
        return sum(n*x**q for q, n in momentum.items()) + window["gaussian_cube_tail"](a)

    T = (arb(KK)/M0).log()
    step = (T-28)/512
    theta_max = ball("4.44")
    require(theta_upper(arb(1)) < theta_max, "periodic heat trace at a=1")
    scalar_exposure = fermion_exposure = arb(0)
    for remaining in range(511, -1, -1):
        a = (2*remaining*step).exp()
        theta = theta_upper(a)
        fermion = 4*theta
        if a >= 5:
            gap_bound = trace_five*(-(a-5)*ball(GAP)).exp()
            if gap_bound < fermion:
                fermion = gap_bound
        scalar_exposure += step*theta
        fermion_exposure += step*fermion
    require(scalar_exposure < ball("3.20") and fermion_exposure < ball("7.20"),
            "high-scale spectral exposures")
    floor, two_pi = 13, 2*arb.pi()
    norm = 2*two_pi**2
    exposure = (T-28,) + (scalar_exposure,)*6 + (fermion_exposure,)*5
    for i, initial in enumerate(state[:3]):
        drop = sum(w*(ball(max(0, b[i]))/two_pi +
                      sum(ball(max(0, entry)) for entry in B[i])/(floor*norm))
                   for w, (b, B) in zip(exposure, sectors, strict=True))
        require(initial-drop > floor, "positive up to M_KK")

    # Undeformed heat weights are common to family members. H has zero
    # one-loop projection independently. Dirac heat has fourfold domination.
    groups = (sectors[:1], sectors[1:6], sectors[6:7], sectors[7:])
    independent_weights = (arb(1), theta_max, theta_max, 4*theta_max)
    adverse = arb(0)
    for group, weight, expected in zip(groups, independent_weights, (44, 0, 0, 0), strict=True):
        require(sum(dot(P, b) for b, _ in group) == expected,
                "high-scale reference projection")
        Bp = tuple(map(sum, zip(*(project(P, B) for _, B in group), strict=True)))
        adverse += weight*sum(ball(max(0, -entry)) for entry in Bp)/(floor*norm)
    a28 = (arb(KK//M0)*(-arb(28)).exp())**2
    charges = tuple(q for q, _, _ in family)
    perturbation = sum(
        multiplier*q*q*ball(RADIUS)**2*a28*theta_max *
        (abs(ball(dot(P, b)))/two_pi +
         sum(abs(ball(entry)) for entry in project(P, B))/(floor*norm))
        for q, multiplier, (b, B) in zip((*charges, 3, *charges), (2,)*6 + (8,)*5,
                                         sectors[1:], strict=True)
    )
    require(perturbation < ball("1e-15"), "high-scale angle forcing")
    require(state[3] < 0 and -44/two_pi+adverse+perturbation < ball("-1.6"),
            "negative projection up to M_KK")
    self_top = ball(F(9, 2))/norm
    require(state[5]+self_top*(T-28) < 0, "top below one up to M_KK")
    print("28 <= t <= log(M_KK/M0): A_i > 13, P' < -1.6; angle forcing < 1e-15",
          flush=True)


def main():
    ctx.prec, ctx.threads = 160, 1
    prior = top["prior"]
    source = checked_source("ch39-adjacent-fixed-kk-coupled-two-loop-threshold-flow.py",
                            prior["SOURCES"]["ch39-adjacent-fixed-kk-coupled-two-loop-threshold-flow.py"])
    model_name = "ch39-complete-scalar-families-stabilize-the-wilson-crossing.py"
    model = checked_source(model_name, INPUTS[model_name])
    old_name = "ch39-periodic-scalars-zero-wilson-crossing.py"
    old = checked_source(old_name, prior["SOURCES"][old_name])
    old["main"]()
    gram_name = "ch39-small-wilson-angle-excludes-all-common-matching-windows.py"
    gram = checked_source(gram_name, prior["SOURCES"][gram_name])
    for name, digest in gram["SOURCE_HASHES"].items():
        gram["verify_source"](name, digest)
    window_name = "ch39-uniform-collision-gauge-window-on-interior.py"
    window = checked_source(window_name, prior["SOURCES"][window_name])
    half_root, _, _, trace_five = gram["exposure_constants"]()
    # The Gram calculation bounds the square root at the half period, and the
    # reverse triangle inequality shifts it by sqrt(Q[q d e]).
    require((half_root-6*arb(2).sqrt()*ball(RADIUS))**2 > ball(GAP),
            "shifted h spectral gap")
    require((1-6*arb(2).sqrt()*ball(RADIUS))**2 > ball("0.99"),
            "nonzero scalar momentum domination")
    require((model["COPIES"], model["MASS"], model["KK"], model["MATCHING_INPUT"])
            == (9, FAMILY_MASS, KK, M0), "fixed model")
    family = tuple((q, weak, color) for q, color, weak in model["FAMILY"])
    require(tuple(q for q, _, _ in family) == (1, -4, 2, -3, 6), "component charges")
    scalar_reps = (*family, (3, 2, 1))
    sectors = ((source["SM_BETA"], source["SM_MATRIX"]),
               *(scalar_coefficients(rep, copies, source)
                 for rep, copies in zip(scalar_reps, (9,)*5+(8,), strict=True)),
               *(source["dirac_group"]((rep,)) for rep in family))
    betas, matrices = prior["coefficients"](model, source)
    for indices, b_expected, B_expected in zip(
        ((0,), range(1, 6), (6,), range(7, 12)), betas, matrices, strict=True
    ):
        require(tuple(sum(sectors[k][0][i] for k in indices) for i in range(3)) == b_expected,
                "independent beta sum")
        require(tuple(tuple(sum(sectors[k][1][i][j] for k in indices) for j in range(3))
                      for i in range(3)) == B_expected, "independent matrix sum")
    c, d = top["top_coefficients"](source)

    def tail_weights(limit):
        a = (arb(KK//M0)*(-arb(limit)).exp())**2
        return old["flat_tail"](ball("0.99")*a), trace_five*(-(a-5)*ball(GAP)).exp()

    scalar_tail, fermion_tail = tail_weights(25)
    require(scalar_tail < ball("1.4e-33170") and fermion_tail < ball("3.24e-4020"),
            "reported spectral bounds")
    print("low-scale scalar KK and fermion heat bounds",
          scalar_tail.str(7), fermion_tail.str(7), flush=True)

    def make_flow(s, y_top, limit=25):
        tails = (scalar_tail, fermion_tail) if limit == 25 else tail_weights(limit)
        forcing = ball("1e-100") if limit == 25 else ball("1e-8")
        return AngleTopFlow(scalar_reps, sectors, s*ball(TURN), y_top, c, d, *tails, forcing)

    scale_box = M0*box("24.77215", "24.77227").exp()
    require(ball("5.7333e13") < scale_box < ball("5.7341e13"), "reported scale box")
    y_lo, y_c, y_hi = top["Y_TOP"]
    all_top = box(y_lo, y_hi)
    certify_faces(make_flow, all_top, ("5.168", "5.184"), ("24.77215", "24.77227"),
                  ("28.2008", "28.2024"), "full top band")
    certify_faces(make_flow, ball(y_c), ("5.173", "5.179"), ("24.77219", "24.77223"),
                  ("28.2015", "28.2017"), "central top")
    # Initial range of angles for the low-angle all-energy exclusion.
    low_flow = make_flow(box("0", "0.1"), all_top, 28)
    lo, hi = map(ball, ("24.777", "24.781"))
    left, right, end = low_flow.evolve((lo, hi, arb(28)))
    print("low-angle P faces and left D23", left[3].str(10), right[3].str(10),
          left[4].str(10), flush=True)
    _, _, speed = low_flow.tube(lo, hi-lo, left)
    require(left[3] > 0 and right[3] < 0 and left[4] < ball("-0.70")
            and speed[4]+low_flow.tail < 0, "low-angle gap at any projection root")
    certify_to_kk(end, sectors, family, window, trace_five)
    print("|s| <= 0.1: D23 < -0.70 at the only P root", flush=True)

    moment = 17*sum(weak*color*q*q for q, weak, color in family) + 8*2*3**2
    shell = 8*(20*arb(3).zeta()+10*arb(5).zeta())
    energy_coeff = 3*moment*shell/(8*arb(5).sqrt()*arb.pi()**6)
    require(energy_coeff < 105, "directional energy upper bound")
    require(ball("0.0081858")*ball(F("5.168")*TURN)**2 > ball("2.18e-25")
            and 105*ball(F("5.184")*TURN)**2 < ball("2.83e-21"), "root energy box")
    print("relative energy: 0.0081858 d^2 < delta V/M_KK^4 <",
          energy_coeff.str(12), "* d^2 for the angle boxes", flush=True)


if __name__ == "__main__":
    main()
