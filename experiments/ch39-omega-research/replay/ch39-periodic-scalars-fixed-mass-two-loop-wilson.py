#!/usr/bin/env python3
"""Arb certificate for tuning the short Wilson line at the old scalar masses."""

from fractions import Fraction as F
from functools import reduce
from hashlib import sha256
from pathlib import Path
from runpy import run_path

from flint import arb, ctx

HERE = Path(__file__).resolve().parent
OLD = "ch39-periodic-scalars-two-loop-flow.py"
CROSSING = "ch39-periodic-scalars-zero-wilson-crossing.py"
GRAM = "ch39-small-wilson-angle-excludes-all-common-matching-windows.py"
THETA = "ch39-uniform-collision-gauge-window-on-interior.py"
P = (5, -3, -2)
D23 = (0, 1, -1)
UNIT = ((1, 0, 0), (0, 1, 0), (0, 0, 1))
ROWS = (*UNIT, P, D23)
MASS_H = ("13673.79465", "13673.79467")
MAX_ANGLE = "5.09e-12"
EXCLUSION_RADIUS = "5.06e-12"
ANGLE_BOX = ("5.0684e-12", "5.0691e-12")
TIME_BOX = ("24.772333", "24.772337")
SOURCES = {
    OLD: "cc71c84cf431870984de4fd49d9f3990eb016f4e78dacb77b0706e6eb09f4a67",
    "ch39-periodic-scalars-actual-zero-angle-tolerance.md":
        "ca90411ccbe580917c18ef4cb76d32e10ca7d987c665fe910d157b134d67ac94",
}


def require(condition, label):
    if not condition:
        raise RuntimeError(label)


def load(name):
    return run_path(str(HERE / name))


def verify(sources):
    for name, digest in sources.items():
        require(sha256((HERE / name).read_bytes()).hexdigest() == digest, name)


def ball(value):
    rational = F(value)
    return arb(rational.numerator) / rational.denominator


def box(left, right):
    return ball(left).union(ball(right))


def dot(left, right):
    return sum(a * b for a, b in zip(left, right, strict=True))


def project(left, matrix):
    return tuple(dot(left, column) for column in zip(*matrix, strict=True))


def sum_vectors(vectors):
    return tuple(map(sum, zip(*vectors, strict=True)))


def sum_matrices(matrices):
    return tuple(sum_vectors(rows) for rows in zip(*matrices, strict=True))


def group_terms(model, source, old):
    family = tuple((q, w, c) for q, c, w in model["FAMILY"])
    h_rep = (3, 2, 1)
    require(tuple(q for q, _, _ in family) == (1, -4, 2, -3, 6), "family charges")
    require((model["COPIES"], model["MASS"], model["KK"], model["MATCHING_INPUT"])
            == (9, 10**9, 2 * 10**16, 10**3), "fixed physical inputs")

    def scalar(rep, copies):
        index, casimir = source["invariants"](*rep)
        beta = tuple(copies * F(i, 3) for i in index)
        matrix = tuple(tuple(copies * index[i] * (
            4 * casimir[j] + (F(2, 3) * source["ADJOINT"][i] if i == j else 0)
        ) for j in range(3)) for i in range(3))
        return beta, matrix

    matter = tuple(scalar(rep, model["COPIES"]) for rep in family) + (scalar(h_rep, 8),)
    dirac = tuple(source["dirac_group"]((rep,)) for rep in family)
    family_beta, family_matrix = zip(*matter[:-1], strict=True)
    dirac_beta, dirac_matrix = zip(*dirac, strict=True)
    sm = (source["SM_BETA"], source["SM_MATRIX"])
    aggregate = (sm, (sum_vectors(family_beta), sum_matrices(family_matrix)),
                 matter[-1], (sum_vectors(dirac_beta), sum_matrices(dirac_matrix)))
    old_betas, old_matrices = old["coefficients"](model, source)
    require(tuple(zip(*aggregate, strict=True)) == (old_betas, old_matrices),
            "separate representation traces reproduce all zero-angle totals")
    scalar_inputs = tuple((q, model["MASS"]) for q, _, _ in family) + ((3, None),)
    return sm, matter, dirac, aggregate, scalar_inputs


def check_tails(gram, crossing, sm, scalars, dirac, kk_over_mu0):
    root_gap, direction, _, trace_five = gram["exposure_constants"]()
    shift = 6 * direction * ball(MAX_ANGLE)
    gap = ball("0.11999")
    require(shift < root_gap and (root_gap-shift)**2 > gap, "shifted Dirac spectrum")
    require(shift < 1 and (1-shift)**2 > ball("0.99"), "shifted nonzero scalar spectrum")
    a28 = (kk_over_mu0 * (-arb(28)).exp())**2
    scalar_tail = crossing["flat_tail"](ball("0.99") * a28)
    fermion_tail = trace_five * (-(a28-5)*gap).exp()
    require(scalar_tail < ball("5e-82") and fermion_tail < ball("8.2e-10"),
            "recomputed per-field spectral bounds at t=28")
    print("t<=28, uniform Q shift factor >0.99, Dirac gap >0.11999")
    print("scalar nonzero tail and single Dirac trace at t=28",
          scalar_tail.str(12), fermion_tail.str(12))
    tail = ball("1e-8")
    twopi = 2 * arb.pi()
    norm = 2 * twopi**2
    for row in ROWS:
        forcing = 0
        for bound, terms in ((scalar_tail, scalars), (fermion_tail, dirac)):
            for beta, matrix in terms:
                forcing += bound * (abs(ball(dot(row, beta)))/twopi
                                    + sum(abs(ball(x)) for x in project(row, matrix))/(10*norm))
        require(forcing < tail, f"forcing including all omitted modes, row {row}")
        lipschitz = sum(abs(ball(x)) for _, matrix in (sm, *scalars)
                        for x in project(row, matrix))/(100*norm)
        require(lipschitz < ball("0.25"), f"truncated flow Lipschitz bound, row {row}")
    return tail, gap, trace_five, a28


def make_flow(old, sm, scalars, scalar_inputs, kk_over_mu0, tail):
    # Flow.jets and Flow.advance work for any number of mass terms and
    # projected rows. Keep D23 directly, alongside the inherited p row.
    cls = old["Flow"]

    def flow(d_left, d_right, floors=(10, 10, 10)):
        r = box(F(d_left)**2, F(d_right)**2)
        mass_h = box(*MASS_H)
        instance = cls((sm[0],), (sm[1],), mass_h, tail, floors)
        instance.mass_squared = tuple(
            ((mass_h if mass is None else arb(mass))/1000)**2 + 2*q*q*kk_over_mu0**2*r
            for q, mass in scalar_inputs
        )
        instance.betas = tuple(tuple(ball(dot(row, b))/instance.two_pi for row in ROWS)
                               for b, _ in (sm, *scalars))
        instance.matrices = tuple(
            tuple(tuple(ball(x)/instance.norm for x in project(row, matrix)) for row in ROWS)
            for _, matrix in (sm, *scalars)
        )
        return instance

    return flow


def evolve(flow, endpoints):
    t, step = arb(0), ball(F(1, 512))
    state = (*flow.initial, dot(P, flow.initial), dot(D23, flow.initial))
    states = []
    for end in endpoints:
        count = max(0, int(float(((end-t)/step).lower())) - 1)
        for _ in range(count):
            state = flow.advance(t, step, state)
            t += step
        h = end-t
        require(0 < h < 3*step, "positive final step of bounded size")
        state = flow.advance(t, h, state)
        t = end
        states.append(state)
    return states


def root_box(flow_at):
    d_left, d_right = ANGLE_BOX
    t_left, t_right = map(ball, TIME_BOX)
    span = box(*TIME_BOX)
    all_d = flow_at(d_left, d_right, (27, 27, 11))
    lo, hi = evolve(all_d, (t_left, t_right))
    print("p at low / high time faces", lo[3].str(12), hi[3].str(12), flush=True)
    require(ball("0.5e-5") < lo[3] < ball("1.5e-5")
            and ball("-1.6e-5") < hi[3] < ball("-0.4e-5"),
            "p bounds on both complete time faces")
    for d, lower, upper in ((d_left, "-1.7e-5", "-0.3e-5"),
                            (d_right, "1.4e-5", "2.6e-5")):
        state = evolve(flow_at(d, d, (27, 27, 11)), (span,))[0]
        print("D23 at |d| face", d, state[4].str(12), flush=True)
        require(ball(lower) < state[4] < ball(upper), "D23 bounds on complete angle face")
    common = evolve(all_d, (span,))[0][2]
    mu = 1000*span.exp()
    require(ball("28.181544") < common < ball("28.181548"), "common inverse coupling")
    require(ball("5.73439e13") < mu < ball("5.73442e13"), "common scale")
    print("mirrored root boxes, |d|", ANGLE_BOX, "t", TIME_BOX)
    print("mu (GeV)", mu.str(15), "common inverse coupling", common.str(14), flush=True)


def exclude_band(flow_at):
    # On each |d| interval the only possible p zero is bracketed by these
    # times. The whole bracket is integrated as a variable endpoint.
    slabs = (
        ("0", "2e-12", "24.76", "24.80"),
        ("2e-12", "4e-12", "24.76", "24.80"),
        ("4e-12", "4.9e-12", "24.770", "24.777"),
        ("4.9e-12", "5e-12", "24.771", "24.775"),
        ("5e-12", EXCLUSION_RADIUS, "24.77220", "24.773"),
    )
    states28 = []
    for d_left, d_right, t_left, t_right in slabs:
        flow = flow_at(d_left, d_right)
        lo, hi, end = evolve(flow, (ball(t_left), ball(t_right), arb(28)))
        print("exclusion slab", d_left, d_right, "t faces", t_left, t_right,
              "p faces", lo[3].str(10), hi[3].str(10), flush=True)
        require(lo[3] > 0 > hi[3], "exclusion p bracket")
        span = box(t_left, t_right)
        # Until the projection root, D23 can only decrease on this tube.
        tube = tuple(a + arb(0, "1") for a in lo[:3])
        speed = flow.jets(span, tube, 0)[0]
        require(all(a > 10 for a in tube), "exclusion tube floors")
        require(all((ball(t_right)-ball(t_left))*(abs(v)+flow.tail) < 1
                    for v in speed[:3]), "exclusion tube first exit")
        print("D23 upper bounds at t left / derivative across bracket",
              lo[4].upper().str(10), (speed[4]+flow.tail).upper().str(10), flush=True)
        require(lo[4] < 0 and speed[4]+flow.tail < 0,
                "D23 negative throughout every potential crossing")
        states28.append(end)
    return tuple(reduce(arb.union, values) for values in zip(*states28, strict=True))


def finish_to_kk(state, aggregate, gap, trace_five, a28, kk_over_mu0):
    window = load(THETA)
    _, momentum = window["lattice_shells"]()
    require(window["CUBE"] == 8 and sum(momentum.values()) == 17**4, "theta cube")

    def theta_upper(a):
        x = (-a).exp()
        return sum(n*x**q for q, n in momentum.items()) + window["gaussian_cube_tail"](a)

    theta_max = ball("4.44")
    require(theta_upper(arb(1)) < theta_max, "unshifted theta maximum")
    finish = arb(kk_over_mu0).log()
    step = (finish-28)/512
    scalar_exposure, dirac_exposure = arb(0), arb(0)
    for remaining in range(511, -1, -1):
        a = (2*remaining*step).exp()
        theta = theta_upper(a)
        fermion = 4*theta
        if a >= 5:
            gap_bound = trace_five*(-(a-5)*gap).exp()
            if gap_bound < fermion:
                fermion = gap_bound
        scalar_exposure += step*theta
        dirac_exposure += step*fermion
    require(scalar_exposure < ball("3.20") and dirac_exposure < ball("7.20"),
            "full spectral exposures above t=28")
    exposures = (finish-28, scalar_exposure, scalar_exposure, dirac_exposure)
    twopi = 2*arb.pi()
    norm = 2*twopi**2
    floor = 13
    for i in range(3):
        drop = sum(w*(ball(max(0,b[i]))/twopi +
                      sum(ball(max(0,x)) for x in B[i])/(floor*norm))
                   for w,(b,B) in zip(exposures, aggregate, strict=True))
        require(state[i]-drop > floor, "positive inverse couplings through mu=M_KK")

    # At zero angle the five scalar (also the five Dirac) weights agree.
    # Bound the error from applying those aggregated rows using the exact
    # winding comparison |delta K| <= (2 or 8)*a*Theta_0(a)*q^2*d^2.
    perturbation = 8*a28*theta_max*36*ball(MAX_ANGLE)**2
    require(perturbation < ball("7e-18"), "late per-field heat perturbation")
    weights = (arb(1), theta_max, theta_max, 4*theta_max)
    adverse = sum(w*sum(ball(max(0,-x)) for x in project(P,B))
                  for w,(_,B) in zip(weights,aggregate,strict=True))
    # All matter coefficients are nonnegative. The three aggregated
    # matter blocks bound the absolute projections of their separate rows.
    p_abs = tuple(map(abs, P))
    row_norm = sum(ball(dot(p_abs, b))/twopi +
                   sum(ball(x) for x in project(p_abs, B))/(floor*norm)
                   for b,B in aggregate[1:])
    require(state[3] < 0 and -44/twopi+adverse/(floor*norm)+perturbation*row_norm
            < ball("-1.6"), "P remains negative through mu=M_KK")
    print("t>=28, exposures scalar/Dirac", scalar_exposure.str(10), dirac_exposure.str(10))
    print("all three A_i>13, p'<-1.6 through mu=M_KK")


def angle_cost():
    coefficient = (819*8*(20*arb(3).zeta()+10*arb(5).zeta()) /
                   (arb(5).sqrt()*arb.pi()**6))
    lower, upper = ball("0.0081858"), ball(105)
    require(coefficient < upper, "original one-loop upper cost coefficient")
    require(lower*ball(ANGLE_BOX[0])**2 > ball("2.10e-25")
            and upper*ball(ANGLE_BOX[1])**2 < ball("2.699e-21"), "witness cost range")
    require(lower*ball(EXCLUSION_RADIUS)**2 > ball("2.09e-25"),
            "uniform crossing cost floor")
    print("dimensionless root angle cost in (2.10e-25, 2.699e-21)")
    print("all short-line crossings cost >2.09e-25")


def main():
    ctx.prec, ctx.threads = 256, 1
    verify(SOURCES)
    old = load(OLD)
    verify(old["SOURCES"])
    crossing = load(CROSSING)
    crossing["main"]()
    gram = load(GRAM)
    verify(gram["SOURCE_HASHES"])
    model = load(crossing["WINDING_REPLAY"])
    supplier = load("ch39-adjacent-fixed-kk-coupled-two-loop-threshold-flow.py")
    sm, scalars, dirac, aggregate, scalar_inputs = group_terms(model, supplier, old)
    kk_over_mu0 = model["KK"]//model["MATCHING_INPUT"]
    tail, gap, trace_five, a28 = check_tails(gram, crossing, sm, scalars, dirac, kk_over_mu0)
    flow_at = make_flow(old, sm, scalars, scalar_inputs, kk_over_mu0, tail)
    root_box(flow_at)
    end = exclude_band(flow_at)
    finish_to_kk(end, aggregate, gap, trace_five, a28, kk_over_mu0)
    angle_cost()


if __name__ == "__main__":
    main()
