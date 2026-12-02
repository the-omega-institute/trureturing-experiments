#!/usr/bin/env python3
"""Recompute the fixed-scale Wilson strips and moving-window constants."""

from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
from runpy import run_path

from flint import arb, ctx

HERE = Path(__file__).resolve().parent
GAUGE = "ch39-periodic-scalars-fixed-mass-two-loop-wilson.py"
TOP = "ch39-fixed-body-wilson-top-crossing.py"
MOVING = "ch39-periodic-scalars-moving-zero-window.py"
PINS = {
    GAUGE: "c1c9ffaaaffc2c80f4eeb80aac1e98daef89e691310f3626c7839391ff61e816",
    TOP: "b213467dabebefa8a3e0c54c5e881f890eee8f6e5026b1562232a2819fa1b2be",
    MOVING: "36284bf4bb27b4731c935b6e8ccdb3df0d90cf406b2f3e429d6dbef518d1a4b2",
}
MU0, KK, FAMILY_MASS = 1000, 2*10**16, 10**9
RHO = F("1e-14")
GAUGE_CENTER, TOP_CENTER = F("5.06873e-12"), F("5.17585e-12")
GAUGE_TIME, TOP_TIME = "24.772335", "24.772211"
MASS_H = ("13673.79465", "13673.79467")
Y_TOP = ("0.8573", "0.8659")
ROWS = ((1, 0, 0), (0, 1, 0), (0, 0, 1), (5, -3, -2), (0, 1, -1))
EPS = "1e-100"


def require(condition, label):
    if not condition:
        raise RuntimeError(label)


def ball(value):
    rational = F(value)
    return arb(rational.numerator) / rational.denominator


def box(lo, hi):
    return ball(lo).union(ball(hi))


def inside(x, limits, label):
    lo, hi = map(ball, limits)
    require(lo < x < hi, label)


def load(name, digest):
    require(sha256((HERE/name).read_bytes()).hexdigest() == digest, name)
    return run_path(str(HERE/name))


def certify_body_mass(one_loop, initial, sm, doublet):
    # Definition of the inherited one-loop body mass at the zero Wilson angle.
    pi = arb.pi()
    p = ROWS[3]
    dot = sum(a*x for a, x in zip(p, initial, strict=True))
    require(sum(a*b for a, b in zip(p, sm[0], strict=True)) == 44, "SM one-loop P")
    require(sum(a*b for a, b in zip(p, doublet[0], strict=True)) == 0,
            "doublet one-loop P")
    t = (2*pi/44)*dot
    mu = MU0*t.exp()
    a = (KK/mu)**2
    b23_sm = sm[0][1]-sm[0][2]
    b23_doublet = doublet[0][1]-doublet[0][2]
    require(b23_doublet > 0, "positive doublet exposure coefficient")
    target = (2*pi*(initial[1]-initial[2])-ball(b23_sm)*t)/ball(b23_doublet)
    tail = t*one_loop["flat_tail"](a)
    exposure = one_loop["exposure"]
    require(exposure(ball(MASS_H[0]), mu, MU0, t, tail) > target
            > exposure(ball(MASS_H[1]), mu, MU0, t, tail), "exact one-loop mass bracket")


def full_tail(t, center, charges, gram, sectors, dot, project, limits):
    # Calculate both full spectral bounds separately at the actual endpoint.
    # Each charge gets its own shifted gap and heat-trace upper bound.
    gap_at_half, direction, _, trace5 = gram
    a = (KK//MU0)**2*(-2*t).exp()
    require(a > 5, "proper-time interval above the trace anchor")
    shifts = tuple(abs(q)*direction*ball(center+RHO) for q in charges)
    scalar_tails = []
    for shift in shifts:
        require(shift < 1 and shift < gap_at_half, "positive shifted spectral gaps")
        x = (-(1-shift)**2*a).exp()
        scalar_tails.append(8*x*(1+x*x)/(1-x)**4)
    fermion_tails = tuple(trace5*(-(a-5)*(gap_at_half-shift)**2).exp()
                          for shift in shifts[:-1])
    two_pi = 2*arb.pi()
    norm = 2*two_pi**2
    for row in ROWS:
        forcing = sum(
            k*(abs(ball(dot(row, b)))/two_pi
               + sum(abs(ball(x)) for x in project(row, matrix))/(10*norm))
            for k, (b, matrix) in zip((*scalar_tails, *fermion_tails), sectors[1:], strict=True)
        )
        require(forcing < ball(EPS), f"complete heat forcing in row {row}")
    maxima = tuple(max(k.upper() for k in weights)
                   for weights in (scalar_tails, fermion_tails))
    require(all(k < ball(limit) for k, limit in zip(maxima, limits, strict=True)),
            "reported heat upper bounds")
    require(t*ball(EPS)*(t/4).exp() < ball("1e-95"), "accumulated heat-only error")
    print("max scalar / Dirac heat upper bounds", *(k.str(12) for k in maxima))
    return maxima


def certify_readout(label, state, center, t, charges, limits):
    gauge, projection, d23 = state[:3], state[3], state[4]
    differences = ((projection-2*d23)/5, d23, (projection+3*d23)/5)
    signed = box(center-RHO, center+RHO)
    coeff = 3*2184*8*(20*arb(3).zeta()+10*arb(5).zeta())/(8*arb(5).sqrt()*arb.pi()**6)
    require(coeff < 105, "published angle cost upper coefficient")
    cost_lo = ball("0.0081858")*ball(center-RHO)**2
    cost_hi = 105*ball(center+RHO)**2
    pair_limits, p_limit, coupling, scale, energy, doublet = limits
    require(all(abs(diff) < ball(limit) for diff, limit in
                zip(differences, pair_limits, strict=True)), "strict pairwise gauge bounds")
    spread = max(map(F, pair_limits))
    require(spread < F(".001"), "specified spread tolerance")
    require(abs(projection) < ball(p_limit), "P enclosure")
    for inverse in gauge:
        inside(inverse, coupling, "inverse gauge coupling")
        inside((4*arb.pi()/inverse).sqrt(), (".6674", ".6680"), "gauge coupling")
    inside(MU0*t.exp(), scale, "physical matching scale")
    require(ball(energy[0]) < cost_lo and cost_hi < ball(energy[1]), "angle cost")
    masses = tuple((arb(FAMILY_MASS)**2+2*(q*KK*signed)**2).sqrt()
                   for q in charges[:-1])
    doublet_mass = (box(*MASS_H)**2+2*(charges[-1]*KK*signed)**2).sqrt()
    inside(doublet_mass, doublet, "doublet effective mass")
    print(label, "t", t.str(10), "mu GeV", (MU0*t.exp()).str(16))
    print("inverse gauge", *(value.str(16) for value in gauge))
    print("P, D12, D23, D13", projection.str(14), *(d.str(14) for d in differences))
    print("strict spread", spread, "energy interval", energy)
    print("family zero-momentum mass shifts GeV",
          *((mass-FAMILY_MASS).str(10) for mass in masses))
    print("doublet zero-momentum mass GeV", doublet_mass.str(10))


def certify_physics(prior, top_replay):
    old = load(prior["OLD"], "cc71c84cf431870984de4fd49d9f3990eb016f4e78dacb77b0706e6eb09f4a67")
    prior["verify"](prior["SOURCES"])
    prior["verify"](old["SOURCES"])
    one_loop = load(prior["CROSSING"], old["SOURCES"][prior["CROSSING"]])
    prior["verify"](one_loop["SOURCES"])
    gram = load(prior["GRAM"], old["SOURCES"][prior["GRAM"]])
    prior["verify"](gram["SOURCE_HASHES"])
    gram_constants = gram["exposure_constants"]()
    model_name = one_loop["WINDING_REPLAY"]
    model = load(model_name, one_loop["SOURCES"][model_name])
    source_name = "ch39-adjacent-fixed-kk-coupled-two-loop-threshold-flow.py"
    source = load(source_name, old["SOURCES"][source_name])
    sm, scalar, dirac, _, scalar_inputs = prior["group_terms"](model, source, old)
    sectors = (sm, *scalar, *dirac)
    reps = tuple((q, weak, color) for q, color, weak in model["FAMILY"])+((3, 2, 1),)
    charges = tuple(rep[0] for rep in reps)
    top = top_replay["top"]
    require(prior["ROWS"] == top_replay["ROWS"] == ROWS, "direct projection rows")
    require(prior["MASS_H"] == top_replay["H_MASS"] == MASS_H, "same body mass enclosure")
    require((top["Y_TOP"][0], top["Y_TOP"][-1]) == Y_TOP, "complete top input interval")
    require(top["GAUGE_INPUT"] == ("0.467453", "0.63811", "1.0583"), "fixed gauge input")
    require((model["MATCHING_INPUT"], model["KK"], model["MASS"], model["COPIES"])
            == (MU0, KK, FAMILY_MASS, 9), "original model constants")
    require(charges == (1, -4, 2, -3, 6, 3), "individual charges")
    winding_moment = 17*sum(q*q*w*c for q, w, c in reps[:-1])+8*3**2*2
    require(winding_moment == 2184, "relative one-loop energy moment")
    c, d = top["top_coefficients"](source)

    t = ball(GAUGE_TIME)
    center = GAUGE_CENTER
    flow = prior["make_flow"](old, sm, scalar, scalar_inputs, KK//MU0, ball(EPS))(
        center-RHO, center+RHO)
    initial = tuple(4*arb.pi()/ball(g)**2 for g in top["GAUGE_INPUT"])
    require(all(a.overlaps(b) for a, b in zip(initial, flow.initial, strict=True)),
            "gauge initial data in both entry points")
    certify_body_mass(one_loop, initial, sm, scalar[-1])
    full_tail(t, center, charges, gram_constants, sectors, prior["dot"], prior["project"],
              ("3.14e-52828", "2.92e-6339"))
    norm = 8*arb.pi()**2
    for row in ROWS:
        lip = sum(abs(ball(entry)) for _, matrix in (sm, *scalar)
                  for entry in prior["project"](row, matrix))/(100*norm)
        require(lip < ball(".25"), "gauge Taylor step Lipschitz bound")
    state, = prior["evolve"](flow, (t,))
    certify_readout("pure gauge", state, center, t, charges,
                    ((".000183", ".000440", ".000271"), ".000032", ("28.1805", "28.1830"),
                     ("57344054230310", "57344054230312"), ("2.09e-25", "2.71e-21"),
                     ("429000", "432000")))

    t = ball(TOP_TIME)
    center = TOP_CENTER
    tails = full_tail(t, center, charges, gram_constants, sectors, prior["dot"],
                      prior["project"], ("2.48e-52841", "7.81e-6341"))
    flow = top_replay["AngleTopFlow"](reps, sectors, box(center-RHO, center+RHO),
                                      box(*Y_TOP), c, d, *tails, ball(EPS))
    state, = flow.evolve((t,))
    certify_readout("gauge plus top", state, center, t, charges,
                    ((".000211", ".000502", ".000311"), ".000049", ("28.197", "28.204"),
                     ("57336944008428", "57336944008431"), ("2.18e-25", "2.83e-21"),
                     ("438000", "441000")))


def certify_moving_windows(moving):
    # Reuse the public clock and the finite Fejer-weight proof after translation.
    require(moving["R"]*moving["L"]**2 == 40, "original normalization")
    length = int(2/RHO)
    require(length*RHO == 2, "integer Fejer length")
    r = F(40, length**2)
    log_h = length//5
    width_over_h = 10**5*length
    log_b = 10**3*length
    require(2*(arb.pi()*ball(RHO)).sin()**2 > ball(r), "positive weight lies in strip")
    support = (ball(r/2).sqrt().asin())/arb.pi()
    inside(support, ("7.117e-15", "7.118e-15"), "positive-weight support radius")
    require(2*RHO < TOP_CENTER-GAUGE_CENTER and RHO < GAUGE_CENTER
            and TOP_CENTER+RHO < F(1, 2), "four disjoint strips on the circle")

    def theta(d):
        return (1-ball(F(d, 1734))).acos()

    v_ang = theta(804)-theta(724)
    a_ang = theta(724)-theta(244)
    inside(v_ang, (".055", ".056"), "d angular frequency")
    inside(a_ang, (".412", ".413"), "u angular frequency")
    inside(2*a_ang/v_ang, ("14.80", "14.81"), "integer separation")
    require(ball(".055")*ball(".19") > ball(".01"), "nonzero frequency lower bound")
    freq_max = 23*10**12
    require(2*length*ball(".056")+2*ball(".413") < freq_max, "frequency ceiling")

    c0 = (r*F(length*(2*length**2+1), 3)-length)/2
    l1 = 42*length**2
    peak = 40*length**2
    require(c0 > F(77, 6)*length, "zero Fourier coefficient")
    require(l1 < F(7, 2)*length*c0, "Fourier l1-to-mean ratio")
    require(log_h > freq_max+4, "prime power support width less than one")
    require(2*ball(-log_h).exp() < ball(".01"), "gamma term removes nonzero characters")
    require(log_b >= 2*log_h+freq_max+4 and log_b > 64, "gamma and pole tails")
    require(log_h+ball(width_over_h).log()+arb(2).log() < log_b, "moving window positive")
    require(c0/2-F(20*l1, log_b)-F(800*l1, width_over_h) > 5*length,
            "positive in-window sum")
    require(F(5*length, peak) == F(1, 8*length), "count per sign")
    print("rho", RHO, "support radius", support.str(12), "L", length, "r", r)
    print("log h", log_h, "W/h", width_over_h, "min log B", log_b)
    print("per-sign hit count > h*log(B)/", 8*length,
          "; same-prescription Haar", 4*RHO, "; union Haar", 8*RHO)


def main():
    ctx.prec, ctx.threads = 256, 1
    prior, top, moving = (load(name, PINS[name]) for name in (GAUGE, TOP, MOVING))
    certify_physics(prior, top)
    certify_moving_windows(moving)


if __name__ == "__main__":
    main()
