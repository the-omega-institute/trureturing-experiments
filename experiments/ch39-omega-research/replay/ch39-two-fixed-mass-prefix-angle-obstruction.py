#!/usr/bin/env python3
"""Certify fixed-scale, full-top mismatch on closed short-line angle cells."""

from fractions import Fraction
from hashlib import sha256
from pathlib import Path
from runpy import run_path

from flint import arb, ctx

HERE = Path(__file__).resolve().parent
UNIT = Fraction(1, 10**12)
ANCHOR_CAP = 1874*UNIT
ANGLE_CAP = 5300*UNIT
CURVATURE_RADIUS = 93490*UNIT
CURVATURE_LO = Fraction("4.25661")
CURVATURE_HI = Fraction("33.88854")
FAR_FLOOR = Fraction("0.0081858")
FLOW = "ch39-two-fixed-mass-actual-zeros.py"
WINDINGS = "ch39-fixed-crossing-wilson-hessian-on-flat-holonomy-torus.py"


def ball(value):
    q = Fraction(value)
    return arb(q.numerator)/q.denominator


def load(name, digest):
    path = HERE / name
    if sha256(path.read_bytes()).hexdigest() != digest:
        raise RuntimeError(f"source digest: {name}")
    return run_path(str(path))


def certify_energy(model):
    require = model["require"]
    windings = load(WINDINGS, "b9ace567691c065bb28d5283cddabc4341d25004bdc81708d94b86201da85bf9")
    diameter = 12
    shells, _ = windings["winding_shells"](diameter)
    require(sum(shells.values()) == 122460 and min(shells) == 4, "J=12 winding coverage")
    # Permutation symmetry replaces the mean of the squared character by q_*/2.
    moments = tuple((arb(5)/length, count) for length, count in shells.items())
    finite = sum(count*q**3 for q, count in moments)/2
    tail = 4*(Fraction(10, diameter**2)+Fraction(5, 2*diameter**4))
    # This is the full moment after the loss factor sqrt(q_*) from the mass.
    massive_moment = sum(count*q**2*q.sqrt() for q, count in moments)/2
    massive_moment += 2*arb(2).sqrt()*ball(Fraction(20, diameter)+Fraction(10, 3*diameter**3))

    fields = model["FIELDS"]
    dirac, heavy, light = (
        sum(8*w*c*q*q for q, w, c, _, _ in fields[:5]),
        sum(n*w*c*q*q for q, w, c, n, m in fields if m),
        sum(n*w*c*q*q for q, w, c, n, m in fields if not m),
    )
    fourth = (sum(8*w*c*q**4 for q, w, c, _, _ in fields[:5])
              +sum(n*w*c*q**4 for q, w, c, n, _ in fields))
    require((dirac, heavy, light, fourth) == (960, 1194, 60, 40518), "charge moments")
    pi = arb.pi()
    winding_factor = 6/(16*arb(5).sqrt()*pi**8)
    second_factor = winding_factor*(2*pi)**2
    mass = Fraction(10**9, model["KK"])
    # Gamma(7/2)/Gamma(4) = 5 sqrt(pi)/16.
    mass_loss = second_factor*heavy*ball(mass)*pi*(5*pi.sqrt()/16)*massive_moment
    lower_at_zero = second_factor*((heavy+light-dirac)*finite-dirac*ball(tail))-mass_loss
    upper = second_factor*(heavy+light+dirac)*(finite+ball(tail))

    split = 10**6
    variation = (
        winding_factor*(2*pi)**4*ball(CURVATURE_RADIUS**2)*fourth*8
        *(20*(1+arb(split).log())+10*arb(3).zeta())
        +second_factor*(heavy+light+dirac)*32*ball(Fraction(10, split**2)+Fraction(5, 2*split**4))
    )
    lower = lower_at_zero-variation
    require(lower > ball(CURVATURE_LO) and upper < ball(CURVATURE_HI), "uniform curvature")

    # The global floor is from 655776a7. The anchor and inner gauge band use 68d558e8.
    anchor_energy = CURVATURE_HI*ANCHOR_CAP**2/2
    require(FAR_FLOOR*CURVATURE_RADIUS**2 > anchor_energy, "exclude the outer arc")
    require(CURVATURE_LO*ANGLE_CAP**2/2 > anchor_energy, "exclude the outer near segment")
    print("Curvature lower", lower.lower().str(13), "upper", upper.upper().str(13), flush=True)
    print("Anchor energy <", ball(anchor_energy).str(12),
          "and outer arc energy >=", ball(FAR_FLOOR*CURVATURE_RADIUS**2).str(12), flush=True)


def certify_inputs(model):
    require = model["require"]
    for name, digest in model["DIGESTS"].items():
        model["check_source"](name, digest)
    body = run_path(str(HERE / model["BODY"]))
    table = run_path(str(HERE / model["FIELD_SOURCE"]))
    top = body["top"]
    name = "ch39-adjacent-fixed-kk-coupled-two-loop-threshold-flow.py"
    source = body["checked_source"](name, top["prior"]["SOURCES"][name])
    fields = model["FIELDS"]
    family = tuple(field[:3] for field in fields[:5])
    expected = tuple((*rep, 9+n, 10**9) for rep, n in zip(family, table["HEAVY"], strict=True))
    expected += tuple((*rep, n, 0) for rep, n in zip(family, table["LIGHT"], strict=True) if n)
    require(fields == expected and family == ((1, 2, 3), (-4, 1, 3), (2, 1, 3), (-3, 2, 1), (6, 1, 1)),
            "fixed spectrum and mass table")
    require((model["M0"], model["KK"], model["STOP"]) == (1000, 2*10**16, "26.90320645"),
            "fixed scale and mass units")
    require(top["GAUGE_INPUT"] == ("0.467453", "0.63811", "1.0583")
            and top["Y_TOP"] == ("0.8573", "0.8616", "0.8659"), "fixed low-energy inputs")
    require(model["ROWS"][4] == (0, 1, -1), "direct D23 coordinate")
    sectors = ((source["SM_BETA"], source["SM_MATRIX"]),
               *(body["scalar_coefficients"](row[:3], row[3], source) for row in fields),
               *(source["dirac_group"]((rep,)) for rep in family))
    c, d = top["top_coefficients"](source)
    end = arb(model["STOP"])
    mu = model["M0"]*end.exp()
    require(482963273787050 < mu < 482963273787051, "fixed matching scale")
    tails = model["spectral_tails"](body, top, end)
    flow = model["make_flow_class"](top, sectors, c, d, *tails)
    return flow, end, top["box"]("0.8573", "0.8659")


def main():
    ctx.prec, ctx.threads = 192, 1
    model = load(FLOW, "674c5728b57fd65c313c098069693a6f127e72a6e6bf361a91399182f95868e6")
    require = model["require"]
    flow, end, top_band = certify_inputs(model)
    certify_energy(model)
    nodes = (1874, 2025, 2188, 2364, 2554, 2760, 2982, 3222, 3481, 3761, 4064, 4391, 4745, 5127, 5300)
    require(nodes[0]*UNIT == ANCHOR_CAP and nodes[-1]*UNIT == ANGLE_CAP
            and ANGLE_CAP < Fraction(model["RADIUS"]), "closed endpoints and spectral radius")
    for left, right in zip(nodes[:-1], nodes[1:], strict=True):
        lo, hi = left*UNIT, right*UNIT
        require(0 < lo < hi, "ordered adjacent closed cells")
        angle = ball(lo).union(ball(hi))
        # Reflection preserves every zero-layer mass. The uniform omitted-mode
        # forcing bound is valid for each sign separately for every allowed A.
        state = flow(angle, top_band).end_state(end)
        require(all(a > 10 for a in state[:3]), "positive gauge values at the fixed scale")
        d23 = state[4]
        require(d23 < ball("-0.1"), f"closed cell D23 bound: [{left}, {right}]")
        print(f"[{left},{right}] * 10^-12 turns: D23 upper={d23.upper().str(12)}", flush=True)
    print(f"All {len(nodes)-1} closed absolute-angle cells: D23 < -0.1.", flush=True)


if __name__ == "__main__":
    main()
