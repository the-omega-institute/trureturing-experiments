#!/usr/bin/env python3
"""Certify a fixed-mass Wilson instability and preserve six full-top witnesses."""

from fractions import Fraction
from hashlib import sha256
from pathlib import Path
from runpy import run_path

from flint import arb, ctx

HERE = Path(__file__).resolve().parent
M_KK = 2*10**16
MASS = M_KK//2
CHARGE = 6
RANK = 4
DIRAC_FACTOR = 2
TOWERS = 80
ANGLE_BAND = "93.49e-9"
EXPANDED_BAND = "1e-5"
ORIGINAL_CURVATURE_CAP = "33.889"

PAIR_SOURCE = "ch39-three-scale-reflected-zero-pairs.py"
OUTER_SOURCE = "ch39-two-fixed-mass-actual-zeros.py"
GROUP_SOURCE = "ch39-adjacent-fixed-kk-coupled-two-loop-threshold-flow.py"
SOURCES = {
    PAIR_SOURCE: "9b2a8ed01d3855e841b8c79a0f9aa55bb5cef98a2ab6a3b333d6f5dc39171473",
    OUTER_SOURCE: "674c5728b57fd65c313c098069693a6f127e72a6e6bf361a91399182f95868e6",
    GROUP_SOURCE: "1eb4217abf64e6b6be38a20cf39a8ce4355d8a4163844f3d20b2d48e8dd4d883",
}


def require(condition, label):
    if not condition:
        raise ArithmeticError(label)


def fixed_source(name):
    path = HERE/name
    require(sha256(path.read_bytes()).hexdigest() == SOURCES[name], f"source digest: {name}")
    return run_path(str(path))


def short_winding_curvature():
    pi = arb.pi()
    k = 3/(2*arb(5).sqrt()*pi**6)
    charge_moment = DIRAC_FACTOR*RANK*CHARGE**2
    q_star = arb(4)/5
    massive_exponent = (arb(MASS)/M_KK)**2*pi**2*q_star

    # v^3 exp(-v) increases up to v=3 and then decreases.
    # exp(-massive_exponent/v) increases across the entire interval.
    count = 256
    step = arb(2)/count
    lower, upper = arb(0), arb(0)
    for i in range(count):
        left = 2+i*step
        right = left+step
        left_value = left**3*(-left).exp()
        right_value = right**3*(-right).exp()
        low, high = (left_value, right_value) if i < count//2 else (right_value, left_value)
        lower += low*(-massive_exponent/left).exp()
        upper += high*(-massive_exponent/right).exp()
    lower *= step/6
    upper *= step/6
    require(arb("0.21594282") < lower < upper < arb("0.21660931"), "attenuation on [2,4]")

    # For w = +/-e_3, +/-e_4 the short-line character has square 1.
    short_weight = 4/q_star**4
    factor = charge_moment*k*short_weight
    require((TOWERS-1)*factor*upper < arb(ORIGINAL_CURVATURE_CAP), "79 with this truncation")
    require(TOWERS*factor*lower > arb("33.90223"), "80 with this truncation")
    print(f"Mass attenuation on [2,4] is between {lower.str(13)} and {upper.str(13)}.")
    print(f"80 towers give zero-angle curvature < -{(TOWERS*factor*lower).str(13)}.")

    # The massless absolute second-moment tail also bounds the massive tail.
    cutoff = 10**6
    near_sum = 20*(1+arb(cutoff).log())+arb(25)/2  # zeta(3) < 5/4
    far_sum = arb(40)/cutoff**2+arb(10)/cutoff**4
    for radius, variation_cap, curvature in (
        (ANGLE_BAND, "5e-7", "0.013"),
        (EXPANDED_BAND, "0.005645", "0.0075"),
    ):
        near = 8*(2*pi*CHARGE*arb(radius))**2*near_sum
        variation = TOWERS*charge_moment*k*(near+2*far_sum)
        require(variation < arb(variation_cap), f"curvature variation on {radius}")
        combined = arb(ORIGINAL_CURVATURE_CAP)-TOWERS*factor*lower+variation
        require(combined < -arb(curvature), f"strict negative curvature on {radius}")
        print(f"|d| <= {radius}: curvature variation < {variation_cap}, F_total'' < -{curvature}.")

    require(TOWERS*CHARGE**2 == 2880 > 37, "integer hypercharge budget")
    require(DIRAC_FACTOR == 2 and RANK == 2*2 and MASS == 10**16, "free tower normalization")


def check_running(pairs, outer, groups):
    pi = arb.pi()
    f = Fraction
    b, matrix = groups["dirac_group"](((CHARGE, 1, 1),))
    require(b == (f(4, 5), 0, 0), "Dirac one-loop coefficients")
    require(matrix == ((f(36, 25), 0, 0), (0, 0, 0), (0, 0, 0)), "Dirac two-loop coefficients")

    # Nonzero coordinates of a translated lattice point can be bounded by
    # k-1/2 after translating the twist into [-1/2,1/2]^4.
    def trace_cap(mu):
        a = (arb(M_KK)/mu)**2
        x = (-a/4).exp()
        return RANK*((1+x)/(1-x))**4*(-a/4).exp()

    require(trace_cap(10**15) < 5*(-arb(100)).exp(), "direct weight to 1e15 GeV")
    mu_cap = 483000000000000
    weight = trace_cap(mu_cap)
    require((arb(MASS)/mu_cap)**2 > arb("428.65") and weight < arb("2.76e-186"),
            "full winding-independent heat weight at the six scales")

    a_min = 9
    c_top = tuple(map(arb, ("1.7", "1.5", "2")))
    scalar_rows = []
    for q, weak, color, copies, _ in outer["FIELDS"]:
        index, casimir = groups["invariants"](q, weak, color)
        scalar_rows.append(tuple(
            tuple(copies*index[i]*(4*casimir[j]+(f(2, 3)*groups["ADJOINT"][i] if i == j else 0))
                  for j in range(3)) for i in range(3)
        ))
    old_fermions = tuple(groups["dirac_group"]((rep[:3],))[1] for rep in outer["FIELDS"][:5])
    for i, c in enumerate(c_top):
        row_sum = (sum(map(abs, groups["SM_MATRIX"][i]))
                   + 2*sum(sum(map(abs, row[i])) for row in scalar_rows)
                   + sum(sum(map(abs, row[i])) for row in old_fermions))
        lipschitz = arb(str(row_sum))/(8*pi**2*a_min**2)+c*arb(1).exp()/(32*pi**3)
        require(lipschitz < arb("0.083"), "full old gauge row Lipschitz bound")
    top_lipschitz = ((arb(9)/2*arb(1).exp()+4*pi*arb("11.1")/a_min**2)/(8*pi**2))
    require(top_lipschitz < arb("0.177") < arb("0.5"), "full old top row Lipschitz bound")

    per_tower = (arb(str(b[0]))/(2*pi)+arb(str(matrix[0][0]))/(8*pi**2*a_min))
    require(TOWERS*per_tower < 11, "total coefficient per added heat weight")
    forcing = TOWERS*per_tower*weight
    end = arb(outer["STOP"])
    require(0 < end < 27 and 1000*end.exp() < mu_cap, "longest matching scale")
    amplification = 2*((end/2).exp()-1)
    spread_error = 2*forcing*amplification
    require(forcing < arb("2.86e-185") and spread_error < arb("8e-179"),
            "continuum Gronwall bounds")
    # Include the original grid estimate and an additional uniform 1e-17
    # per-tower heat error for the free lattice discretization.
    grid_error = 2*(1100*arb("1e-17")+3*arb("1e-80"))*amplification
    require(grid_error < arb("4e-8"), "common-grid spread error")

    data = []
    for _, stop, n, _, _, bounds, cap in pairs["WITNESSES"]:
        data.append((n, stop, bounds, cap))
    for n, _, _, _, bounds, _ in outer["ZEROS"]:
        data.append((n, outer["STOP"], bounds, outer["CERTIFIED_CAPS"][n][-1]))
    require({row[0] for row in data} == {
        11261467729, 17407131733, 8533062591, 9246927185, 1665780304, 2852211511,
    }, "six fixed actual ordinals")
    for n, stop, bounds, cap in data:
        left, right = map(arb, bounds)
        require((0 < left < right < arb(ANGLE_BAND) or -arb(ANGLE_BAND) < left < right < 0),
                f"signed angle in the strict curvature band at {n}")
        require(0 < f(stop) <= f(outer["STOP"]), f"scale at {n}")
        margin = arb("0.001")-arb(cap)
        require(margin >= arb("0.000211555") and margin > spread_error+grid_error,
                f"full-top margin at {n}")
        print(f"{n}: t={stop}, old cap {cap}, new continuum error < 8e-179, "
              f"common-grid error < 4e-8, margin > {(margin-arb('4e-8')).str(12)}.")

    require(RANK*TOWERS*b[0] == 256, "fully active zero-momentum one-loop coefficient")
    require(RANK*TOWERS*matrix[0][0] == f(2304, 5), "fully active zero-momentum two-loop coefficient")
    effective_at_mass_lower = 256*(-1-8*(CHARGE*arb(ANGLE_BAND))**2).exp()
    require(effective_at_mass_lower > 94, "zero-momentum one-loop heat contribution at mass")
    print("At mu=m, the zero-momentum layers alone contribute Delta b_1(heat) > 94.")


def main():
    ctx.prec, ctx.threads = 160, 1
    short_winding_curvature()
    check_running(fixed_source(PAIR_SOURCE), fixed_source(OUTER_SOURCE), fixed_source(GROUP_SOURCE))


if __name__ == "__main__":
    main()
