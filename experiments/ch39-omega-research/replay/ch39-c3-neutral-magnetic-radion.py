"""Arb certificate for the C3 angle, neutral magnetic log and mixed Hessian."""

from fractions import Fraction as F
from hashlib import sha256
from itertools import product
from pathlib import Path
from runpy import run_path

from flint import arb, ctx

ANGLE = (F("6.790266"), F("6.790273"))
TOP = (F(".8573"), F(".8659"))
TIME = F("26.65036")
M0 = 2 * 10**16
MASS = 10**9
T = F(29, 21)
HERE = Path(__file__).resolve().parent
SOURCES = {
    "ch39-berend-c3-all-temperature.py":
        "d3ba92832a3aa4159c0cd77a427cd3dcce1934f3e4511d038a74f7c185a20789",
    "ch39-c5-wall-angle-all-scale.py":
        "1014a2902d46dc581d229c0875af5df2d7c34e1b921710662c9d77867a088aef",
}


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def load(name):
    path = HERE / name
    require(sha256(path.read_bytes()).hexdigest() == SOURCES[name], name)
    return run_path(str(path))


def ball(x):
    x = F(x)
    return arb(x.numerator) / x.denominator


def box(lo, hi):
    return ball(lo).union(ball(hi))


def partition(s):
    e = (3*s/2).exp()
    p = 7*e/(7*e+12)
    response = (3*p-1)/2
    slope = 9*p*(1-p)/4
    log_z = ((7*s.exp() + 12*(-s/2).exp())/19).log()
    return p, response, slope, log_z


def check_angle_and_hessian(c3, fields):
    pi = arb.pi()
    coupling = ball(F(MASS, M0))
    temperature = ball(T)
    require(c3["shell_multiplicities"]() == (7, 6), "C3 multiplicities")
    curvature, _, _ = c3["load_source"](*c3["WALL"])["curvature"](pi, coupling)
    require(ball("18.2125926048") < curvature < ball("18.2125926051"), "wall curvature")
    variation = c3["load_source"](*c3["VARIATION"])["variation"]
    inner = ball("93.49e-9")
    drift = variation(inner, pi, 2214, 40518)
    sinc_error = variation(inner, pi, 2214, 40518, sinc=True)
    require(drift < ball("2.46e-8") and sinc_error < ball("1.66e-8"), "C3 inner drift")
    force = 2*pi*coupling
    min_response = arb(1)/4 - (3*arb(1)/8)*(arb(12)/7).log()
    require(force*(pi*inner).cos()/inner*min_response - sinc_error > ball(".157"),
            "whole-circle certificate's curvature floor")
    matter = curvature + arb(0, (ball("1e-6") + drift).abs_upper())

    for endpoint, sign in zip(ANGLE, (-1, 1), strict=True):
        d = ball(endpoint/10**9)
        h = 2*(pi*d).sin()
        _, response, _, _ = partition(h/(temperature*coupling))
        require(sign*(matter - force*(pi*d).cos()*response/d) > 0, "fixed-T slope face")

    d = box(*(x/10**9 for x in ANGLE))
    h = 2*(pi*d).sin()
    s = h/(temperature*coupling)
    p, response, slope, log_z = partition(s)
    # The minimum phase quadratic form is in the direction of the weighted mean.
    phase = coupling*h*(response - 3*s*(1-p)/4)
    require(phase > ball("3e-16"), "weighted phase Hessian floor")
    thermal_radial = temperature*coupling**2*(12*log_z - 5*s*response - s*s*slope)
    thermal_mixed = coupling*2*pi*(pi*d).cos()*(response-s*slope)
    require(abs(thermal_radial) < ball("1e-13") and abs(thermal_mixed) < force,
            "thermal radial and mixed powers")

    # The winding-diameter bounds give 160*zeta(2)+80*zeta(4)<500.
    winding = 160*(1+F(1)) + 80*(1+F(1, 3))
    require(winding < 500, "absolute weighted and unweighted winding sums")
    massive = tuple((abs(q), w*c*n) for q, w, c, n, m in fields if m)
    require(sum(n for _, n in massive) == 153 and
            sum(w*c*n for _, w, c, n, _ in fields) == 168, "scalar field counts")
    integral_sum = 2*ball(winding)/pi**6
    scalar_norm = 1/(16*arb(5).sqrt())
    scalar_radial = scalar_norm*12*coupling**2*sum(n for _, n in massive)*integral_sum
    scalar_mixed = scalar_norm*2*coupling**2*2*pi*sum(q*n for q, n in massive)*integral_sum
    mix = force + scalar_mixed
    require(mix < ball("3.15e-7"), "full mixed Hessian upper bound")

    # Both inherited spin 0011 and its conjugate use a half twist on the zero plane.
    # The square length is (4x^2+2xy+4y^2)/3, bounded below by x^2+y^2.
    for sign in (-1, 1):
        twist = (F(1, 2)+sign*F(1, 6), F(1, 2)+sign*F(1, 3))
        lengths = []
        for n, k in product(range(-1, 2), repeat=2):
            x, y = n+twist[0], k+twist[1]
            lengths.append((4*x*x+2*x*y+4*y*y)/3)
        require(min(lengths) == F(2, 9), "exact auxiliary mass gap")

    k = arb(3).sqrt()/(2*pi)
    c = pi*ball(F(3, 5)).sqrt()
    heat_coeff = -c*k**3/45
    single_log = -2*heat_coeff/(16*pi**2)
    require((heat_coeff + 1/(40*arb(5).sqrt()*pi**2)).contains(0), "single-pair heat coefficient")
    require(ball(".00001434714") < single_log < ball(".00001434715"), "one copy log coefficient")
    # One vectorlike eight-dimensional Dirac field gives two positive towers.
    spectral_log = 2*single_log
    beta = spectral_log/4
    radial = 16*(spectral_log-beta) - scalar_radial - abs(thermal_radial)
    schur = radial - mix**2/ball(".157")
    require(schur > ball(".00034433"), "positive post-elimination radion curvature")

    # Remove the value of the nonlocal terms at M0,d* from c by exact translation.
    slope_error = (temperature*coupling**2*abs(2*log_z-s*response)
                   + scalar_norm*2*coupling**2*sum(n for _, n in massive)*integral_sum)
    require(slope_error < ball("1e-13"), "normalized endpoint coefficient error")
    g8_squared = 6*pi**2/(arb(5).sqrt()*beta)
    g4_squared = arb(5).sqrt()*g8_squared/(2*pi)**4
    maximal_beta = spectral_log + (scalar_radial+abs(thermal_radial))/16
    require(3/(8*pi**2*maximal_beta) > 1300, "necessary coupling for any stable unit-charge flux")
    require(g8_squared > 10**6 and g4_squared > 5000, "unit-charge gauge-coupling cost")

    # The auxiliary free determinant has positive Fourier coefficients C_m.
    # At a=(1/3,1/6), only residues 4 and 5 oppose the (1,0) slope.
    width = 8
    adverse = sum(
        i * F(4, 4*i*i + 4*j*j - 2*i*j)**3
        for i in range(1, width+1) for j in range(-width, width+1)
        if (2*i+j) % 6 in (4, 5)
    )
    require(adverse + F(8, width**3) < F(11, 100), "free auxiliary twist is not stationary")

    print("angle in (6.790266, 6.790273) nanocycles; normalized angular Hessian > 0.157")
    print("phase Hessian > 3e-16 times the positive weighted phase norm")
    print("minimum auxiliary mass squared = (2/9) M^2; single-copy B:", single_log.str(14))
    print("scalar |P U| bound:", scalar_radial.str(10), "thermal P W:", thermal_radial.str(10))
    print("normalized mixed Hessian bound:", mix.str(12), "Schur lower bound > 0.00034433")
    print("normalized tuned endpoints a = B_total/8, c_eff = -3 B_total/8, each within 1.25e-14")
    print("free auxiliary zero-plane twist: adverse slope < 0.11 times the (1,0) contribution")
    print("g8^2 M0^4 for auxiliary flux alone:", g8_squared.str(12), "g4^2:", g4_squared.str(12))


def fixed_time_flow(flow, top):
    # The inherited derivative routine supplies the zero-layer Taylor coefficients.
    # Its full-tower forcing and Lipschitz bounds apply to the entire angle box.
    lo, hi = ANGLE
    scaled_kk = F(flow.kk, flow.mu0*10**9)
    masses = tuple(box(F(m*m, flow.mu0**2)+2*(q*scaled_kk*lo)**2,
                       F(m*m, flow.mu0**2)+2*(q*scaled_kk*hi)**2)
                   for q, _, _, _, m in flow.fields)
    state = (*flow.initial[:-1], 2*box(*top).log())
    step = F(1, 128)
    count = TIME // step
    for n in range(count+1):
        start = n*step
        h = ball(min(step, TIME-start))
        t = ball(start)
        require(0 < h <= ball(step), "fixed-time dyadic step")
        tube = tuple(x + arb(0, flow.pad) for x in state)
        require(all(a > 10 for a in tube[:3]) and tube[-1] < 0, "physical flow tube")
        speed, _, third = flow.derivatives(t.union(t+h), tube, masses, 2)
        require(all(h*(abs(v)+flow.eps) < flow.pad for v in speed), "first exit")
        first, second = flow.derivatives(t, state, masses, 1)
        error = arb(0, (flow.eps*h*(h/4).exp()).abs_upper())
        state = tuple(x+h*(v+h*(acc/2+h*jerk/6))+error
                      for x, v, acc, jerk in zip(state, first, second, third, strict=True))
    p, r = state[3:5]
    return max(*(abs(x).upper() for x in (p, p/2-r, p/2+r))), min(x.lower() for x in state[:3])


def main():
    ctx.prec, ctx.threads = 192, 1
    c3 = load("ch39-berend-c3-all-temperature.py")
    c5 = load("ch39-c5-wall-angle-all-scale.py")
    require(c5["DOMAIN"][0] <= ANGLE[0] < ANGLE[1] <= c5["DOMAIN"][1] and
            c5["TOP"] == TOP, "source parameter domains")
    flow = c5["make_flow"]()
    require(flow.kk == M0 and {field[-1] for field in flow.fields} == {0, MASS}, "physical scales")
    check_angle_and_hessian(c3, flow.fields)
    mid = sum(TOP)/2
    results = [fixed_time_flow(flow, band) for band in ((TOP[0], mid), (mid, TOP[1]))]
    spread = max(value for value, _ in results)
    floor = min(value for _, value in results)
    print("fixed log scale 26.65036: spread upper", spread.str(14), "gauge floor", floor.str(12))
    require(spread < ball(".000385307") and floor > ball("25.70"), "fixed-scale full-top tolerance")


if __name__ == "__main__":
    main()
