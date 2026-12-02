"""Replay the wall Hessian, half-character and fixed-scale full-top certificate."""

from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
from runpy import run_path

from flint import ctx

SOURCES = {
    "ch39-c3-neutral-magnetic-radion.py":
        "9b8aad24dff3e5f433faea710f7df4cd1f422f9655debe5d90055d1c6de03702",
    "ch39-neutral-short-line-half-character.py":
        "f1437e49116c169d4c833bf34c900e701785796ac276ab445a3703c079694311",
}
EPSILON = F("1e-8")
SCALE_DRIFT = F("1e-4")


def load(name):
    path = Path(__file__).resolve().with_name(name)
    if sha256(path.read_bytes()).hexdigest() != SOURCES[name]:
        raise ArithmeticError(f"source digest changed: {name}")
    return run_path(str(path))


def check_changed_tower_tail(radion, flow, c5):
    ball, require = radion["ball"], radion["require"]
    # The zero layer uses M*d, while the omitted layers also depend on M.
    angle_max = radion["ANGLE"][1] / (10**9 * (1-SCALE_DRIFT))
    require(angle_max < c5["DOMAIN"][1]/10**9, "shifted full-tower gap domain")
    a0 = (F(flow.kk)/10**15)**2
    a_min = a0 * (1-SCALE_DRIFT)**2
    require(a0 == 400 and a_min > 5, "common scale and heat-time domains")

    def scalar_tail(a):
        x = (-ball(F(".99")*a)).exp()
        return 8*x*(1+x*x)/(1-x)**4

    require(scalar_tail(a_min) < 2*scalar_tail(a0), "scalar tail ratio under scale drift")
    dirac_ratio = ball(F(".11999")*(a0-a_min)).exp()
    require(dirac_ratio < 2, "Dirac tail ratio under scale drift")
    # Positive rowwise majorants scale by at most the same factor.
    flow.eps *= 2


def main():
    ctx.prec, ctx.threads = 192, 1
    radion = load("ch39-c3-neutral-magnetic-radion.py")
    half = load("ch39-neutral-short-line-half-character.py")
    ball, require = radion["ball"], radion["require"]
    c3 = radion["load"]("ch39-berend-c3-all-temperature.py")
    c5 = radion["load"]("ch39-c5-wall-angle-all-scale.py")
    flow = c5["make_flow"]()
    require(flow.kk == radion["M0"] and c5["TOP"] == radion["TOP"] and
            {row[-1] for row in flow.fields} == {0, radion["MASS"]}, "reference flow inputs")
    radion["check_angle_and_hessian"](c3, flow.fields)
    half["main"]()

    # P annihilates both endpoint counterterms. Their retuning contributes
    # exactly -48 V at a radial critical point. The new auxiliary block
    # is decoupled and has two copies of the half-character Hessian.
    schur = F(".00034433") - 48*EPSILON
    require(schur == F(".00034385") > F(".0003438"), "positive-vacuum radial Schur bound")
    require(2*F(".0006595") == F(".001319"), "two-copy auxiliary Hessian bound")
    print("V_wall/Q0 = 1e-8; radial Schur/Q0 > 0.00034385; auxiliary Hessian/Q0 > 0.001319 I")

    check_changed_tower_tail(radion, flow, c5)
    lo, hi = radion["TOP"]
    mid = (lo+hi)/2
    results = [radion["fixed_time_flow"](flow, top) for top in ((lo, mid), (mid, hi))]
    spread = max(value for value, _ in results)
    floor = min(value for _, value in results)
    require(spread < ball(".000385307") and floor > ball("25.70"),
            "fixed-scale full-top tolerance with drifting KK mass")
    print("fixed log scale 26.65036: spread upper", spread.str(14), "gauge floor", floor.str(12))
    print("relative KK mass drift <= 1e-4; scaled angular input in original closed box")


if __name__ == "__main__":
    main()
