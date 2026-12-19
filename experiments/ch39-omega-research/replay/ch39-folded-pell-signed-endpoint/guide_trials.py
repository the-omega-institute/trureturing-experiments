"""R524 rational trial and #3783 guide helpers."""
from decimal import Decimal, localcontext
from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path
import sys

LANDED = Path(__file__).resolve().parent.parent / "ch39-folded-pell-global-tail"
GRID = 10**120
SCALE = 10**80

def arithmetic():
    sys.path.insert(0, str(LANDED))
    import interval_guide as enclosure

    if hasattr(enclosure, "configure_grid"):
        enclosure.configure_grid(GRID)
    else:
        enclosure.GRID = GRID
        enclosure.ONE = enclosure.Box.make(1)
    enclosure.audit_grid()
    return run_path(str(LANDED / "replay.py"))


def rounds(lower, upper, scale=SCALE):
    return [(lower * scale).__floor__(),
            (upper * scale).__ceil__()]


def decimal_score(word, inlet, c, e):
    ratio = inlet
    s = t = h = Decimal(0)
    for row in word:
        p = ratio**2 / (1 + ratio**2)
        if row == "3":
            sign, a, d, j, g = 1, Decimal(1), c, t, h
            ratio *= c
        else:
            sign = 1 if row == "1" else -1
            correction, den = 1 + sign*e*h, 1 + e*t
            a, d, j, g = (1-e)/den, correction/den, (e+t)/den, (e+sign*h)/correction
            ratio *= correction / (1-e)
        mass = 1-s**2
        y = mass*p*d**2
        z = mass*((1-p)*a**2 + p*d**2)
        s, t, h = 2/(1+z)-1, (j**2+g**2*y)/(1+z), sign*j*g
    balance = 8 - 4*(ratio-1)**2/(1+ratio**2)
    return balance*(1-s**2)/(1+t)**2


def choose_inlet(word, eta):
    # Decimal secant search only proposes a rational trial point.
    with localcontext() as context:
        context.prec = 110
        c = 1 - Decimal(eta.numerator)/Decimal(eta.denominator)
        e = (1-c)/(1+c)
        centers = word.count("3")
        nominal = c**centers / (1-e)**(len(word)-centers)
        inlet = Decimal("1.00156") / nominal
        previous = None
        for _ in range(14):
            step = inlet * Decimal("1e-32")
            derivative = (decimal_score(word, inlet+step, c, e)
                          - decimal_score(word, inlet-step, c, e))/(2*step)
            if abs(derivative * inlet) <= Decimal("1e-51"):
                return Q(round(inlet * nominal * 10**100), 10**100)
            correction = derivative * inlet**2 / 4
            if previous is not None and derivative != previous[1]:
                correction = -derivative*(inlet-previous[0])/(derivative-previous[1])
            previous = inlet, derivative
            inlet += correction
    raise AssertionError((word, "trial search did not converge"))


def trial(model, word, eta, inlet=None):
    """Use a rational trial inlet and certify its score and slope."""
    inlet = choose_inlet(word, eta) if inlet is None else Q(inlet)
    assert inlet > 0
    ratio, score, slope, _ = model["guide_score"](word, model["I"].make(inlet), eta)
    assert max(abs(slope.lo), abs(slope.hi)) <= GRID // 10**45
    window = model["R_WINDOW"]
    assert window.lo <= ratio.lo <= ratio.hi <= window.hi
    deviation = Q(max(abs(slope.lo), abs(slope.hi)), GRID)
    penalty = Q(5, 3) * deviation**2
    assert 0 <= penalty < 1
    return {
        "inlet": str(inlet),
        "ratio_e80": rounds(Q(ratio.lo, GRID), Q(ratio.hi, GRID)),
        "slope_abs_upper_e80": (deviation * SCALE).__ceil__(),
        "lower": Q(score.lo, GRID),
        "upper": Q(score.hi, GRID) / (1 - penalty),
    }
