"""Rational a posteriori certification of a nonlocal viscosity-trace corner."""

from argparse import ArgumentParser
from fractions import Fraction as Q
from hashlib import sha256
from math import factorial, isqrt
from pathlib import Path
from runpy import run_path


SOURCE_SHA = "0ba7180ee96977ea65bab1343afb7b7c1bc957f1d84ada7ef53a8b2c1070e7ea"
SCALE = 10**10
CELLS = 4096
DELTA = Q(9, 2)
X = Q(10)


def ceil_q(value):
    return -((-value.numerator) // value.denominator)


def sqrt_upper(value):
    """A rational upper square root on the fixed-point grid."""
    assert value >= 0
    square = value*SCALE*SCALE
    return Q(isqrt(square.numerator//square.denominator)+1, SCALE)


def arctan_interval(denominator, terms):
    total = sum((Q((-1)**k, (2*k+1)*denominator**(2*k+1))
                 for k in range(terms)), Q(0))
    next_term = Q((-1)**terms, (2*terms+1)*denominator**(2*terms+1))
    return min(total, total+next_term), max(total, total+next_term)


def pi_interval():
    a_low, a_high = arctan_interval(5, 30)
    b_low, b_high = arctan_interval(239, 10)
    low, high = 16*a_low-4*b_high, 16*a_high-4*b_low
    # Machin's formula, with alternating-series error bounds.
    claimed_low = Q(3141592653589793, 10**15)
    claimed_high = Q(3141592653589794, 10**15)
    assert claimed_low < low <= high < claimed_high
    return claimed_low, claimed_high


def c_upper(index, pi_low, pi_high):
    # c=-delta cos(pi*s), s=index/CELLS. Taylor at the upper endpoint,
    # plus the derivative bound 1 for the uncertainty in the angle.
    angle = pi_high * index / CELLS
    terms = 12
    cosine = sum(((-1)**k * angle**(2*k) / factorial(2*k)
                  for k in range(terms+1)), Q(0))
    error = angle**(2*terms+1)/factorial(2*terms+1)+(pi_high-pi_low)
    return Q(ceil_q(DELTA*(-cosine+error)*SCALE), SCALE)


def slope_upper(c_bound, b):
    """Upper bound on H_+^{-1}(max(9,G(c-b)-c²))."""
    assert b < 0
    energy = max(Q(9), b*b-2*c_bound*b)
    if energy == 9:
        return Q(0)
    # Invert R=12*lambda-3/lambda² monotonically at rational grid points.
    low = SCALE
    high = ceil_q((energy+3)*SCALE/12)+1
    while high-low > 1:
        middle = (low+high)//2
        numerator = 12*middle**3-3*SCALE**3
        denominator = middle*middle*SCALE
        if numerator*energy.denominator < energy.numerator*denominator:
            low = middle
        else:
            high = middle
    lam = Q(high, SCALE)
    assert 12*lam-3/(lam*lam) >= energy
    z = lam*lam-1/lam
    return sqrt_upper(36*z/X)


def certify(source):
    assert sha256(source.read_bytes()).hexdigest() == SOURCE_SHA
    proposal = run_path(str(source))["solve"]
    values, _, _, _ = proposal(float(X), float(DELTA), CELLS)
    # Proposal rounding does not enter any assertion about the true ODE.
    points = [Q(round(value*SCALE), SCALE) for value in values]
    assert all(a <= b < 0 for a, b in zip(points, points[1:]))
    pi_low, pi_high = pi_interval()
    y0_lower = Q(isqrt(int((9+DELTA*DELTA)*SCALE*SCALE)), SCALE)
    y0_upper = sqrt_upper(9+DELTA*DELTA)
    assert y0_lower*y0_lower <= 9+DELTA*DELTA <= y0_upper*y0_upper
    # t=delta/y0, hence t>1/2 and t(1-t) decreases with t.
    t_lower = DELTA/y0_upper
    assert t_lower > Q(1, 2)
    assert X*t_lower*(1-t_lower) < Q(3, 2)
    initial_upper = -DELTA-y0_lower
    error = max(Q(0), initial_upper-points[0])
    for index, (left, right) in enumerate(zip(points, points[1:]), 1):
        c_bound = c_upper(index, pi_low, pi_high)
        defect = max(Q(0), pi_high*slope_upper(c_bound, left)/CELLS-(right-left))
        error += defect
    endpoint_upper = points[-1]+error
    upper_barrier_lower = DELTA-y0_upper
    gap_lower = upper_barrier_lower-endpoint_upper
    assert gap_lower > Q(2, 100)
    print(f"Strictly positive local discriminant: X*t*(1-t) < {float(X*t_lower*(1-t_lower)):.9f}")
    print(f"Upper bound on integrated defect: {float(error):.10f}")
    print(f"Upper bound on trace profile w(0): {float(endpoint_upper):.10f}")
    print(f"Certified positive endpoint gap > 0.02 (bound {float(gap_lower):.10f})")


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument(
        "source", nargs="?", type=Path,
        default=Path(__file__).resolve().parent.parent/"radiation-exact-viscosity-trace"
        /"ch39-radiation-exact-viscosity-trace.py",
    )
    certify(parser.parse_args().source)
