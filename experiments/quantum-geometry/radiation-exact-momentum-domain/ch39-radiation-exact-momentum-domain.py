"""Reflection-point compatibility for the exact pure standing momentum trace."""

from fractions import Fraction as Q
from math import cos, pi, sqrt


def amplitude(t):
    return 3 * t / sqrt(1 - t*t)


def forbidden_interval(x):
    separation = sqrt(1 - 6/x)
    return tuple(amplitude(t) for t in ((1-separation)/2, (1+separation)/2))


def small_hessian(x, delta):
    y0 = sqrt(9 + delta*delta)
    discriminant = 9*y0*y0 - 6*x*delta*(y0-delta)
    if discriminant < 0:
        return None
    # Rationalize the root connected to the homogeneous trace as delta→0.
    ell = 6*delta*(y0-delta)/(3*y0+sqrt(discriminant))
    return ell-delta


def fourth_order_residual(t):
    # At the resonance X=9/[8t(1−t)], ell/y0=(4/3)t(1−t).
    # Normalize the fourth-order residual by y0².
    return (t*t*(1-4*t)**2/36 - t*t/3 + t/12
            + t*t*(1-t)/(36*(1+t)))


def check():
    for x in (7, 10, 30):
        low, high = forbidden_interval(x)
        assert low < sqrt(3) < high
        assert small_hessian(x, sqrt(3)) is None
        assert small_hessian(x, low/2) is not None
        assert small_hessian(x, 2*high) is not None
        print(f"X={x}: forbidden C2 amplitude interval ({low:.9f}, {high:.9f})")
    for x in (1, Q(9, 2), 6, 10):
        x_float = float(x)
        delta = 1e-4
        hessian = small_hessian(x_float, delta)
        assert hessian is not None
        assert abs(hessian/delta**2 - (x_float-6)/18) < 1e-4
    t = Q(1, 2)
    y0_squared = 9/(1-t*t)
    residual = y0_squared * fourth_order_residual(t)
    assert residual == Q(-7, 18)
    print(f"C4 resonance at X=9/2, delta=sqrt(3): residual {residual}")
    for t in (Q(1, 10), Q(1, 4), Q(1, 2), Q(3, 4), Q(9, 10)):
        cubic = 16*t**3+24*t*t+4*t-3
        assert fourth_order_residual(t) == t*(t-1)*cubic/(36*(1+t))
    # Midpoint quadrature of the exact branch's pointwise lower bound, used
    # solely to illustrate its growth; no trace solution is assumed.
    for delta in (1, 3, 10, 30):
        points = 4096
        mean = sum(sqrt(9 + delta*delta*cos((k+0.5)*2*pi/points)**2)
                   for k in range(points))/points
        assert mean >= max(3, 2*delta/pi)
        print(f"delta={delta}: integrated lower bound={mean:.8f}")


if __name__ == "__main__":
    check()
