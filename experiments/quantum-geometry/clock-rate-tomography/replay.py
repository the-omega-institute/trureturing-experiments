"""Forward massive geodesics between fixed endpoints and an Abel cell inversion."""
from math import acos, cos, pi, sin, sqrt


def simpson(fun, a, b, n=128):
    step = (b-a)/n
    total = fun(a) + fun(b)
    for i in range(1, n):
        total += (4 if i % 2 else 2)*fun(a+i*step)
    return total*step/3


def lapse_squared(x):
    """x is the squared optical radius."""
    return 1-x/2+x*x/2


def trajectory(turn, z):
    """Boundary time and angle from the first integrals on the exact massive ray."""
    y = turn**2
    impact = turn*sqrt(1-z*lapse_squared(y))
    limit = sqrt(1-y)
    def density(t):
        x = y+t*t
        # Divided difference of x*V(sqrt(x)) at x and y, including the turning point.
        divided = 1-(x+y)/2+(x*x+x*y+y*y)/2
        return 1/sqrt(1-z*divided)

    angle = 2*simpson(lambda t: impact*density(t)/(y+t*t), 0, limit)
    time = 2*simpson(density, 0, limit)
    return angle, time


def arrival(beta, z):
    target_angle = 2*acos(beta)
    lo, hi = beta-0.05, beta+0.05
    assert trajectory(lo, z)[0] > target_angle > trajectory(hi, z)[0]
    for _ in range(50):
        mid = (lo+hi)/2
        if trajectory(mid, z)[0] > target_angle:
            lo = mid
        else:
            hi = mid
    return trajectory((lo+hi)/2, z)[1]


def h_from_polynomial(x):
    span = 1-x
    return sqrt(span)*(lapse_squared(x)+(x-0.5)*span/3+span*span/10)


def abel_primitive(y):
    # x=y+(1-y)*sin(theta)^2 resolves both integration endpoints.
    def integrand(theta):
        x = y+(1-y)*sin(theta)**2
        return cos(theta)*h_from_polynomial(x)
    return 4*sqrt(1-y)*simpson(integrand, 0, pi/2)/pi


def main():
    for beta in (0.3, 0.5, 0.8):
        base = arrival(beta, 0)
        z = 1e-4
        slope = (arrival(beta,z)-base)/z
        half_slope = (arrival(beta,z/2)-base)/(z/2)
        extrapolated = 2*half_slope-slope
        analytic = h_from_polynomial(beta*beta)
        assert abs(extrapolated-analytic) < 3e-8
        print(f"impact {beta:.1f}: endpoint timing slope {extrapolated:.8f}, analytic {analytic:.8f}")

    def primitive(x):
        return x-x*x/4+x**3/6
    for left, right in ((0,0.25),(0.25,0.5),(0.5,0.75),(0.75,1)):
        mean = (abel_primitive(left)-abel_primitive(right))/(right-left)
        expected = (primitive(right)-primitive(left))/(right-left)
        assert abs(mean-expected)<1e-8
        print(f"squared-radius cell [{left:.2f},{right:.2f}] recovers {mean:.8f}")


if __name__ == "__main__":
    main()
