"""Check the scalar gap, endpoint mass, and cut in the paired subtraction model."""

from math import isclose, log, pi, sqrt


def weight(x):
    """Return U(1/x) for B=1, with a continuous limit at x=0."""
    j = sqrt(1 - x)
    if x <= 0.5:
        k = sqrt(1 - 2*x)
        return 2*(1 - x)/(j + k) + 2*k
    return 2*(1 - x)*j/x


def quadrature(function, panels=4096, breaks=(0.0, 0.5, 1.0)):
    total = 0.0
    for start, stop in zip(breaks, breaks[1:]):
        step = (stop - start)/panels
        summands = ((4 if index % 2 else 2)*function(start + index*step)
                    for index in range(1, panels))
        total += (function(start) + sum(summands) + function(stop))*step/3
    return total


def edge_moments(panels):
    # Set x=B/s and use y=sqrt(1-x) above x=1/2 so all edge integrands
    # are smooth at x=1. Below x=1/2 the second threshold has a square root.
    # Use y=sqrt(1-2*x) on that interval as well.
    moments = []
    for order in range(3):
        def lower(y):
            x = (1 - y*y)/2
            return y*weight(x)*(x/(1 - x)**order if order else 1)

        def upper(y):
            x = 1 - y*y
            if order:
                return 4*y**(4 - 2*order)
            return 4*y**4/x

        moments.append(quadrature(lower, panels, (0.0, 1.0))
                       + quadrature(upper, panels, (0.0, sqrt(0.5))))
    return moments


def real_transform(z, derivative=False):
    """L(z) or Q'(z)/gamma for real -1<z."""
    if derivative:
        return quadrature(lambda x: x*weight(x)/(1 + z*x)**2)
    return quadrature(lambda x: x*weight(x)/(1 + z*x))


def upper_cut(s, gamma):
    zero = 1/s
    value = zero*weight(zero)

    def difference(x):
        if x == zero:
            eps = 1e-7*min(zero, 1 - zero, abs(0.5 - zero))
            slope = ((zero + eps)*weight(zero + eps) - (zero - eps)*weight(zero - eps))/(2*eps)
            return -slope/s
        return (x*weight(x) - value)/(1 - s*x)

    principal = quadrature(difference, 8192, tuple(sorted((0, 0.5, zero, 1))))
    principal -= value*log(s - 1)/s
    g = weight(zero)/s**2
    q = complex(1 - gamma*s*principal, gamma*pi*s*g)
    return gamma*g/abs(q)**2


def main():
    moments = edge_moments(4096)
    targets = 2*log(2), 4 - pi, 3*pi - 6
    for got, coarse, want in zip(moments, edge_moments(2048), targets):
        assert isclose(got, coarse, abs_tol=1e-12)
        assert isclose(got, want, abs_tol=1e-12)
    mass, gap, slope = moments
    critical = 1/gap
    gamma = 1.25*critical
    assert 1 - (1.25/(5*log(2)))*gap > 0
    left, right = -1.0, 0.0
    for _ in range(40):
        mid = (left + right)/2
        if 1 + gamma*mid*real_transform(mid) > 0:
            right = mid
        else:
            left = mid
    pole = (left + right)/2
    residue = -1/(pole*gamma*real_transform(pole, derivative=True))
    assert -1 < pole < 0 and residue > 0
    assert abs(1 + gamma*pole*real_transform(pole)) < 1e-10

    edge_mass = 1/(critical*slope)
    assert isclose(edge_mass, (4-pi)/(3*pi-6), abs_tol=1e-12)
    target_density = 2/(critical*slope**2)
    ratios = [upper_cut(1 + distance, critical)*sqrt(distance)/target_density
              for distance in (1e-2, 1e-3)]
    assert all(ratio > 0 for ratio in ratios)
    assert abs(ratios[-1]-1) < 0.03 and abs(ratios[-1]-1) < abs(ratios[0]-1)
    print(f"Moment={mass:.12f}, gap integral={gap:.12f}, edge slope integral={slope:.12f}")
    print(f"Critical atom={edge_mass:.10f}, open-gap pole={pole:.10f}, residue={residue:.10f}")
    print("Scaled critical cut densities", ", ".join(f"{ratio:.8f}" for ratio in ratios))


if __name__ == "__main__":
    main()
