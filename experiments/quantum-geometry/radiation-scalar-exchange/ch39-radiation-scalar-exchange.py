"""Check the scalar gap, endpoint mass, and cut in the paired subtraction model."""

from fractions import Fraction
from math import atan, isclose, log, pi, sqrt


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


def thin_stencil_replay():
    # Zero-width nodes and weights from the six-moment quadrature.
    centers = (0.7076994391929158, 1.2895061932071812, 20.4517921223184)
    weights = (7.28979078401467e-05, 0.022252341450389148, 0.014590860415013335)
    first = centers[0]
    expected = pi * (2 * sqrt(2) - 2) * weights[0] * first**2.5

    def kernel_transform(center, sigma, gap):
        # Transform of K_center at z=-sigma. The gap is passed separately
        # to preserve precision at a stencil's left edge.
        ratio = sigma / center
        if ratio < 0.1:
            return quadrature(lambda y: (1 - y*y) / (center - sigma*(1 - y*y)),
                              64, (0., 1.)) * 3 / (2 * center)
        inverse_quadratic = atan(sqrt(sigma / gap)) / sqrt(sigma * gap)
        return (center * inverse_quadratic - 1) * 3 / (2 * center * sigma)

    def rescaled_edge(width, panels, depth=0.):
        threshold = first - width
        sigma = threshold - width * depth

        def integrand(t):
            # y=t^2 regularizes the left endpoint of the tent.
            if t == 0:
                return 0.
            y = t*t
            tent = min(y, 2 - y)
            center = threshold + width * y
            gap = width * (y + depth)
            return 2*t * tent * kernel_transform(center, sigma, gap)

        average = quadrature(integrand, panels, (0., 1., sqrt(2)))
        return sqrt(width) * sigma * weights[0] * first**3 * average

    ratios = []
    for width in (1e-2, 1e-4, 1e-6):
        fine = rescaled_edge(width, 512)
        coarse = rescaled_edge(width, 256)
        assert abs(fine - coarse) < 2e-8 * expected
        ratios.append(fine / expected)
    assert abs(ratios[-1] - 1) < 0.005
    assert abs(ratios[-1] - 1) < abs(ratios[0] - 1) / 10
    assert 0.4 * 2.5 * (3 * log(3) - 4 * log(2)) < 1

    def edge_profile(depth):
        return pi * ((depth+2)**1.5 - 2*(depth+1)**1.5 + depth**1.5)

    def profile_slope(depth):
        return 1.5*pi * (sqrt(depth+2) - 2*sqrt(depth+1) + sqrt(depth))

    amplitude = weights[0] * first**2.5
    scaled_coupling = 2 / expected
    limit_left, limit_right = 0., 10.
    for _ in range(40):
        mid = (limit_left + limit_right) / 2
        if scaled_coupling * amplitude * edge_profile(mid) > 1:
            limit_left = mid
        else:
            limit_right = mid
    predicted_depth = (limit_left + limit_right) / 2
    predicted_residue = -1 / (first * scaled_coupling * amplitude * profile_slope(predicted_depth))

    width = 1e-8
    assert 1 - 0.5 / expected * rescaled_edge(width, 512) > 0
    left, right = 0., 10.
    assert scaled_coupling * rescaled_edge(width, 512, left) > 1
    assert scaled_coupling * rescaled_edge(width, 512, right) < 1
    for _ in range(40):
        mid = (left + right) / 2
        if scaled_coupling * rescaled_edge(width, 512, mid) > 1:
            left = mid
        else:
            right = mid
    depth = (left + right) / 2
    step = 1e-4
    observed_slope = (rescaled_edge(width, 512, depth+step)
                      - rescaled_edge(width, 512, depth-step)) / (2*step)
    sigma = first - width * (1 + depth)
    observed_residue = -1 / (sigma * scaled_coupling * observed_slope)
    assert abs(depth/predicted_depth - 1) < 0.005
    assert abs(observed_residue/predicted_residue - 1) < 0.005
    print(f"Double scaling, depth {depth:.8f}/{predicted_depth:.8f}, "
          f"residue per width {observed_residue:.8f}/{predicted_residue:.8f}")

    def base_transform(sigma):
        def integrand(q):
            total = sum(c * (x*q - 0.76)**2 * sqrt(max(0., 1 - x*q))
                        for x, c in ((1, 1), (2, -2), (3, 1)))
            return q * total / (1 - sigma*q)

        return quadrature(integrand, 4096, (0., 1/3, 0.5, 1.))

    mass, first_moment, second_moment = (Fraction(407, 11025), Fraction(347, 19200),
                                         Fraction(346579, 25553880))
    left_node = Fraction(48, 1000)
    middle_lower, middle_upper = Fraction(775, 1000), Fraction(776, 1000)
    right_lower, right_upper = Fraction(1413, 1000), Fraction(1414, 1000)
    lower_numerator = (second_moment - (middle_upper + right_upper) * first_moment
                       + middle_lower * right_lower * mass)
    upper_denominator = (middle_upper - left_node) * (right_upper - left_node)
    far_weight_lower = lower_numerator / upper_denominator
    assert far_weight_lower > Fraction(1, 100)
    assert Fraction(7, 10) * far_weight_lower * 20 > 3 * mass * Fraction(71, 100)**2
    separated = base_transform(first)
    separated += sum(w * center**3 * kernel_transform(center, first, center - first)
                     for center, w in zip(centers[1:], weights[1:]))
    finite_edge = first * separated - 3 * weights[0] * first**2
    assert finite_edge > 0

    def full_rescaled_gap(width, depth, panels):
        sigma = first - width * (1 + depth)
        total = base_transform(sigma)
        for center, pair_weight in zip(centers[1:], weights[1:]):
            def integrand(u):
                point = center + width * u
                return (1 - abs(u)) * kernel_transform(point, sigma, point - sigma)

            total += pair_weight * center**3 * quadrature(integrand, panels, (-1., 0., 1.))
        return rescaled_edge(width, panels, depth) + sqrt(width) * sigma * total

    critical_coupling = 1 / expected
    derivative_at_edge = -amplitude * profile_slope(0.)
    predicted_depth_scale = finite_edge / derivative_at_edge
    ratio_errors = []
    for width in (1e-13, 1e-15):
        fine_edge = full_rescaled_gap(width, 0., 512)
        limit_correction = (fine_edge - expected) / sqrt(width)
        assert abs(limit_correction / finite_edge - 1) < 1e-3
        assert critical_coupling * fine_edge > 1
        left, right = 0., 2 * predicted_depth_scale * sqrt(width)
        assert critical_coupling * full_rescaled_gap(width, right, 512) < 1
        for _ in range(28):
            middle = (left + right) / 2
            if critical_coupling * full_rescaled_gap(width, middle, 512) > 1:
                left = middle
            else:
                right = middle
        scaled_depth = (left + right) / (2 * sqrt(width))
        ratio_errors.append(abs(scaled_depth / predicted_depth_scale - 1))
        print(f"Critical coupling at width {width:g}, depth per width^(3/2) "
              f"{scaled_depth:.8f}/{predicted_depth_scale:.8f}")
    assert ratio_errors[-1] < 0.02 and ratio_errors[-1] < ratio_errors[0]

    def pole_equation(sigma):
        transform = base_transform(sigma)
        transform += sum(w * center**3 * kernel_transform(center, sigma, center - sigma)
                         for center, w in zip(centers, weights))
        return 1 - 0.5 * sigma * transform

    left, right = first - 1e-3, first - 1e-12
    assert pole_equation(left) > 0 > pole_equation(right)
    for _ in range(36):
        middle = (left + right) / 2
        if pole_equation(middle) > 0:
            left = middle
        else:
            right = middle
    distance = first - (left + right) / 2
    assert 0 < distance < 1e-6
    print("Thin-stencil rescaled edge ratios", ", ".join(f"{ratio:.8f}" for ratio in ratios))
    print(f"Limiting scalar pole lies {distance:.8g} below the first threshold")
    edge_measure_replay(first, amplitude)


def edge_measure_replay(first_threshold, amplitude):
    """Reconstruct the rescaled exchange from its continuum and optional atom."""
    def profile(depth):
        return pi * ((depth + 2)**1.5 - 2 * (depth + 1)**1.5 + depth**1.5)

    def profile_derivative(depth):
        return 1.5 * pi * (sqrt(depth + 2) - 2 * sqrt(depth + 1) + sqrt(depth))

    def edge_difference(y):
        if y <= 2:
            return y**1.5 - 2 * max(0., y - 1)**1.5
        left, middle, right = sqrt(y), sqrt(y - 1), sqrt(y - 2)
        return 2 / (left + right) * (1 - (middle / (left + middle))
                                      * (middle / (middle + right)))

    scaled_threshold = 1 / profile(0.)
    test_depth_label = 4.
    first_break = 1 / 2
    second_break = sqrt(2) / (1 + sqrt(2))
    for relative in (0.5, 1., 2.):
        # coupling is k C, with C = amplitude in the description.
        k = relative / (amplitude * profile(0.))
        coupling = relative * scaled_threshold
        atom = 0.
        if relative >= 1:
            left, right = 0., 3.
            assert coupling * profile(left) >= 1 > coupling * profile(right)
            if relative > 1:
                for _ in range(45):
                    mid = (left + right) / 2
                    if coupling * profile(mid) > 1:
                        left = mid
                    else:
                        right = mid
            depth = (left + right) / 2 if relative > 1 else 0.
            residue = -1 / (first_threshold * k * amplitude * profile_derivative(depth))
            atom = residue / (test_depth_label - depth)

        def integrand(t):
            # y=(t/(1-t))^2 regularizes both endpoints for the transform.
            if t == 0:
                if relative != 1:
                    return 0.
                edge_slope = coupling * profile_derivative(0.)
                return 2 * coupling / (first_threshold * edge_slope**2 * test_depth_label)
            if t == 1:
                return 1.5 * coupling / first_threshold
            y = (t / (1 - t))**2
            boundary_difference = edge_difference(y)
            if y < 0.01:
                # Subtract the constant with a formula stable at the origin.
                def shift(base):
                    root, shifted = sqrt(base), sqrt(base - y)
                    return -y * (base + root * shifted + base - y) / (root + shifted)

                real_difference = pi * (shift(2) - 2 * shift(1))
                denominator_real = (1 - relative) - coupling * real_difference
            else:
                real_profile = pi * (max(0., 2 - y)**1.5 - 2 * max(0., 1 - y)**1.5)
                denominator_real = 1 - coupling * real_profile
            denominator = denominator_real**2 + (coupling * pi * boundary_difference)**2
            density = coupling * boundary_difference / (first_threshold * denominator)
            return density * 2 * t / ((1 - t)**3 * (test_depth_label + y))

        breaks = (0., first_break, second_break, 1.)
        coarse = quadrature(integrand, 4096, breaks)
        fine = quadrature(integrand, 8192, breaks)
        expected = (1 / (1 - coupling * profile(test_depth_label)) - 1) / first_threshold
        assert abs(fine - coarse) < 1e-6
        assert abs(fine + atom - expected) < 1e-6
        if relative == 1:
            assert abs(fine - expected) > 0.1
        print(f"Near-edge transform at k/k_c={relative:g}, "
              f"continuum {fine:.8f}, atom {atom:.8f}, expected {expected:.8f}")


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
    thin_stencil_replay()


if __name__ == "__main__":
    main()
