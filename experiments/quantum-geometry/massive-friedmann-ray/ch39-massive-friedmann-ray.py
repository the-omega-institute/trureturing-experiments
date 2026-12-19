"""Check the radial scaling and a manufactured decaying principal solution."""

from cmath import exp as complex_exp, phase
from math import exp, gamma, sqrt


def solve_ray_truncation(start, stop, panels, epsilon, forcing):
    step = (stop - start)/panels
    diagonal_right = [0.0]*panels
    reduced = [0.0]*panels
    for i in range(1, panels):
        time = start + i*step
        ratio = epsilon/(time*step)**2
        pivot = 1 + 2*ratio + ratio*diagonal_right[i-1]
        diagonal_right[i] = -ratio/pivot
        reduced[i] = (forcing(time) + ratio*reduced[i-1])/pivot
    values = [0.0]*(panels+1)
    for i in range(panels-1, 0, -1):
        values[i] = reduced[i] - diagonal_right[i]*values[i+1]
    return values


def check_principal_inverse():
    # v(t)=t^-sigma (1-T/t) is a decaying solution with v(T)=0.
    start, stop, sigma, epsilon = 2.0, 12.0, 4, 0.04

    def exact(time):
        return time**(-sigma)*(1 - start/time)

    def source(time):
        second = (sigma*(sigma+1)*time**(-sigma-2)
                  - start*(sigma+1)*(sigma+2)*time**(-sigma-3))
        return exact(time) - epsilon*second/time**2

    errors = []
    for panels in (400, 800, 1600):
        step = (stop - start)/panels
        computed = solve_ray_truncation(start, stop, panels, epsilon, source)
        assert computed[0] == 0 and computed[-1] == 0
        times = [start + i*step for i in range(panels+1)]
        relative = max(t**sigma*abs(value-exact(t))
                       for t, value in zip(times, computed) if t <= 4)
        errors.append(relative)
        assert max(t**sigma*abs(value) for t, value in zip(times, computed)) < 1.01
    assert all(3.8 < coarse/fine < 4.2 for coarse, fine in zip(errors, errors[1:]))
    radius = sqrt(epsilon)/start
    assert 0 < radius < 0.11
    print("Weighted interior errors " + ", ".join(f"{error:.4g}" for error in errors))


def check_radial_scaling():
    # Gaussian model of the low radial symbol. Use a rotated contour with
    # scaled parameter L=t^2 log(s/t), which keeps quadrature well resolved.
    asymptotic = gamma(1.5)/2
    ratios = []
    for parameter in (0, 16, 64, 256):
        damping = abs(1 + 1j*parameter)
        rotation = complex_exp(-0.5j*phase(1 + 1j*parameter))
        step = 8/2048
        integrand = [((i*step)**2)*exp(-(i*step)**2) for i in range(2049)]
        integral = (integrand[0] + integrand[-1]
                    + 4*sum(integrand[1:-1:2]) + 2*sum(integrand[2:-1:2]))*step/3
        observed = integral*rotation**3/damping**1.5
        exact = asymptotic*(1 + 1j*parameter)**(-1.5)
        assert abs(observed/exact - 1) < 1e-12
        if parameter:
            ratios.append(abs(observed)*parameter**1.5/asymptotic)
    assert ratios[0] < ratios[1] < ratios[-1] < 1
    assert 1-ratios[-1] < 2e-5
    print("Normalized radial magnitudes " + ", ".join(f"{ratio:.7f}" for ratio in ratios))


if __name__ == "__main__":
    check_principal_inverse()
    check_radial_scaling()
