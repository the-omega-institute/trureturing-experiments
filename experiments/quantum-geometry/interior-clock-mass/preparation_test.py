"""Compare differently prepared maximally mixed clocks in the same shell well."""
from cmath import exp
from math import ceil, cos, log, pi, sin, sqrt

from sudden_ramsey import ROOTS, driven_amplitude, number_evolution, shell_scale


def integrated_position(theta, population, position=0.0, speed=0.0, steps=4096):
    """Velocity Verlet for q'' = -q - population and trapezoid for its integral."""
    dt = theta / steps
    integral = 0.0
    for _ in range(steps):
        speed -= dt * (position + population) / 2
        new_position = position + dt * speed
        integral += dt * (position + new_position) / 2
        position = new_position
        speed -= dt * (position + population) / 2
    return integral


def classical_signal(theta, population, g2):
    mean = integrated_position(theta, population)
    response_q = integrated_position(theta, 0, position=1)
    response_v = integrated_position(theta, 0, speed=1)
    # Both dimensionless initial quadratures have variance 1/(4g²).
    phase_variance = g2 * (response_q**2 + response_v**2)
    return exp(-phase_variance / 2 - 2j*g2*mean)


def probability_gap(p, first, second):
    # The difference of ensemble density operators has zero diagonal.
    return sqrt(p*(1-p)) * abs(first - second)


def main():
    spring, _, omega = shell_scale(ROOTS[3])
    load, h = 1e-22, 1e-19
    g2 = load**2 / (2*h*spring*omega)
    quantum = number_evolution(sqrt(g2), 24, 1024)
    p = 0.25
    for quarter in range(1, 5):
        theta = quarter*pi/2
        radial_phase = g2*(theta - sin(theta))
        q = quantum[quarter]
        assert abs(q - driven_amplitude(theta, sqrt(g2))) < 1e-8
        results = []
        for population in (p, 0.5, 1-p):
            value = classical_signal(theta, population, g2)
            analytic = exp(-g2*(1-cos(theta)) + 2j*population*radial_phase)
            assert abs(value - analytic) < 2e-6
            results.append(value)
        low, balanced, high = results
        assert abs(balanced - q) < 2e-6
        assert probability_gap(p, q, q) == probability_gap(p, balanced, balanced) == 0
        gap = probability_gap(p, low, high)
        print(f'{quarter}/4 cycle: optimal probability difference {gap:.8f}')
    # Final design uses the analytic independent calibration of the analyzer.
    gap = 2*sqrt(p*(1-p))*abs(sin(pi*g2))
    trials = ceil(4*log(20)/gap**2)
    print(f'Full-cycle analytic gap {gap:.8f}, population phase difference {2*pi*g2:.8f} rad.')
    seed_pairs = (((2, 1), (1, -2)), ((2, -1), (1, 2)))
    for pair in seed_pairs:
        assert all(a*a + b*b == 5 for a, b in pair)
        assert (sum(a*a for a, b in pair), sum(a*b for a, b in pair),
                sum(b*b for a, b in pair)) == (5, 0, 5)
    seed_p = 1/5
    seed_gap = probability_gap(seed_p, classical_signal(2*pi, seed_p, g2),
                               classical_signal(2*pi, 1-seed_p, g2))
    predicted = 2*sqrt(seed_p*(1-seed_p))*abs(sin(2*pi*(1-2*seed_p)*g2))
    assert abs(seed_gap - predicted) < 2e-6
    print(f'Integer-seed full-cycle analytic gap {predicted:.8f}.')
    print(f'Equal-prior single-shot success {(1+gap)/2:.8f}; {trials} resets per ensemble.')


if __name__ == '__main__':
    main()
