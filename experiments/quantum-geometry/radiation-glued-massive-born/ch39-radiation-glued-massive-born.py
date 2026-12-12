"""Compare two ramp-dependent Born integrals with mode evolution."""

from math import exp, sqrt


def smooth_step(x):
    if x <= 0:
        return 0.0, 0.0, 0.0
    if x >= 1:
        return 1.0, 0.0, 0.0
    a, b = -1 / x, -1 / (1 - x)
    if a >= b:
        s = exp(b - a)
        value, complement = 1 / (1 + s), s / (1 + s)
    else:
        s = exp(a - b)
        value, complement = s / (1 + s), 1 / (1 + s)
    if value * complement == 0:
        return value, 0.0, 0.0
    slope = 1 / x**2 + 1 / (1 - x)**2
    curvature = -2 / x**3 + 2 / (1 - x)**3
    first = value * complement * slope
    second = value * complement * (curvature + (complement - value) * slope**2)
    return value, first, second


def potential(u, ramp, xi):
    left, right = ramp
    width = right - left
    value, first, second = smooth_step((u - left) / width)
    h = -value / (6 * u**3)
    h_second = -(second / (width**2 * u**3) - 6 * first / (width * u**4)
                 + 12 * value / u**5) / 6
    return 2 * u * h + (6 * xi - 1) * h_second / u


def evolve(rhs, start, finish, data, steps):
    dt = (finish - start) / steps
    for j in range(steps):
        u = start + j * dt
        a = rhs(u, data)
        b = rhs(u + dt / 2, tuple(y + dt * f / 2 for y, f in zip(data, a)))
        c = rhs(u + dt / 2, tuple(y + dt * f / 2 for y, f in zip(data, b)))
        d = rhs(u + dt, tuple(y + dt * f for y, f in zip(data, c)))
        data = tuple(y + dt * (f + 2 * g + 2 * h + i) / 6
                     for y, f, g, h, i in zip(data, a, b, c, d))
    return data


def replay(ramp, steps):
    k, xi = 0.8, 0.25
    initial, terminal = 1.0, 12.0
    omega = sqrt(k**2 + terminal**2)
    v_terminal = 1 / sqrt(2 * omega)
    v_prime = (-1j * omega - terminal / (2 * omega**2)) * v_terminal

    def unperturbed(u, state):
        v, derivative = state
        return derivative, -(k**2 + u**2) * v

    v0, derivative0 = evolve(unperturbed, terminal, initial,
                             (v_terminal, v_prime), steps)
    assert abs((v0 * derivative0.conjugate() - derivative0 * v0.conjugate()) - 1j) < 2e-7

    def joint(u, state):
        v, derivative, _ = state
        return (*unperturbed(u, (v, derivative)), 1j * potential(u, ramp, xi) * v**2)

    ref, ref_prime, born = evolve(joint, initial, terminal, (v0, derivative0, 0j), steps)

    def coefficient(coupling):
        def perturbed(u, state):
            v, derivative = state
            return derivative, -(k**2 + u**2 + coupling * potential(u, ramp, xi)) * v

        v, derivative = evolve(perturbed, initial, terminal, (v0, derivative0), steps)
        return (ref * derivative - ref_prime * v) / 1j

    epsilon = 0.002
    finite_difference = (coefficient(epsilon) - coefficient(-epsilon)) / (2 * epsilon)
    assert abs(born) > 1e-5 and abs(finite_difference - born) < 2e-7 * abs(born)
    return born


def main():
    results = []
    for ramp in ((1.25, 2.25), (2.25, 3.25)):
        coarse, fine = (replay(ramp, steps) for steps in (4096, 8192))
        assert abs(fine - coarse) < 2e-6 * abs(fine)
        results.append(fine)
        print(f"Ramp {ramp}, finite-window Born coefficient {fine:.9g}")
    assert abs(results[1] - results[0]) > 1e-4


if __name__ == "__main__":
    main()
