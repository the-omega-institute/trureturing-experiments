"""Replay reciprocal quadrupole exchange and the all-time thermal bound."""

import cmath
import math


C = 299_792_458.
G = 6.67430e-11
H = 6.62607015e-34
KB = 1.380649e-23


def angular_overlap(y):
    # Simpson integration of the two transverse-traceless polarizations.
    steps = 512
    total = 0.
    for i in range(steps + 1):
        mu = i / steps
        weight = 9 / 16 + 3 * mu**2 / 8 + 9 * mu**4 / 16
        coefficient = 2 + 2 * (i % 2) if 0 < i < steps else 1
        total += coefficient * weight * math.cos(y * mu)
    return 5 * total / (12 * steps)


def outgoing(y):
    return 5 / 8 * cmath.exp(1j * y) * (
        3 / (2 * y) + 3j / y**2 - 15 / (2 * y**3)
        - 27j / (2 * y**4) + 27 / (2 * y**5)
    )


def response(x, cross, exchange, material):
    power = math.exp(-x) * (
        math.sinh(cross * x / 2)**2 + math.sin(exchange * x)**2
    )
    rates = (1 + cross, 1 - cross)
    noise_weight = material * sum(-math.expm1(-rate * x) / rate for rate in rates) / 2
    return power, noise_weight


def integrate_response(x, cross, exchange, material):
    # Evolve amplitudes and the normally ordered covariance in site coordinates.
    # The equal baths and equal site linewidths keep the covariance real and symmetric.
    def derivative(state):
        source, receiver, diagonal, correlation = state
        coupling = cross / 2 + 1j * exchange
        return (
            -source / 2 - coupling * receiver,
            -receiver / 2 - coupling * source,
            material - diagonal - cross * correlation,
            -correlation - cross * diagonal,
        )

    def shift(state, slope, step):
        return tuple(value + step * change for value, change in zip(state, slope))

    state = (1., 0., 0., 0.)
    step = x / 2048
    for _ in range(2048):
        k1 = derivative(state)
        k2 = derivative(shift(state, k1, step / 2))
        k3 = derivative(shift(state, k2, step / 2))
        k4 = derivative(shift(state, k3, step))
        state = tuple(value + step * (a + 2*b + 2*c + d) / 6
                      for value, a, b, c, d in zip(state, k1, k2, k3, k4))
    return abs(state[1])**2, state[2]


def thermal_threshold(power, noise_weight, visibility):
    target = visibility**2 * power
    vacuum_deficit = 1 - power
    return 2 * target / (noise_weight * (
        vacuum_deficit + math.sqrt(vacuum_deficit**2 + 4 * target)
    ))


def window_optimum(cross=0.):
    decay = 1 - abs(cross)
    lo, hi = 1., 2.
    for _ in range(55):
        scaled = (lo + hi) / 2
        survival = math.exp(-scaled / decay)
        if 2/scaled - 1 > survival / (decay * (1 - survival)):
            lo = scaled
        else:
            hi = scaled
    scaled = (lo + hi) / 2
    x = scaled / decay
    factor = scaled**2 * math.exp(-scaled) / -math.expm1(-x)
    return x, factor


def all_duration_bound(cross, exchange, material, factor, visibility):
    decay = 1 - abs(cross)
    strength = exchange**2 + cross**2 / 4
    max_power_bound = 4 * strength / (math.e * decay)**2
    visibility_factor = 1.
    if visibility**2 < 1 - max_power_bound:
        visibility_factor = visibility**2 / (1 - max_power_bound)
    return visibility_factor * factor * strength / (material * decay**2)


def static_line_integral(distance, length, mass):
    # Mixed displacement derivative of the Newtonian pair energy.
    # Remove the constant term, whose integral with two odd shapes vanishes.
    steps = 256
    positions = [length * ((i + .5) / steps - .5) for i in range(steps)]
    shape = [math.sin(math.pi * s / length) for s in positions]
    total = 0.
    for i, s in enumerate(positions):
        for j, t in enumerate(positions):
            z = ((s - t) / distance)**2
            log_radial = -2.5 * math.log1p(z)
            correction = 2 * z * math.exp(log_radial) - math.expm1(log_radial)
            total += shape[i] * shape[j] * correction
    return G * (mass / steps)**2 * total / distance**3


def main():
    xs, factor = window_optimum()
    print('Cross damping fraction, maximizing hold x, rescaled envelope coefficient')
    for cross in [0., .25, .5, .9, .99]:
        hold, fixed_factor = window_optimum(cross)
        decay = 1 - cross
        assert 1 <= decay * hold <= 2
        assert 4/math.e**2 <= fixed_factor <= factor
        # Check the optimum directly in the unscaled objective near the peak.
        for offset in [.995, 1.005]:
            trial = hold * offset
            objective = (decay * trial)**2 * math.exp(-decay * trial) / -math.expm1(-trial)
            assert objective < fixed_factor
        print(f'  {cross:.2f}, {hold:.10f}, {fixed_factor:.12f}')
    for cross, exchange, material in [(0., .7, .95), (.35, .2, .5), (-.6, .4, .3)]:
        _, fixed_factor = window_optimum(cross)
        for x in [.1, xs, 5.]:
            exact = response(x, cross, exchange, material)
            independent = integrate_response(x, cross, exchange, material)
            assert all(math.isclose(a, b, rel_tol=2e-10) for a, b in zip(exact, independent))
        for i in range(1, 101):
            power, weight = response(i / 10, cross, exchange, material)
            for visibility in [.4, .8, 1.]:
                ceiling = all_duration_bound(cross, exchange, material, fixed_factor, visibility)
                assert thermal_threshold(power, weight, visibility) <= ceiling
    for y in [.5, 1., 2., 4., 10.]:
        assert math.isclose(2 * outgoing(y).imag, angular_overlap(y), abs_tol=2e-8)

    frequency = 18_740.
    omega = 2 * math.pi * frequency
    length = 5000. / (2 * frequency)
    mass = 8570. * math.pi * (length / 5)**2 * length
    inertia = mass / 2
    q_prime = math.sqrt(2 / 3) * 4 * mass * length / math.pi**2
    gamma_g = G * omega**4 * q_prime**2 / (5 * C**5 * inertia)
    gamma_m = omega / 1e7
    gamma = gamma_m + gamma_g

    print(f'Rod mass {mass:.9g} kg, material and radiation rates {gamma_m:.9g}, {gamma_g:.9g} / s')
    print(f'Duration {xs/gamma:.9g} s, x = {xs:.12f}, max x²/(exp(x)-1) = {factor:.12f}')
    visibility = .8
    for distance in [1., 10., 100.]:
        y = omega * distance / C
        exchange = -gamma_g * outgoing(y).real
        cross = gamma_g * angular_overlap(y)
        static = -27 * G * q_prime**2 / (16 * inertia * omega * distance**5)
        finite_line = static_line_integral(distance, length, mass) / (2 * inertia * omega)
        assert math.isclose(exchange, static, rel_tol=1e-3)
        assert math.isclose(finite_line, static, rel_tol=.03)
        power, weight = response(xs, cross/gamma, exchange/gamma, gamma_m/gamma)
        lower = thermal_threshold(power, weight, visibility)
        upper = all_duration_bound(cross/gamma, exchange/gamma, gamma_m/gamma, factor, visibility)
        assert math.isclose(lower, upper, rel_tol=1e-12)
        temperature = H * frequency / (KB * math.log1p(1 / lower))
        print(f'D = {distance:g} m, J = {exchange:.9g} / s, cross damping = {cross:.9g} / s')
        print(f'  line kernel / point static = {finite_line/static:.9g}, power = {power:.9g}')
        print(f'  bath threshold [{lower:.9g}, {upper:.9g}], Bose temperature {temperature:.9g} K')


if __name__ == '__main__':
    main()
