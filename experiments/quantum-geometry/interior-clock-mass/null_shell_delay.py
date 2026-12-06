"""Recover the energy exchanged by two transparent spherical null shells."""
from math import isclose, log, sqrt


def lapse_squared(mass, radius):
    return 1 - 2 * mass / radius


def frequency_ratio(mass, inner, outer):
    return sqrt(lapse_squared(mass, inner) / lapse_squared(mass, outer))


def mass_from_ratio(ratio, inner, outer):
    return (1 - ratio**2) / (2 * (1 / inner - ratio**2 / outer))


def null_travel(mass, start, end):
    """Integrate the radial null travel time by composite Simpson quadrature."""
    panels = 1024
    width = (end - start) / panels
    samples = [1 / lapse_squared(mass, start + j * width) for j in range(panels + 1)]
    return width / 3 * (samples[0] + samples[-1] + 4 * sum(samples[1:-1:2])
                        + 2 * sum(samples[2:-1:2]))


def synthetic_readings(mass, emitted, incident, radii, clocks):
    inner, outer = clocks
    baseline = mass + incident - emitted
    elapsed, after_ratio = [], []
    for radius in radii:
        assert 2 * (mass + incident) < radius < inner < outer
        # Match the four Schwarzschild sectors before converting to clock ratios.
        f_after = (lapse_squared(mass - emitted, radius)
                   * lapse_squared(mass + incident, radius) / lapse_squared(mass, radius))
        after = radius * (1 - f_after) / 2
        exchange = after - baseline
        assert 0 < exchange < emitted
        assert isclose(after - (mass - emitted), incident + exchange)
        assert isclose((mass + incident) - after, emitted - exchange)
        elapsed.append(2 * sqrt(lapse_squared(mass, inner)) * null_travel(mass, radii[0], radius))
        after_ratio.append(frequency_ratio(after, inner, outer))
    return elapsed, after_ratio


def fit_delays(x, half_times):
    """Fit proper half-time increments against x=1/exchange and log(x)."""
    def secants(j):
        dx = x[j + 1] - x[j]
        return (half_times[j + 1] - half_times[j]) / dx, log(x[j + 1] / x[j]) / dx

    t1, k1 = secants(0)
    t2, k2 = secants(1)
    log_coefficient = (t1 - t2) / (k1 - k2)
    return t1 - log_coefficient * k1, log_coefficient


def predict_exchange(last_x, half_time_step, linear, logarithmic):
    assert linear > 0 and logarithmic >= 0 and half_time_step > 0
    # The linear term alone supplies an upper bound for the increasing inverse.
    low, high = last_x, last_x + half_time_step / linear
    for _ in range(70):
        x = (low + high) / 2
        if linear * (x - last_x) + logarithmic * log(x / last_x) < half_time_step:
            low = x
        else:
            high = x
    return 2 / (low + high)


def run(mass, emitted, incident, radii, clocks):
    elapsed, ratios = synthetic_readings(mass, emitted, incident, radii, clocks)
    baseline = mass + incident - emitted  # independently supplied ADM minus emitted energy
    half_times = [t / 2 for t in elapsed]
    x = [1 / (mass_from_ratio(z, *clocks) - baseline) for z in ratios[:3]]
    linear, logarithmic = fit_delays(x, half_times[:3])
    predicted = predict_exchange(x[-1], half_times[3] - half_times[2], linear, logarithmic)
    observed = mass_from_ratio(ratios[3], *clocks) - baseline
    assert isclose(predicted, observed, rel_tol=1e-8)

    # A pre-crossing redshift survey supplies the finite timing-clock lapse.
    surveyed = mass_from_ratio(frequency_ratio(mass, *clocks), *clocks)
    alpha = sqrt(lapse_squared(surveyed, clocks[0]))
    assert isclose(logarithmic / (2 * alpha), surveyed, rel_tol=1e-8)
    assert isclose(linear / alpha, 2 * emitted * incident, rel_tol=1e-8)

    linear_only = (half_times[2] - half_times[0]) / (x[2] - x[0])
    alternative = predict_exchange(x[2], half_times[3] - half_times[2], linear_only, 0)
    ratio_gap = abs(frequency_ratio(baseline + alternative, *clocks) - ratios[3])
    assert ratio_gap > 1e-8
    print(f'M={mass:g}  recovered M={logarithmic / (2 * alpha):.9f}  '
          f'P={linear / alpha:.9f}  held-out E={predicted:.9f}  '
          f'observed z={ratios[3]:.10f}  linear-only E={alternative:.9f}  '
          f'ratio gap={ratio_gap:.9g}')


if __name__ == '__main__':
    run(1, 1 / 8, 1 / 4, (4, 5, 8, 12), (16, 20))
    run(0.7, 0.08, 0.35, (2.8, 3.1, 4.3, 9), (11, 13))
    run(1.8, 0.45, 0.2, (6.5, 8, 10, 13), (15, 23))
