"""Predict the next shell clock reading when the additive mass baseline is unknown."""
from itertools import product
from math import isclose, log, sqrt

from null_shell_delay import (fit_delays, frequency_ratio, mass_from_ratio,
                             predict_exchange, synthetic_readings)


def fit_baseline(masses, times, bracket, known_log=None):
    """Fit with four masses, or three when the log coefficient is calibrated."""
    n = 4 if known_log is None else 3
    if len(masses) != n or len(times) != n:
        raise ValueError(f'expected {n} training readings')
    if any(masses[j] <= masses[j + 1] or times[j] >= times[j + 1] for j in range(n - 1)):
        raise ValueError('expected decreasing masses and increasing times')
    low, high = bracket
    if not 0 <= low < high < min(masses):
        raise ValueError('baseline bracket must lie below every training mass')

    def evaluate(base):
        x = [1 / (m - base) for m in masses]
        if known_log is None:
            a, d = fit_delays(x[:3], times[:3])
        else:
            d = known_log
            a = (times[1] - times[0] - d * log(x[1] / x[0])) / (x[1] - x[0])
        predicted = a * (x[-1] - x[-2]) + d * log(x[-1] / x[-2])
        return predicted - (times[-1] - times[-2]), a, d

    sign = evaluate(low)[0]
    if sign * evaluate(high)[0] > 0:
        raise ValueError('no sign change on the supplied bracket')
    for _ in range(60):
        base = (low + high) / 2
        if evaluate(base)[0] * sign > 0:
            low = base
        else:
            high = base
    base = (low + high) / 2
    residual, a, d = evaluate(base)
    if min(a, d) <= 0 or abs(residual) > 1e-8 * (times[-1] - times[0]):
        raise ValueError('the candidate does not reproduce a positive timing law')
    return base, a, d


def replay():
    clocks = (16, 20)
    elapsed, ratios = synthetic_readings(1, 1/8, 1/4, (4, 5, 8, 10, 12), clocks)
    time = [value / 2 for value in elapsed]
    bracket = (1.11, 1.13)

    def predict(training, known_log=None):
        masses = [mass_from_ratio(z, *clocks) for z in training]
        n = len(training)
        base, a, d = fit_baseline(masses, time[:n], bracket, known_log)
        exchange = predict_exchange(1 / (masses[-1] - base), time[n] - time[n-1], a, d)
        return base, frequency_ratio(base + exchange, *clocks)

    for n, calibrated in ((4, None), (3, 2 * sqrt(1 - 2 / clocks[0]))):
        base, predicted = predict(ratios[:n], calibrated)
        assert isclose(base, 1.125, abs_tol=1e-9, rel_tol=0)
        assert abs(predicted - ratios[n]) < 1e-11
        print(f'{n} training points: B={base:.12f}, next ratio={predicted:.12f}')

    for error in (1e-9, 1e-8, 1e-7):
        deviations = []
        for signs in product((-1, 1), repeat=4):
            training = [z + sign * error for z, sign in zip(ratios, signs)]
            base, predicted = predict(training)
            deviations.append((abs(base - 1.125), abs(predicted - ratios[4])))
        mass_error, ratio_error = map(max, zip(*deviations))
        print(f'16 corners at {error:.0e}: max baseline shift={mass_error:.8g}, '
              f'max predicted ratio shift={ratio_error:.8g}')


if __name__ == '__main__':
    replay()
