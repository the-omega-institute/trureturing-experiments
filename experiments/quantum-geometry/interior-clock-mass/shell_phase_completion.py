"""Check finite-band, lossless approximations and pole counts for a shell phase."""
import cmath
from math import acosh, cosh, exp, log, sqrt


def log_quadrature(z, n):
    return sum((z - 1) / (z + (1 - z) * ((j + 0.5) / n)) for j in range(n)) / n


def allpass_approx(z, gamma, n, m):
    scaled = 1j * gamma * log_quadrature(z, n) / (2 * m)
    return ((1 - scaled) / (1 + scaled))**m


def delay(freq, poles):
    return sum(2 * p * freq / ((freq + t)**2 + p**2) for t, p in poles)


def pole_transfer(freq, poles):
    value = 1
    for t, p in poles:
        value *= (freq + t + 1j*p) / (freq + t - 1j*p)
    return value


def bisect(fun, a, b):
    low = fun(a)
    assert low * fun(b) < 0
    for _ in range(55):
        mid = (a + b) / 2
        if low * fun(mid) > 0:
            a = mid
        else:
            b = mid
    return (a + b) / 2


def nine_poles(delta):
    poles = [(0, 1)]
    for s in (5/8 - delta, 5/8 + delta):
        v = acosh(1 / s)
        poles.extend([(0, exp(v)), (0, exp(-v))] * 2)
    return poles


def two_poles(lam):
    sigma = sqrt(1 - lam**2)
    v = acosh(sigma/3 - lam)
    return [(lam * exp(y), sigma * exp(y)) for y in (-v, v)]


def replay():
    gamma, n, m = 6, 24, 120
    phase_error = max(abs(allpass_approx(1+j/512, gamma, n, m)
                          - cmath.exp(-1j*gamma*log(1+j/512))) for j in range(513))
    bound = gamma / (12*n**2) + (gamma*log(2))**3 / (12*m**2)
    assert phase_error <= bound
    for z in (-4.08, -1.15, -0.73, 0.07, 3.1, 8.0):
        assert abs(abs(allpass_approx(z, gamma, n, m)) - 1) < 1e-12
        assert abs(allpass_approx(z-0.05j, gamma, n, m)) <= 1 + 1e-12
    print(f'gamma={gamma}: exact negative-axis modulus {exp(-cmath.pi*gamma):.9g}; '
          f'lossless positive-band complex error {phase_error:.9f}, bound {bound:.9f}')

    h = log(5/4)
    lower = 5.999 / cosh(h)
    required_sag = (2 * lower**3 / 8**2 - lower) * h**2 / 2
    assert required_sag > 0.002
    print(f'eight restricted poles: midpoint excess >= {required_sag:.9f}; allowed <= 0.002')
    for make, bounds in ((nine_poles, (0, 0.06)), (two_poles, (-0.92, -0.85))):
        root = bisect(lambda x: delay(5/4, make(x)) - 6, *bounds)
        poles = make(root)
        assert all(t >= 0 for t, _ in poles) == (len(poles) == 9)
        step = 1e-5
        for freq in (4/5, 1, 5/4):
            check = -cmath.phase(pole_transfer(freq * exp(step), poles)
                                 / pole_transfer(freq * exp(-step), poles)) / (2 * step)
            assert abs(delay(freq, poles) - 6) < 1e-12
            assert abs(check - 6) < 1e-7
        print(f'{len(poles)} poles: parameter={root:.10f}; three delays = 6, 6, 6')


if __name__ == '__main__':
    replay()
