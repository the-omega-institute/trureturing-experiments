"""Check both logarithmic contributions for an outgoing TT row with a C⁵ switch."""

import cmath
from math import comb, factorial, fsum, log, tau


GAMMA = 0.5772156649015329


def switching_derivative(time, derivative):
    """The beta(6,6) CDF on [1,2], extended by 0 and 1."""
    if time <= 1:
        return 0
    if time >= 2:
        return int(derivative == 0)
    if time > 1.5:
        reflected = switching_derivative(3 - time, derivative)
        return 1 - reflected if derivative == 0 else (-1)**(derivative + 1) * reflected
    x = time - 1
    scale = factorial(11) / factorial(5)**2
    return scale * fsum(
        (-1)**j * comb(5, j) * factorial(j + 5) / factorial(j + 6 - derivative)
        * x**(j + 6 - derivative)
        for j in range(6)
    )


def row(time, k):
    """Return the demodulated e^(ikt) coefficient of W² applied to S(t)e^(ikt)/t."""
    if time >= 2:
        return -8*k*k/time**3 - 24j*k/time**4 + 24/time**5

    def envelope(derivative):
        return fsum(comb(derivative, j) * switching_derivative(time, j)
                    * (-1)**(derivative - j) * factorial(derivative - j)
                    * time**(-1 - derivative + j) for j in range(derivative + 1))
    return envelope(4) + 4j*k*envelope(3) - 4*k*k*envelope(2)


def simpson(function, start, finish, step_limit):
    count = 2 * max(1, int((finish - start) / (2 * step_limit)) + 1)
    step = (finish - start) / count
    interior = [(4 if i % 2 else 2) * function(start + i*step) for i in range(1, count)]
    terms = [function(start), function(finish), *interior]
    return step / 3 * complex(fsum(z.real for z in terms), fsum(z.imag for z in terms))


def scaled_parts(time, k, resolution):
    r"""Return t³/e^(ikt) times the early, middle and contact contributions to −K*P/2."""
    def delayed(u):
        lag = time - u
        return (1 + cmath.exp(-2j*k*lag)) * row(u, k) / 2

    # On [1,U], integrate the zeroth and first null moments analytically.
    # Both are W² Green boundary terms since the input vanishes below 1.
    end = time / 2
    wh = -2j*k/end**2 + 2/end**3
    wh_prime = 2*k*k/end**2 + 6j*k/end**3 - 6/end**4
    h_prime = 1j*k/end - 1/end**2
    early = 0j
    for side in (1, -1):
        phase = cmath.exp(1j*(side*k*(time-end) + k*(end-time)))
        moment_zero = wh_prime + side*1j*k*wh
        moment_one = end*moment_zero - wh - 2j*side*k*h_prime + 2*k*k/end
        early += phase*(moment_zero/time + moment_one/time**2)/2

    def higher_early(u):
        return delayed(u) * (u/time)**2 / (time-u)

    early += (simpson(higher_early, 1, 2, resolution / 16)
              + simpson(higher_early, 2, end, resolution))
    middle = simpson(lambda u: delayed(u) / (time-u), time/2, time-1, resolution)
    # μ=ℓ=1. At zero lag the difference quotient is its one-sided derivative.
    derivative_at_time = 24*k*k/time**4 + 96j*k/time**5 - 120/time**6
    initial = row(time, k)

    def contact(lag):
        if lag == 0:
            return -derivative_at_time - 1j*k*initial
        return (delayed(time-lag) - initial) / lag

    near = GAMMA*initial + simpson(contact, 0, 1, resolution)
    return tuple(time**3 * part for part in (early, middle, near))


def local_log_coefficient(time, k):
    """t³/e^(ikt) times the complete local Weyl anomaly at b₀=A=1."""
    h = 1 / time
    h_second = -k*k/time - 2j*k/time**2 + 2/time**3
    c_electric = (k*k*h - h_second) / 4
    wh_prime = 2*k*k/time**2 + 6j*k/time**3 - 6/time**4
    return time**3 * (2*log(time)*row(time, k) + 4*wh_prime/time
                      + 8*c_electric/time**2)


def check(k):
    samples = []
    for cycles in (256, 512, 1024):
        time = tau * cycles / k
        early, middle, near = scaled_parts(time, k, 1/32)
        previous = scaled_parts(time, k, 1/16)
        errors = [abs(got - coarse) for got, coarse in zip((early, middle, near), previous)]
        assert max(errors) < 0.02, (k, time, errors)
        local = local_log_coefficient(time, k)
        samples.append((early, middle, near, 2*(early + middle + near) + local,
                        2*(middle + near) + local, 2*(early + near) + local,
                        2*(early + middle + near) - local))
    first, last = samples[0], samples[-1]
    slopes = [(right - left) / log(4) for left, right in zip(first, last)]
    expected = (-4*k*k, -4*k*k, 0, -32*k*k, -24*k*k, -24*k*k, 0)
    assert all(abs(value - target) < 0.32*k*k
               for value, target in zip(slopes, expected)), (k, slopes, expected)
    slope_text = ", ".join(f"{value.real:+.6f}{value.imag:+.6f}i" for value in slopes)
    print(f"k={k!r}: early, middle, contact, full, omit early, "
          f"omit middle, reverse local sign: {slope_text}")


if __name__ == "__main__":
    for frequency in (0.75, 1.25):
        check(frequency)
