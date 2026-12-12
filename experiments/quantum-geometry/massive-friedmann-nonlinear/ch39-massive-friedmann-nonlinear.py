"""Replay the exact adiabatic-basis change and its first-order variation."""

from cmath import exp as cexp
from math import cos, exp, pi, sin, sqrt


def integrate(initial, right, left, derivative, panels=4096):
    step = (left-right)/panels
    state = initial

    def advance(values, slope, size):
        return tuple(value + size*delta for value, delta in zip(values, slope))

    for j in range(panels):
        time = right + j*step
        k1 = derivative(time, state)
        k2 = derivative(time+step/2, advance(state, k1, step/2))
        k3 = derivative(time+step/2, advance(state, k2, step/2))
        k4 = derivative(time+step, advance(state, k3, step))
        slope = tuple((a+2*b+2*c+d)/6 for a, b, c, d in zip(k1, k2, k3, k4))
        state = advance(state, slope, step)
    return state


def perturbation(time):
    pulse = sin(time)**4
    slope = 4*sin(time)**3 * cos(time)
    return pulse, slope


def exact_out(freq, amplitude, stop):
    # Choose a nonconstant exact frequency W0 and construct its oscillator
    # potential from the background amplitude and phase identity.
    def background(time):
        increment = exp(-time)/5
        w = freq + increment
        b = -increment/(2*w)
        b_prime = increment/(2*w) - increment**2/(2*w*w)
        return w, b, w*w + b_prime - b*b

    def frequencies(time):
        w0, b, potential = background(time)
        profile, slope = perturbation(time)
        q, q_prime = amplitude*profile, amplitude*slope
        w = sqrt(w0*w0 + q)
        coefficient = (q_prime - 4*b*q)/(4*w*w)
        return w, b, potential+q, coefficient

    w, b, _, _ = frequencies(stop)
    start_y = 1/sqrt(2*w)
    start_velocity = (-1j*w-b)*start_y

    def oscillator(time, state):
        value, velocity = state
        return velocity, -frequencies(time)[2]*value

    def mixing(time, state):
        pos, neg, angle = state
        w, _, _, coefficient = frequencies(time)
        phase = cexp(2j*angle)
        return coefficient*phase*neg, coefficient*phase.conjugate()*pos, w

    direct = integrate((start_y, start_velocity), stop, 0, oscillator)
    pos, neg, phase = integrate((1+0j, 0j, 0.0), stop, 0, mixing)
    w, b, _, _ = frequencies(0)
    minus = cexp(-1j*phase)
    plus = minus.conjugate()
    value = (pos*minus + neg*plus)/sqrt(2*w)
    velocity = -1j*sqrt(w/2)*(pos*minus-neg*plus)-b*value
    assert max(abs(a-b) for a, b in zip(direct, (value, velocity))) < 1e-9
    assert abs(abs(pos)**2-abs(neg)**2-1) < 1e-11
    return neg, value


def check_variation():
    for frequency in (1.3, 3.1):
        difference = (exact_out(frequency, 1e-4, pi)[0]
                      - exact_out(frequency, -1e-4, pi)[0])/2e-4
        errors = [abs(exact_out(frequency, step, pi)[0]-step*difference)
                  for step in (0.04, 0.02, 0.01)]
        assert all(3.85 < large/small < 4.15 for large, small in zip(errors, errors[1:]))
        print(f"W0 limit {frequency:g}, mixing Taylor errors "
              + ", ".join(f"{error:.4g}" for error in errors))


if __name__ == "__main__":
    check_variation()
