"""Reproduce the modal variation and check the angular and radial coefficients."""

from math import exp

import mpmath as mp


def out_mode(time, momentum_squared):
    order = -mp.mpf("0.5") - 0.5j * momentum_squared
    phase = (-mp.pi * momentum_squared/8 + 1j*mp.pi/8
             + 0.25j * momentum_squared * mp.log(2))
    z = (1 + 1j) * time
    norm = 2**(-mp.mpf(1)/4) * mp.exp(phase)
    cylinder = mp.pcfd(order, z)
    derivative = z*cylinder/2 - mp.pcfd(order + 1, z)
    return norm*cylinder, norm*(1 + 1j)*derivative


def bump(time, center, radius):
    location = (time - center)/radius
    return mp.exp(-1/(1 - location**2)) if abs(location) < 1 else 0


def pulse_moment(momentum_squared, center, radius):
    def integrand(time):
        mode, _ = out_mode(time, momentum_squared)
        return bump(time, center, radius)*mode**2

    return mp.quadgl(integrand, (center - radius, center + radius), maxdegree=7)


def evolved_beta(momentum, eps, panels):
    """Solve the full minimally coupled, determinant-preserving pulse ODE."""
    start, stop = 1.0, 2.0
    squared = momentum**2
    left_mode, left_derivative = out_mode(start, squared)
    right_mode, right_derivative = out_mode(stop, squared)
    value, velocity = complex(left_mode), complex(left_derivative)
    def rhs(time, state):
        location = 2*time - 3
        pulse = exp(-1/(1 - location**2)) if abs(location) < 1 else 0
        position, velocity = state
        return velocity, -(time**2 + squared*exp(-eps*pulse))*position

    value, velocity = rk4(start, stop, (value, velocity), rhs, panels)
    return -1j*(complex(right_mode)*velocity - complex(right_derivative)*value)


def rk4(start, stop, state, rhs, panels):
    step = (stop-start)/panels

    def advance(values, increments, scale):
        return tuple(value + scale*item for value, item in zip(values, increments))

    for index in range(panels):
        time = start + index*step
        half = time + step/2
        k1 = rhs(time, state)
        k2 = rhs(half, advance(state, k1, step/2))
        k3 = rhs(half, advance(state, k2, step/2))
        k4 = rhs(time + step, advance(state, k3, step))
        sums = (a + 2*b + 2*c + d for a, b, c, d in zip(k1, k2, k3, k4))
        state = advance(state, sums, step/6)
    return state


def check_variation():
    # A=m=1 and e=diag(1,-1,0). The momentum points along the first axis.
    for momentum in (0.7, 2.0):
        time = mp.mpf("1.5")
        moment = pulse_moment(momentum**2, time, mp.mpf("0.5"))
        exact = -1j*momentum**2*complex(moment)
        errors = []
        for eps in (2e-2, 1e-2, 5e-3):
            finite_difference = (evolved_beta(momentum, eps, 2048)
                                 - evolved_beta(momentum, -eps, 2048))/(2*eps)
            errors.append(abs(finite_difference - exact)/abs(exact))
        assert errors[2] < 2e-6 and errors[0]/errors[2] > 14
        print(f"k={momentum:g}, predicted beta derivative={exact:.8g}, "
              f"relative errors {' '.join(f'{error:.2e}' for error in errors)}")
    for time in (0, 1, 3):
        value, derivative = out_mode(time, mp.mpf("1.7"))
        wronskian = value*mp.conj(derivative) - derivative*mp.conj(value)
        assert abs(wronskian - 1j) < mp.mpf("1e-36")


def check_tuned_pulse():
    # Three disjoint real bumps. Cancel the real and imaginary zero-momentum
    # moments by a cross product. The next coefficient is found independently.
    centers = (mp.mpf("1"), mp.mpf("1.5"), mp.mpf("2"))
    radius = mp.mpf("0.2")
    first = [pulse_moment(0, center, radius) for center in centers]
    weights = [mp.im(mp.conj(first[(j + 1) % 3])*first[(j + 2) % 3])
               for j in range(3)]
    weights = [weight/max(map(abs, weights)) for weight in weights]
    zero = sum(weight*moment for weight, moment in zip(weights, first))
    assert abs(zero) < mp.mpf("1e-36")

    def response(squared):
        return sum(weight*pulse_moment(squared, center, radius)
                   for weight, center in zip(weights, centers))

    step = mp.mpf("1e-8")
    coefficient = (response(step) - response(-step))/(2*step)
    assert abs(coefficient) > mp.mpf("0.0001")
    assert abs(response(step)/(step*coefficient) - 1) < mp.mpf("1e-6")
    print(f"Tuned real pulse: I(0)={mp.nstr(zero, 5)}, "
          f"dI/d(k^2)(0)={mp.nstr(coefficient, 10)}")


def check_radial_coefficient():
    # For this polarization, q^2/k^4=(1-u^2)^2 cos^2(2 phi).
    angular = mp.quad(lambda u: (1-u*u)**2, [-1, 1])
    angular *= mp.quad(lambda phi: mp.cos(2*phi)**2, [0, mp.pi, 2*mp.pi])
    assert abs(angular - 16*mp.pi/15) < mp.mpf("1e-36")

    # The Gaussian amplitude k^(2j) exp(-k^2) permits an independent contour
    # evaluation and a closed expression for the limiting Fresnel constant.
    logarithm = mp.mpf(100)
    for j in (0, 1):
        half_power = mp.mpf(7)/2 + j
        angle = -mp.arg(1 + 1j*logarithm)/2
        rotated = mp.exp(1j*angle)
        damping = abs(1 + 1j*logarithm)
        integral = rotated**(7 + 2*j) * mp.quad(
            lambda r: r**(6 + 2*j)*mp.exp(-damping*r*r), [0, 1, mp.inf])
        projected = angular*logarithm**half_power*integral/(2*mp.pi)**3
        expected = (mp.gamma(half_power)/(15*mp.pi**2)
                    * mp.exp(-1j*mp.pi*half_power/2))
        ratio = projected/expected
        assert abs(ratio - (1 - 1j/logarithm)**(-half_power)) < mp.mpf("1e-36")
        assert abs(ratio - 1) < mp.mpf("0.05")
        print(f"Log order {half_power}: Gaussian test ratio "
              f"{mp.nstr(projected/expected, 10)}")


def check_off_diagonal_variation():
    # A=m=1, e=diag(1,-1,0), and p=(0,0,1.4). Keep the two modes
    # k=(0.8,0.3,-0.2) and l=k+p. Discarding the other sideband affects
    # neither first derivative between these two modes.
    momenta_squared = (0.8**2 + 0.3**2 + 0.2**2, 0.8**2 + 0.3**2 + 1.2**2)
    vertex = 0.8**2 - 0.3**2
    starts = [tuple(map(complex, out_mode(1, s))) for s in momenta_squared]
    ends = [tuple(map(complex, out_mode(2, s))) for s in momenta_squared]

    def evolution(incoming, eps, panels=1024):
        position, velocity = starts[incoming]
        rest = (0j, 0j)
        occupied = (position, velocity)
        initial = occupied + rest if incoming == 0 else rest + occupied
        outgoing = 1 - incoming
        final = rk4(1.0, 2.0, initial, rhs(eps), panels)
        x, dx = final[2*outgoing:2*outgoing + 2]
        v, dv = ends[outgoing]
        return (1j*(v.conjugate()*dx - dv.conjugate()*x),
                -1j*(v*dx - dv*x))

    def rhs(eps):
        def function(time, state):
            a, da, b, db = state
            location = 2*time - 3
            pulse = exp(-1/(1 - location**2)) if abs(location) < 1 else 0
            force = eps*vertex*pulse
            return (da, -(time*time + momenta_squared[0])*a + force*b,
                    db, -(time*time + momenta_squared[1])*b + force*a)
        return function

    def product(time, conjugate):
        left, _ = out_mode(time, momenta_squared[0])
        right, _ = out_mode(time, momenta_squared[1])
        return bump(time, mp.mpf("1.5"), mp.mpf("0.5"))*left*(
            right.conjugate() if conjugate else right)

    expected_alpha = 1j*vertex*complex(mp.quadgl(lambda t: product(t, True), [1, 2]))
    expected_beta = -1j*vertex*complex(mp.quadgl(lambda t: product(t, False), [1, 2]))
    errors = []
    for eps in (0.02, 0.005):
        pairs = []
        for incoming in (0, 1):
            positive = evolution(incoming, eps)
            negative = evolution(incoming, -eps)
            pairs.append(tuple((a-b)/(2*eps) for a, b in zip(positive, negative)))
        alpha_10, beta_10 = pairs[0]
        alpha_01, beta_01 = pairs[1]
        errors.append(max(abs(alpha_10-expected_alpha), abs(beta_10-expected_beta)))
        assert abs(alpha_10 + alpha_01.conjugate()) < 1e-8
        assert abs(beta_10 - beta_01) < 1e-8
    assert errors[-1] < 4e-9 and errors[0]/errors[1] > 13
    print(f"Off-diagonal alpha={expected_alpha:.8g}, beta={expected_beta:.8g}, "
          f"absolute errors {errors[0]:.2e}, {errors[1]:.2e}")


def check_shifted_phase():
    # A separable Gaussian centered at p/2 gives three independent
    # one-dimensional integrals, retaining the quartic transverse vertex.
    logarithm = mp.mpf(11)
    longitudinal = mp.mpf("1.4")
    rotation = mp.exp(-0.5j*mp.arg(1 + 1j*logarithm))
    damping = abs(1 + 1j*logarithm)
    moment0, moment2, moment4 = [
        2 * rotation**(n + 1) * mp.quad(
            lambda r: r**n*mp.exp(-damping*r*r), [0, 1, mp.inf])
        for n in (0, 2, 4)
    ]
    transverse = 2*(moment0*moment4 - moment2**2)

    def shifted(z):
        w = longitudinal/2 + rotation*z
        exponent = -(w-longitudinal/2)**2 - 0.5j*logarithm*(w*w + (longitudinal-w)**2)
        return rotation*mp.exp(exponent)

    actual = transverse*mp.quad(shifted, [-mp.inf, 0, mp.inf])
    predicted = (mp.pi**mp.mpf("1.5")*(1 + 1j*logarithm)**(-mp.mpf("3.5"))
                 * mp.exp(-1j*longitudinal**2*logarithm/4))
    assert abs(actual/predicted - 1) < mp.mpf("1e-36")
    print("Centered Gaussian phase check passed at |p|=1.4 and L=11.")


def check_future_metric():
    # Complex force F(u)=u^-2 exp[-i(u^2+b log u)] with A=m=1. The
    # descending contour produces exponential decay and an independent
    # quadrature for the late solution after free data subtraction.
    direction = mp.exp(-0.25j*mp.pi)
    for frequency in (mp.mpf(0), mp.mpf("1.4")):
        logarithmic_phase = frequency**2/4

        def force(u):
            return mp.exp(-1j*(u*u + logarithmic_phase*mp.log(u)))/u**2

        def relative_error(time):
            def integrand(s):
                delay = direction*s/time
                kernel = (mp.sin(frequency*delay)/frequency if frequency else delay)
                return direction*kernel*force(time + delay)/time

            integral = mp.quad(integrand, [0, 1, 5, 15, mp.inf])
            predicted = -force(time)/(4*time*time)
            return abs(integral/predicted - 1)

        errors = [relative_error(mp.mpf(time)) for time in (16, 32, 64, 128)]
        assert all(3.9 < left/right < 4.1 for left, right in zip(errors, errors[1:]))
        assert errors[-1] < mp.mpf("0.00025")
        print(f"Future metric P={frequency}: relative errors "
              + ", ".join(mp.nstr(error, 6) for error in errors))


if __name__ == "__main__":
    mp.mp.dps = 40
    check_variation()
    check_tuned_pulse()
    check_radial_coefficient()
    check_off_diagonal_variation()
    check_shifted_phase()
    check_future_metric()
