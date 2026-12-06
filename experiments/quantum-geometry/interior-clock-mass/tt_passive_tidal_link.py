"""Calibrate one delayed passive tidal link and replay its thermal budget."""
import math

import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq

C = 299_792_458.
G = 6.67430e-11
H = 6.62607015e-34
KB = 1.380649e-23
WEIGHT = np.polynomial.Polynomial([9/16, 0, 3/8, 0, 9/16])


def outgoing(y):
    return 5/8 * np.exp(1j*y) * sum(
        (1j)**j * WEIGHT.deriv(j)(1) / y**(j+1) for j in range(5))


def curvature(y):
    # Radial derivatives of exp(i y)/y in the spatial coordinates k x.
    u = [np.exp(1j*y) * sum(
        math.comb(order, j) * (-1)**j * math.factorial(j)
        * (1j)**(order-j) / y**(j+1) for j in range(order+1))
        for order in range(5)]
    transverse4 = u[2]/y**2 - u[1]/y**3
    mixed4 = u[3]/y - 2*u[2]/y**2 + 2*u[1]/y**3
    return 5/4 * (u[0] + (u[2] + 5*u[1]/y)/3
                  + (u[4] - 2*mixed4 + 11*transverse4)/12)


def overlap_time(t, source_rate, receiver_rate):
    gap = (receiver_rate-source_rate)*t/2
    if gap == 0:
        return t * math.exp(-source_rate*t/2)
    return t * math.exp(-min(source_rate, receiver_rate)*t/2) * (-math.expm1(-abs(gap)))/abs(gap)


def required_visibility_slope(x, transfer, bath):
    positive_delta = math.expm1(x)
    negative_delta = math.expm1(-x)
    numerator = positive_delta + bath*(positive_delta+negative_delta)
    numerator_prime = math.exp(x) + bath*(positive_delta-negative_delta)
    return bath*((x*numerator_prime-2*numerator)/(transfer*x**3)-math.exp(-x))


def covariance_replay(t, ga, gb, ra, rb, coupling, source_occupation, receiver_occupation):
    matrix = np.array([[-ra/2, 0], [coupling, -rb/2]])
    diffusion = np.diag([(ra-ga)*source_occupation, (rb-gb)*receiver_occupation])

    def evolution(_, state):
        mean = state[:2]
        cov = state[2:].reshape(2, 2)
        return np.concatenate((matrix @ mean, (matrix @ cov + cov @ matrix.T + diffusion).ravel()))

    solution = solve_ivp(evolution, (0, t), [1., 0., 0., 0., 0., 0.],
                         rtol=2e-12, atol=2e-14)
    assert solution.success
    _, amplitude, _, _, _, occupation = solution.y[:, -1]
    expected = coupling*overlap_time(t, ra, rb)
    n_b = (rb-gb)*receiver_occupation*(-math.expm1(-rb*t))/rb
    n_a = (ra-ga)*source_occupation*coupling**2*quad(
        lambda s: overlap_time(s, ra, rb)**2, 0, t)[0]
    np.testing.assert_allclose([amplitude, occupation], [expected, n_a+n_b], rtol=3e-11)
    return abs(amplitude)**2, occupation


def budget(f, distance, quality):
    omega = 2*math.pi*f
    speed = 5000.
    length = speed/(2*f)
    radius = length/5
    density = 8570.
    mass = density*math.pi*radius**2*length
    inertia = mass/2
    quad_per_displacement = math.sqrt(2/3)*4*mass*length/math.pi**2
    gamma_g = G*omega**4*quad_per_displacement**2/(5*C**5*inertia)

    moment = quad(lambda s: 2*density*math.pi*radius**2*s*math.sin(math.pi*s/length),
                  -length/2, length/2)[0]
    np.testing.assert_allclose(quad_per_displacement, math.sqrt(2/3)*moment, rtol=2e-14)
    gamma_m = omega/quality
    gamma = gamma_g + gamma_m
    tau = distance/C
    x = gamma*tau
    angular = abs(outgoing(omega*tau))**2
    eta = angular*(gamma_g*overlap_time(tau, gamma, gamma))**2
    receiver_weight = gamma_m*(-math.expm1(-x))/gamma
    coherence = .8
    target = coherence**2*eta
    n_crit = 2*target/(1-eta+math.sqrt((1-eta)**2+4*target))
    reservoir_max = n_crit/receiver_weight
    assert required_visibility_slope(x, angular*(gamma_g/gamma)**2,
                                     reservoir_max*gamma_m/gamma) < 0
    temperature = H*f/KB/math.log1p(1/reservoir_max)
    return mass, gamma_g, tau, x, angular, eta, n_crit, reservoir_max, temperature


def main():
    for y in [1., 4., 19., 392.76, 3927.61]:
        z = outgoing(y)
        independently_integrated = 5/8*quad(
            lambda mu: WEIGHT(mu), -1, 1, weight='cos', wvar=y, epsabs=1e-12)[0]
        np.testing.assert_allclose(z, curvature(y), rtol=3e-13)
        np.testing.assert_allclose(2*z.imag, independently_integrated, atol=1e-14)

    for ra, rb in [(2., 2.), (1.2, 2.), (2., 1.2)]:
        gamma_a, gamma_b, t = .4, .2, 1.7
        overlap = .65
        eta, n = covariance_replay(t, gamma_a, gamma_b, ra, rb,
                                   overlap*math.sqrt(gamma_a*gamma_b), .8, .6)
        emit = gamma_a*(-math.expm1(-ra*t))/ra
        receive = gamma_b*(-math.expm1(-rb*t))/rb
        assert eta < overlap**2*emit*receive and n > 0

    optimum = brentq(lambda x: -2*math.expm1(-x)-x, 1, 2, xtol=1e-14)
    assert abs(optimum*(2-optimum) - optimum**2/math.expm1(optimum)) < 1e-13
    print(f"Equal-linewidth max signal-to-noise at x={optimum:.12f}, factor={optimum*(2-optimum):.12f}")
    exact_optimum = brentq(lambda x: required_visibility_slope(x, .45, .08), 1, 2)
    assert optimum < exact_optimum < 2
    print(f"Exact dephased criterion example, H=.45 B=.08: x={exact_optimum:.12f}")
    mass, rate, tau, x, overlap, eta, n, bath, temperature = budget(18740., 1e7, 1e7)
    assert x < optimum
    print(f"Mass {mass:.8g} kg, spontaneous rate {rate:.9e} /s")
    print(f"First pass {tau:.9g} s, x={x:.9g}, tidal transfer factor {overlap:.9g}")
    print(f"Power transmission {eta:.9e}, received noise threshold {n:.9e}")
    print(f"Reservoir occupation threshold {bath:.9e}, Bose temperature {temperature*1e6:.9g} uK")


if __name__ == '__main__':
    main()
