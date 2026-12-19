"""Reproduce exact algebra checks for late energy on semiclassical radiation."""

import argparse
from fractions import Fraction as Q
from hashlib import sha256
from math import comb
from pathlib import Path


TRACE = '14bfa21ff41c8c75846302c7f9157130d84249f37ff48b4a1a2d341a9ea5cd05'
VACUUM = '43365ca38619fce1dc33727c96e34023aa82dcca4fdbc8b02e359502675dace2'


def require(condition, description):
    if not condition:
        raise ValueError(description)


def primitive(q):
    return q**3 / 3 + q**5 / 5


def wick(q):
    return q**2 + q**4


def wick_prime(q):
    return 2 * q + 4 * q**3


def check_radial_kernel():
    for t, s in [(Q(6), Q(2)), (Q(19, 3), Q(23, 7)), (Q(13), Q(9, 2))]:
        r = t - s
        lp, lm = (t - s + r) / 2, (t - s - r) / 2
        pp, pm = (t + s + r) / 2, (t + s - r) / 2
        integral = primitive(pp) - primitive(pm) - primitive(lp) + primitive(lm)
        integral_t = (wick(pp) - wick(pm) - wick(lp) + wick(lm)) / 2
        integral_r = (wick(pp) + wick(pm) - wick(lp) - wick(lm)) / 2
        integral_tr = (wick_prime(pp) + wick_prime(pm) - wick_prime(lp) - wick_prime(lm)) / 4
        integral_rr = (wick_prime(pp) - wick_prime(pm) - wick_prime(lp) + wick_prime(lm)) / 4
        c = integral / r
        ct = integral_t / r
        cr = (integral_r - c) / r
        ctr = (integral_tr - ct) / r
        crr = (integral_rr - 2 * cr) / r
        lam = ct - cr - c / t
        lam_r = ctr - crr - cr / t
        from_radial_delta = lam + r * lam_r - r * ct / t + r * c / t**2 - cr
        from_endpoints = (wick(r) - wick(t)) / t + r * c / t**2 + wick_prime(s) / 2
        require(from_radial_delta == from_endpoints, 'coefficient of the spherical average')
        require(r * lam == s * c / t - wick(s), 'coefficient of the radial derivative')


def check_jump():
    hbar_scale, gamma = Q(360), Q(1)
    z = Q(8, 3)
    for kappa in (Q(0), Q(3, 2), Q(5)):
        # Leading terms of cos(kappa*r), M and M' at r=0.
        cos_zero, average_zero, average_prime_linear = Q(1), Q(1), -kappa**2 / 3
        vacuum_double = hbar_scale * cos_zero / (4 * z)
        vacuum_simple = hbar_scale * cos_zero * (1 / (4 * z**2) - kappa**2 / 12)
        state_double = -gamma * average_zero / z
        state_simple = -gamma * average_zero / z**2 - gamma * average_prime_linear
        double = vacuum_double + state_double
        simple = vacuum_simple + state_simple
        require(z * double == 89, 'full double-pole coefficient')
        # Integration by parts makes the double-pole jump opposite in sign.
        require(simple / double == 1 / z - kappa**2 * z / 3, 'jump logarithmic slope')
        for r in (Q(1, 3), Q(-2, 5)):
            s = z - r
            remainder = -gamma * average_prime_linear * (s / z - 1) / r
            require(remainder == gamma * average_prime_linear / z, 'holomorphic remainder')


def energy_coefficients(t, s, kappa):
    """Coefficients of cos(kappa*r) and sin(kappa*r) at distinct t and s."""
    r = t - s
    gamma, d_slope, integral = Q(1), Q(7, 3), Q(11, 4)
    c = d_slope * s + (integral - gamma / s + gamma / t) / r - gamma / r**2
    j_diff = -d_slope * s - gamma / r**2 + gamma / t**2
    j_s = d_slope * s - gamma / s**2
    dj_s = d_slope + 2 * gamma / s**3
    avg_coefficient = j_diff / t + r * c / t**2 + dj_s / 2
    prime_coefficient = s * c / t - j_s
    if kappa == 0:
        return (90 / (t * r**2) + 90 / (t**2 * r) + avg_coefficient,)
    vacuum_cos = 90 / (t * r**2) + 90 / (t**2 * r) - 30 * kappa**2 / r
    vacuum_sin = 90 * kappa / (t * r)
    return (
        vacuum_cos + prime_coefficient / r,
        vacuum_sin + avg_coefficient / (kappa * r) - prime_coefficient / (kappa * r**2),
    )


def check_finite_slice():
    times = (Q(5), Q(23, 3))
    degree = 3 + 4 * len(times) + 2
    order = degree + 1
    for t in times:
        for kappa in (Q(0), Q(2, 3)):
            weighted_samples = []
            for index in range(order + 1):
                s = Q(1) + Q(index, 2 * order)
                weight = s**3
                for observation in times:
                    weight *= (observation - s)**4
                difference_weight = (-1)**(order - index) * comb(order, index)
                coefficients = energy_coefficients(t, s, kappa)
                weighted_samples.append(tuple(weight * difference_weight * term for term in coefficients))
            require(all(sum(column) == 0 for column in zip(*weighted_samples)),
                    'finite difference of cleared energy coefficients')
    s, t = Q(7, 4), Q(9)
    r = t - s
    d_term = -s / t + r * s / t**2 + Q(1, 2)
    require(d_term == Q(1, 2) - s**2 / t**2, 'zero-frequency radiation slope term')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('trace', type=Path)
    parser.add_argument('vacuum', type=Path)
    args = parser.parse_args()
    for path, digest in ((args.trace, TRACE), (args.vacuum, VACUUM)):
        require(sha256(path.read_bytes()).hexdigest() == digest, f'pinned source: {path}')
    check_radial_kernel()
    check_jump()
    check_finite_slice()
    print('Exact rational checks passed for both radial coefficients, the jump and the cleared energy kernels.')


if __name__ == '__main__':
    main()
