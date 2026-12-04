"""Enclose the four-vertex crossed scan on [14, 15] at N=35.

Run with python-flint and SymPy. The arithmetic meshes are 35 and 70.
The mass is 1, each leg has observation time 1/4, and modulation is 1/2.
"""

from flint import acb, arb, ctx
from sympy import Poly, Rational, Symbol, primerange


def rational_ball(value):
    exact = Rational(value)
    return arb(int(exact.p)) / int(exact.q)


def evaluate(polynomial, argument):
    value = arb(0)
    for coefficient in polynomial.all_coeffs():
        value = value * argument + rational_ball(coefficient)
    return value


def root_spectrum():
    z = Symbol('z')
    chain = Poly(2 - z, z)
    diagonal = Poly((3 - z) * chain.as_expr() - 2, z)
    denominator = (
        diagonal**2 - (chain + Rational(806, 405))**2 - 2 * Rational(44, 405)**2
    )
    numerator = chain * diagonal
    intervals = denominator.intervals(eps=Rational(1, 10**42))
    assert len(intervals) == 4
    energies = []
    masses = []
    for (low, high), multiplicity in intervals:
        assert multiplicity == 1
        root = rational_ball(low).union(rational_ball(high))
        energies.append(6 * root)
        masses.append(-evaluate(numerator, root) / evaluate(denominator.diff(), root))
    assert all(0 < energy < 36 for energy in energies)
    assert all(mass > 0 for mass in masses) and sum(masses).contains(1)
    return energies, masses


def prime_terms(mesh, energies, sqrt_pi):
    terms = []
    for prime in primerange(2, mesh**2 + 1):
        prime = int(prime)
        power = prime
        mark = arb(prime).log()
        while power <= mesh**2:
            duration = arb(power) / mesh
            common = mark * (-duration).exp() / (2 * sqrt_pi * mesh * duration * duration.sqrt())
            weights = [common * (1 - (-energy * duration).exp()) for energy in energies]
            terms.append((duration.log(), weights))
            power *= prime
    return terms


def crossed_root(frequency, signed_terms, damping, scale):
    cosine = [arb(0) for _ in damping]
    sine = [arb(0) for _ in damping]
    cosine_derivative = [arb(0) for _ in damping]
    sine_derivative = [arb(0) for _ in damping]
    for log_duration, weights in signed_terms:
        angle = frequency * log_duration
        cosine_factor = angle.cos()
        sine_factor = -angle.sin()
        for index, weight in enumerate(weights):
            cosine[index] += cosine_factor * weight
            sine[index] += sine_factor * weight
            cosine_derivative[index] += sine_factor * log_duration * weight
            sine_derivative[index] -= cosine_factor * log_duration * weight

    real = arb(0)
    imaginary = arb(0)
    real_derivative = arb(0)
    imaginary_derivative = arb(0)
    for index, factor in enumerate(damping):
        real += 2 * factor * (-cosine[index] / 4).sinh()
        imaginary += 2 * factor * (-sine[index] / 4).sinh()
        real_derivative -= factor * (cosine[index] / 4).cosh() * cosine_derivative[index] / 2
        imaginary_derivative -= factor * (sine[index] / 4).cosh() * sine_derivative[index] / 2
    return scale * acb(real, imaginary), scale * acb(real_derivative, imaginary_derivative)


def dephase(frequency, response, derivative, root_gain, log_mesh, log_ratio):
    ratio_phase = acb(-log_ratio / 2, frequency * log_ratio).exp()
    denominator = 1 - ratio_phase
    denominator_derivative = -acb(0, log_ratio) * ratio_phase
    multiplier = acb(0, -frequency * log_mesh).exp() / (root_gain * denominator)
    return (
        multiplier * response,
        multiplier * (derivative - acb(0, log_mesh) * response
                      - response * denominator_derivative / denominator),
    )


def phase_proxy(phase_part):
    low = arb(14)
    high = arb(15)
    assert phase_part(low) > 0 and phase_part(high) < 0
    for _ in range(35):
        middle = (low + high) / 2
        value = phase_part(middle)
        if value > 0:
            low = middle
        else:
            assert value < 0
            high = middle
    return low.union(high)


def main():
    ctx.prec = 144
    sqrt_pi = arb.pi().sqrt()
    energies, masses = root_spectrum()
    log_mesh = arb(35).log()
    log_ratio = arb(2).log()
    scan_scale = arb(35).sqrt() / log_mesh
    root_gain = sum(
        mass * energy * (-(1 + energy).sqrt() / 2).exp() / (8 * sqrt_pi)
        for energy, mass in zip(energies, masses)
    )
    assert root_gain > 0
    young = prime_terms(35, energies, sqrt_pi)
    old = prime_terms(70, energies, sqrt_pi)
    damping = [
        mass * (-(2 + sum(weights[index] for _, weights in young + old)) / 4).exp()
        for index, mass in enumerate(masses)
    ]
    signed_terms = [(log_duration, [weight / 2 for weight in weights])
                    for log_duration, weights in young]
    signed_terms += [(log_duration, [-weight / 2 for weight in weights])
                     for log_duration, weights in old]

    assert arb(14).zeta_nzeros() == 0 and arb(15).zeta_nzeros() == 1
    ordinate = acb.zeta_zero(1).imag
    assert 14 < ordinate < 15
    template_gain = (root_gain * acb(0, ordinate * log_mesh).exp()
                     * (1 - acb(-log_ratio / 2, ordinate * log_ratio).exp()))
    residual_bound = arb(0)
    derivative_lower = arb(0)
    derivative_upper = -arb(10)
    normalized_magnitude_lower = arb(10)
    for index in range(1024):
        low = 14 + arb(index) / 1024
        high = 14 + arb(index + 1) / 1024
        frequency = low.union(high)
        response, derivative = crossed_root(frequency, signed_terms, damping, scan_scale)
        offset = (frequency - ordinate) * log_mesh / 2
        template = template_gain * acb(0, offset).exp() * offset.sinc()
        residual_bound = max(residual_bound, abs(response - template).upper())
        normalized, dephased_derivative = dephase(
            frequency, response, derivative, root_gain, log_mesh, log_ratio)
        normalized_magnitude_lower = min(normalized_magnitude_lower, abs(normalized).lower())
        derivative_lower = min(derivative_lower, dephased_derivative.imag.lower())
        derivative_upper = max(derivative_upper, dephased_derivative.imag.upper())
    assert residual_bound < arb('0.074573')
    assert derivative_lower > arb('-1.027') and derivative_upper < arb('-0.1249')
    assert normalized_magnitude_lower > arb('0.6657')
    print('Uniform absolute complex root residual upper bound', residual_bound)
    print('Normalized imaginary phase-proxy derivative bounds', derivative_lower, derivative_upper)
    print('Normalized magnitude lower bound on [14, 15]', normalized_magnitude_lower)

    def phase_part(trial):
        response, derivative = crossed_root(trial, signed_terms, damping, scan_scale)
        normalized, _ = dephase(trial, response, derivative, root_gain, log_mesh, log_ratio)
        return normalized.imag

    proxy = phase_proxy(phase_part)
    assert arb('14.1247859813') < proxy < arb('14.1247859815')
    assert arb('-0.0099391605') < proxy - ordinate < arb('-0.0099391602')
    print('Unique finite phase-proxy zero', proxy)
    print('Proxy minus certified ordinate', proxy - ordinate)

    for frequency in (arb(14), ordinate, arb(15)):
        response, derivative = crossed_root(frequency, signed_terms, damping, scan_scale)
        normalized, _ = dephase(frequency, response, derivative, root_gain, log_mesh, log_ratio)
        print('Frequency, dephased root response', frequency, normalized)


if __name__ == '__main__':
    main()
