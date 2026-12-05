"""Exact rational and outward-Arb certificate for improved carrier brackets.

Run with python3 -B carrier-band-certificate.py. No optimization is trusted.
"""
from fractions import Fraction as F
from math import factorial
from pathlib import Path
import runpy

from flint import acb, arb, ctx
import sympy as sp


def main():
    ctx.prec = 192
    original = Path(__file__).parent / 'native-prime-tail-intercept-recovery.py'
    runpy.run_path(str(original), run_name='__main__')
    # The original main selects 160 bits; restore our precision.
    ctx.prec = 192
    c = list(map(F, ['.901118', '-.413871', '-.073822']))
    R = F('.099437')
    r, s, y = sp.symbols('r s y', real=True)
    c0, c1, c2 = map(sp.Rational, c)
    P = c0 + c1*(1-2*r) + c2*(1-4*r+2*r*r)
    basis = [1, 1-2*r, 1-4*r+2*r*r]
    for i in range(3):
        for j in range(3):
            assert sp.integrate(2*sp.exp(-2*r)*basis[i]*basis[j], (r,0,sp.oo)) == int(i == j)
    v = -sp.I*s/(2-sp.I*s)
    E = 1/(1-sp.I*s) - 2/(2-sp.I*s)*(c0+c1*v+c2*v*v)
    p0 = 8-8*c0
    p1 = -12+16*c0+4*c1
    p2 = 6-10*c0-6*c1-2*c2
    p3 = -1+2*(c0+c1+c2)
    q = [64*R*R-p0*p0,
         112*R*R+2*p0*p2-p1*p1,
         60*R*R-p2*p2+2*p1*p3,
         13*R*R-p3*p3, R*R]
    Q = sum(q[i]*y**i for i in range(5))
    assert sp.cancel((sp.Rational(R)**2-E*sp.conjugate(E))*(1+s*s)*(4+s*s)**3-Q.subs(y,s*s)) == 0
    # Global positivity certificate, with no numerical root isolation.
    rho = F('.1784')
    qa = q[2]
    qb = q[1]+3*q[3]*rho**2+4*q[4]*rho**3
    qc = q[0]-2*q[3]*rho**3-3*q[4]*rho**4
    decomposition = (qa*y*y+qb*y+qc
                     +q[3]*(y-rho)**2*(y+2*rho)
                     +q[4]*(y-rho)**2*(y*y+2*rho*y+3*rho*rho))
    assert sp.expand(Q-decomposition) == 0
    assert qa > 0 and qb*qb-4*qa*qc < 0 and q[3] > 0 and q[4] > 0
    print('EXACT residual-square polynomial coefficients:', q)
    print('EXACT tangent-quadratic discriminant:', qb*qb-4*qa*qc)
    print('EXACT residual certificate: |E(s)| < 0.099437 for every real s')
    monomial_norm = sum(abs(F(P.expand().coeff(r,k))) for k in range(3))
    norm_sq = sum(x*x for x in c)
    assert monomial_norm < F('1.685')
    assert 6*monomial_norm < 11 and 6*monomial_norm**2 < 18
    print('EXACT monomial l1 norm and limiting norm squared:', monomial_norm, norm_sq)

    # Recheck the complete moment comparison, not only rounded E1/E2.
    iz0 = F(1,1000)
    def moment(k,p):
        return F(factorial(k),p**(k+1))
    for p,powers,Z,D in [(1,[0],F('1.2'),F(31)),(2,range(5),F(7),F(46))]:
        for k in powers:
            def derivative(j):
                a = (p+2)*moment(k+j,p)+p*iz0*moment(k+j+1,p)
                return a+(k*moment(k+j-1,p) if k else 0)
            assert derivative(2)/32+F(p,2)*moment(k+2,p) < Z
            assert 10*(derivative(0)+iz0*derivative(1)) < D
    print('EXACT finite moment comparisons: PASS')

    def A(x):
        return arb(str(x))
    ac = list(map(lambda x: arb(x.numerator)/x.denominator,c))
    n2 = sum(x*x for x in ac)
    Rarb = A('.099437')
    # Obstructions at the improved finite threshold and improved band.
    for zmin, band, cap in [('1e7','.0077','.020098'),('1e8','.007704','.02011')]:
        iz, d = 1/A(zmin), A('1e-8')
        E1, E2 = A('1.2')*iz+31*d, 7*iz+46*d
        assert 2/(1-E1) < 3 and A('2.5')/(A('.5')-E2) < 6
        phase_bound = arb.pi()*A(band)/(1+A(band)/2)-A('.004')+A('.004')*iz
        assert phase_bound < A(cap)
        assert (2*arb.pi()+A('.004'))*A('1.002') < A('6.4')
        norm = A(cap)*(n2+18*E2).sqrt()
        residual = A(cap)*Rarb+A('6.4')*iz+A(cap)*(3*E1+11*E2)
        assert norm < A('.02') and residual < A('.002')
        print('OBSTRUCTION z >=',zmin,'B/z =',band)
        print('  uniform carrier discrepancy cap:',phase_bound)
        print('  full difference coefficient norm <',norm)
        print('  full difference amplitude <',residual)
        print('  coefficient margin >', A('.02')-norm)
        print('  amplitude margin >',A('.002')-residual)

    # Adaptive recovery, uniformly over the whole registration/gain prior.
    iz, d = 1/A('1e7'), A('1e-8')
    E1 = A('1.2')*iz+31*d
    f = 3*E1+2*iz
    a = 1/(1+A('.071')**2).sqrt()
    eta, eps = A('.0145'), A('.01306')
    coarse = ((A('.01')+arb(2).sqrt()*(A('.001')+A('1.01')/500)+f)/a).asin()
    refined = (A('.01302')+(1-a)*eta.sin()+f)/eta.cos()
    assert coarse < eta and refined < eps
    assert A('1.01')*(A('1.01')+A('.081'))*arb.pi()/(2*A('.99')) < 2
    assert A('.071')+2*eps < arb.pi() and 6*eps < arb.pi()
    B = A('.00835')
    lift_bound = (1+iz)*2*eps/B+eps
    assert lift_bound < arb.pi()
    assert arb.pi()*iz/(2*A('.99')) < A('.01')
    assert (1+iz)*(eps+A('.99')*A('.081'))+A('.027') < arb.pi()
    assert 1/A('1e7') <= A('.001') and d <= A('1e-5')
    print('RECOVERY z >= 1e7, B/z = .00835, every allowed registration')
    print('  coarse phase <',coarse)
    print('  refined phase <',refined)
    print('  base lift discrepancy <',lift_bound)
    print('  lift margin >',arb.pi()-lift_bound)
    print('PASS: (.0077z,.00835z] at z>=1e7; (.007704z,.00835z] at z>=1e8')


    test_frequency, cosine_weight = arb(".422"), arb(".177")
    kernel_squared_norm = (
        (cosine_weight**2 + 1) / 2
        + (cosine_weight**2 - 1 + 2 * cosine_weight * test_frequency)
        / (2 * (1 + test_frequency**2))
    )
    signal_response = (cosine_weight + test_frequency) / (1 + test_frequency**2)
    limiting_dual = (
        arb(".02") * kernel_squared_norm.sqrt() + arb(".002") * (1 + cosine_weight**2).sqrt()
    ) / signal_response
    assert limiting_dual < arb(".02011463")
    limiting_primal = arb(".020113")
    polynomial_norm = (arb(str(c[0]))**2 + arb(str(c[1]))**2 + arb(str(c[2]))**2).sqrt()
    assert limiting_primal * polynomial_norm < arb(".019999571")
    assert limiting_primal * arb(str(R)) < arb(".001999976382")
    print("PASS: limiting complex-envelope compensation bracket [.020113, .02011463]")

    inverse_cutoff = arb("1e-8")
    bandwidth_fraction = arb(".007706")
    delta = arb.pi() * bandwidth_fraction / (1 + bandwidth_fraction / 2)
    weight_norm = (1 + cosine_weight**2).sqrt()
    imaginary_response = abs(cosine_weight * test_frequency - 1) / (1 + test_frequency**2)
    envelope_error = (arb("1.2") + 31) * inverse_cutoff
    squared_measure_error = (arb(7) + 46) * inverse_cutoff
    phase_bound = arb(".017")
    assert delta / 2 + arb(".002") < phase_bound
    assert 2 * arb.pi() + arb(".002") < arb("6.3")
    assert 2 * arb("6.3") * arb("1.012") * weight_norm < 13
    timing_derivative = (
        signal_response * phase_bound.cos() - imaginary_response * phase_bound.sin()
        - weight_norm * (arb(".01") + 3 * envelope_error
                         + (arb("6.3") + arb("1.012")) * inverse_cutoff)
    )
    assert timing_derivative > arb(".48")
    centered_amplitude = 2 * (delta / 2 - arb(".002")).sin()
    lower_signal = signal_response - 3 * weight_norm * envelope_error
    assert centered_amplitude > 0 and lower_signal > 0
    finite_dual_margin = (
        centered_amplitude * lower_signal
        - arb(".02") * (kernel_squared_norm + 3 * weight_norm**2 * squared_measure_error).sqrt()
        - arb(".002") * weight_norm - 13 * inverse_cutoff
    )
    assert finite_dual_margin > arb("4.38e-7")
    print("PASS: centered fixed-gain aliases at B >= .007706z have real two-reading margin",
          finite_dual_margin)

    points = (arb(".031"), arb(".788"))
    weights = (acb(".5512", ".2987"), acb("-.21565", "-.30444"))
    weight_sum = sum(map(abs, weights))
    assert arb.pi() * inverse_cutoff < arb(".001")
    assert 2 * arb("6.3") * arb("1.012") * weight_sum < 13
    delta = arb.pi() * arb(".007981") / (1 + arb(".007981") / 2)
    assert delta / 2 + arb(".002") < phase_bound
    responses = [weight / acb(1, -point) for weight, point in zip(weights, points)]
    for weight, response in zip(weights, responses):
        derivative = (
            response.real * phase_bound.cos() - abs(response.imag) * phase_bound.sin()
            - abs(weight) * (arb(".01") + 3 * envelope_error
                             + (arb("6.3") + arb("1.012")) * inverse_cutoff)
        )
        assert derivative > arb(".0062")
    correlation = weights[0] * weights[1].conjugate() / acb(1, (points[1] - points[0]) / 2)
    squared_norm = sum(abs(weight)**2 for weight in weights) + 2 * correlation.real
    norm_error = 12 * abs(weights[0]) * abs(weights[1]) * squared_measure_error
    lower_response = sum(response.real for response in responses) - 3 * weight_sum * envelope_error
    centered_amplitude = 2 * (delta / 2 - arb(".002")).sin()
    assert lower_response > 0 and centered_amplitude > 0
    translated_margin = (
        centered_amplitude * lower_response - arb(".02") * (squared_norm + norm_error).sqrt()
        - arb(".002") * weight_sum - 13 * inverse_cutoff
    )
    assert translated_margin > arb("9e-7")
    print("PASS: every translated centered same-gain pair at B >= .007981z has real margin",
          translated_margin)

    known_gain_band = arb(".008")
    phase_diameter = 2 * eps
    maximum_scaled_spacing = 2 * phase_diameter / known_gain_band
    assert maximum_scaled_spacing < arb("6.531")
    assert (1 + known_gain_band + inverse_cutoff) * maximum_scaled_spacing < 4 * arb.pi() - phase_diameter
    assert 2 * phase_diameter < 2 * arb.pi() - 2 * phase_diameter
    assert (1 + inverse_cutoff) * maximum_scaled_spacing + 2 * eps < 4 * arb.pi()
    assert (phase_diameter + maximum_scaled_spacing * inverse_cutoff) / 2 + arb(".002") < phase_bound
    delta = arb.pi() * known_gain_band / (1 + known_gain_band / 2)
    assert delta < phase_diameter
    assert (2 * arb.pi() + phase_diameter) / 2 + arb.pi() + arb(".002") < arb("6.3")
    carrier_test_margin = (
        2 * (delta / 2 - arb(".002")).sin() * lower_response
        - arb(".02") * (squared_norm + norm_error).sqrt()
        - arb(".002") * weight_sum - 13 * inverse_cutoff
    )
    mesh_step = arb(".000025")
    assert 523 * mesh_step >= eps
    mesh_loss = arb("1.012") * (1 + known_gain_band + inverse_cutoff) * weight_sum * mesh_step
    assert mesh_loss < arb("2.57e-5")
    assert carrier_test_margin - mesh_loss > arb("8e-6")
    assert (arb.pi() + eps + 523 * mesh_step) * inverse_cutoff < arb(".001")
    print("PASS: finite intercept recovery at known gain and B = .008z, gridded separation margin",
          carrier_test_margin - mesh_loss)


    unknown_gain_band = arb(".00805")
    weighted_center, coarse_radius, minimum_margin = affine_gain_margin(
        points, weights, unknown_gain_band, eps, arb(".74"), arb(".067"), arb(".075")
    )
    assert arb(".05135") < weighted_center < arb(".05136")
    assert (weighted_center - arb("1.02") - coarse_radius * inverse_cutoff) / arb(".99") > arb("-.99")
    assert (weighted_center + arb(".01") + coarse_radius * inverse_cutoff) / arb(".99") < arb(".99")
    assert minimum_margin > arb("5.50e-5")
    mesh_step = arb(".00004")
    assert eps + arb(".74") * arb(".081") / arb(".99") < 1875 * mesh_step
    mesh_loss = (arb("1.012") * (1 + unknown_gain_band + inverse_cutoff)
                 * arb("1.01") / arb(".99") * weight_sum * mesh_step)
    assert mesh_loss < arb("4.18e-5")
    assert minimum_margin - mesh_loss > arb("1.32e-5")
    assert (1 + inverse_cutoff) * (eps + arb(".081")) + arb(".027") < arb.pi()
    print("PASS: joint finite recovery at B = .00805z, gridded separation margin", minimum_margin - mesh_loss)


    physical_band = arb(".008")
    physical_points = (arb(".0101"), arb(".7836"))
    physical_weights = (acb(".539285", ".31133"), acb("-.222589", "-.304647"))
    center, radius, physical_margin = affine_gain_margin(
        physical_points, physical_weights, physical_band, eps, arb(".761"), arb(".069"), arb(".077")
    )
    assert arb(".02425") < center < arb(".02426")
    # The joint physical prior gives h-g <= .01 and h >= -.01.
    assert center - arb(".01") - (radius + arb(".081")) * inverse_cutoff > arb(".01") * arb("1.01")
    assert (center + arb(".01") + radius * inverse_cutoff) / arb(".99") < arb(".99")
    physical_step = arb(".00001")
    assert eps + arb(".761") * arb(".081") / arb(".99") < 7600 * physical_step
    physical_weight_sum = sum(map(abs, physical_weights))
    physical_mesh_loss = (arb("1.012") * (1 + physical_band + inverse_cutoff)
                          * arb("1.01") / arb(".99") * physical_weight_sum * physical_step)
    assert physical_margin - physical_mesh_loss > arb("1.45e-6")
    assert (arb.pi() + 7 + 7600 * physical_step) * inverse_cutoff < arb(".0001")
    print("PASS: joint finite recovery in h=b+gc at B = .008z, gridded separation margin",
          physical_margin - physical_mesh_loss)


def affine_gain_margin(points, weights, unknown_gain_band, eps, target_radius,
                       correlation_radius, half_phase_radius):
    inverse_cutoff = arb("1e-8")
    phase_diameter = 2 * eps
    responses = [weight / acb(1, -point) for weight, point in zip(weights, points)]
    signal_weights = [response.real for response in responses]
    assert all(weight > 0 for weight in signal_weights)
    weight_sum = sum(map(abs, weights))
    weighted_center = sum(weight * point for weight, point in zip(signal_weights, points)) / sum(signal_weights)
    coarse_radius = phase_diameter / unknown_gain_band + arb(".162")
    assert coarse_radius < arb("3.5") and weighted_center + coarse_radius * inverse_cutoff < arb(".071")
    assert max(abs(point - weighted_center) for point in points) + 7 * inverse_cutoff < target_radius
    assert (1 + unknown_gain_band + inverse_cutoff) * 2 * coarse_radius < 4 * arb.pi() - phase_diameter
    assert unknown_gain_band * 2 * coarse_radius + 2 * phase_diameter < 2 * arb.pi()
    assert (1 + inverse_cutoff) * 2 * coarse_radius + 2 * eps < 4 * arb.pi()
    envelope_error = (arb("1.2") + 31) * inverse_cutoff
    squared_measure_error = (arb(7) + 46) * inverse_cutoff
    correlation = weights[0] * weights[1].conjugate() / acb(1, (points[1] - points[0]) / 2)
    norm_error = 12 * abs(weights[0]) * abs(weights[1]) * squared_measure_error

    slope_bound = arb(".166")
    assert (1 + unknown_gain_band) * arb(".162") / arb(".99") < slope_bound
    phase_minimum = arb.pi() * unknown_gain_band / (1 + unknown_gain_band / 2)
    phase_maximum = phase_diameter + 7 * inverse_cutoff
    phases = phase_minimum.union(phase_maximum)
    timing_radius = arb(".002")
    assert slope_bound * (points[1] - points[0]) / 2 + 2 * timing_radius < correlation_radius
    assert abs(correlation.real) * correlation_radius.sin() < correlation.imag * correlation_radius.cos()
    assert (phase_maximum + slope_bound * target_radius) / 2 < half_phase_radius
    assert slope_bound * (arb("3.5") + arb.pi()) / 2 < arb(".56")
    assert arb.pi() + (2 * arb.pi() + 2 * half_phase_radius + arb("1.12") * inverse_cutoff) / 2 + timing_radius < arb("6.4")
    assert 2 * weight_sum * (arb("6.4") * arb("1.012") + arb(".56") * arb("1.01")) < 16

    diagonal = sum(abs(weight)**2 for weight in weights)

    def worst_coefficient_norm(relative_phase):
        cross_term = correlation * acb(0, relative_phase - 2 * timing_radius).exp()
        return (diagonal + 2 * cross_term.real + norm_error).sqrt()

    minimum_margin = arb(1)
    for index in range(3320):
        low = -slope_bound + arb(index) / 10000
        slope = low.union(low + arb(".0001"))
        shifts = [slope * (point - weighted_center) for point in points]
        signal = 2 * sum(weight * ((phase_minimum + shift) / 2).sin()
                         for weight, shift in zip(signal_weights, shifts))
        timing_loss = 2 * timing_radius * sum(
            weight.max(abs(response.imag * ((phases + shift) / 2).sin()))
            for weight, response, shift in zip(signal_weights, responses, shifts)
        ) + timing_radius**2 * sum(map(abs, responses))
        relative_phase = (shifts[0] - shifts[1]) / 2
        deficit = (
            signal - timing_loss - arb(".01") * (worst_coefficient_norm(relative_phase)
                                                   + worst_coefficient_norm(-relative_phase))
            - arb(".002") * weight_sum - 16 * inverse_cutoff - 6 * weight_sum * envelope_error
        )
        minimum_margin = minimum_margin.min(deficit.lower()).lower()

    return weighted_center, coarse_radius, minimum_margin


if __name__ == '__main__':
    main()
