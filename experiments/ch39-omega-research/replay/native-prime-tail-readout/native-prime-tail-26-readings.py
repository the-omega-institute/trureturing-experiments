"""Independent outward-Arb audit: 26 extra real reads, unknown gain.

No shared checkout writes or imports from another researcher's work.
The supplied scripts are separately replayed; this file derives its own bounds.
"""
from fractions import Fraction as Q
from math import factorial
import json
from flint import arb as A, acb as C, ctx

ctx.prec = 224
iz = A('1e-8')
band = A('.008')
eps = A('.01306')
rho = A('.002')
E1 = A('32.2')*iz
E2 = A(53)*iz
points = (A('.0101'), A('.7836'))
weights = (C('.539285', '.31133'), C('-.222589', '-.304647'))
U = tuple(c/C(1, -p) for c, p in zip(weights, points))
M = tuple(abs(c) for c in weights)
center = sum(u.real*p for u, p in zip(U, points))/sum(u.real for u in U)
radii = (A('.01423'), A('.0754'))
interval_counts = (3, 8)  # Do not require the grid to contain its center.


def raw_moment_error(k, p):
    # Exact rational integration of the supplied strict-count majorant.
    ii = Q(1, 10**8)
    dd = Q(1, 10**8)
    def mom(n):
        return Q(factorial(n), p**(n+1))
    def der(j):
        return ((k*mom(k+j-1) if k else 0)
                +(p+Q('2.02'))*mom(k+j)+p*ii*mom(k+j+1))
    return ii*der(2)/32+10*dd*(der(0)+ii*der(1))+Q(p, 2)*ii*mom(k+2)


def margins():
    delta = A.pi()*band/(1+band/2)
    delta_max = 2*eps+7*iz
    nmax = A('.166')
    offsets = tuple(p-center for p in points)
    phase_caps = tuple((delta_max+nmax*abs(o))/2+rho for o in offsets)
    real_lowers = tuple(u.real*a.cos()-abs(u.imag)*a.sin()
                        for u, a in zip(U, phase_caps))
    assert sum(real_lowers) > 0
    assert real_lowers[0] > A('.01')*M[0]
    gamma = weights[0]*weights[1].conjugate()/C(1, (points[1]-points[0])/2)
    diagonal = sum(m*m for m in M)
    correction = 12*M[0]*M[1]*E2
    H = abs(U[1])+A('.01')*(M[1]+M[1]**2/(M[0]-M[1]))
    assert M[0] > M[1]
    # Each record loses at most H*rho^2/2 between theta_2 endpoints.
    fixed_loss = 16*iz+(6*E1+A('.002'))*sum(M)+H*rho**2
    minimum, minimizer = A(1), None
    cell_count = 66400  # Independent of the supplied 33200-cell partition.
    for k in range(cell_count):
        left = -nmax+A(k)/200000
        slope = left.union(left+A(1)/200000)
        q = tuple((delta+slope*o)/2 for o in offsets)
        bound = -fixed_loss
        for sigma in (-1, 1):
            phi1 = sigma*(q[0]-rho)
            best = A(1)
            for theta2 in (-rho, rho):
                phi2 = sigma*q[1]+theta2
                signal = sigma*((U[0]*C(0, phi1).exp()).imag
                                 +(U[1]*C(0, phi2).exp()).imag)
                sqnorm = diagonal+2*(gamma*C(0, phi1-phi2).exp()).real+correction
                value = signal-A('.01')*sqnorm.sqrt()
                best = best.min(value.lower()).lower()
            bound += best
        if bound.lower() < minimum:
            minimum, minimizer = bound.lower(), k
    assert minimum > A('5.50e-5')
    return minimum, minimizer, H, real_lowers


def main():
    # Measure facts used in both global and local curvature estimates.
    assert (Q(2)+raw_moment_error(2, 1))/(1-Q('32.2e-8')) < 3
    for k in range(1, 5):
        assert A(factorial(k))/2**k+6*E2 < 2
    assert A('.01')*(1+2*iz)**2 < A('.010000001')

    # Clipped pilot g_p stays in [.99,1.01], |g-g_p|<.081/z.
    kappa = A('1.000000001')
    assert 1+A('.081')*iz/A('.99') < kappa
    coarse = 2*eps/band+A('.162')
    assert coarse < A('3.5')
    assert (1+band+iz)*2*coarse < 4*A.pi()-2*eps
    assert band*2*coarse+4*eps < 2*A.pi()
    assert (1+iz)*2*coarse+2*eps < 4*A.pi()
    assert (1+band)*A('.162')/A('.99') < A('.166')
    assert (2*eps+7*iz+A('.166')*A('.761'))/2 < A('.077')
    assert A('.166')*(A('3.5')+A.pi())/2 < A('.56')
    assert A.pi()+(2*A.pi()+A('.154')+A('1.12')*iz)/2+rho < A('6.4')
    assert 2*sum(M)*(A('6.4')*A('1.012')+A('.56')*A('1.01')) < 16
    assert (1+iz)*(eps+A('.081'))+A('.027') < A.pi()
    assert A('.02425') < center < A('.02426')
    assert center-A('.01')-(coarse+A('.162'))*iz > A('.0101')
    assert (center+A('.01')+(coarse+A('.081'))*iz)/A('.99') < A('.99')
    for p, radius in zip(points, radii):
        distance = abs(p-center)+(A.pi()+coarse)*iz
        pilot_radius = eps+A('.081')*distance/A('.99')
        assert pilot_radius < radius
        motion = (A.pi()+kappa*(radius+pilot_radius))*iz
        assert p-motion > A('.01') and p+motion < A('.98')

    margin, cell, H, real_lowers = margins()

    # All arguments on the interpolation Taylor segments are <7/z
    # from their target; the .56/z mismatch error is also included.
    assert A('6.4')+2*kappa*radii[1]+A('.002') < 7
    error = A('.010000001')+3*E1+A('9.004')*iz+3*iz**2
    q1_cap = (2*eps+7*iz+A('.166')*abs(points[0]-center))/2
    phase1_cap = (q1_cap+A('.56')*iz
                  +2*(1+band)*kappa*radii[0]+rho)
    L = (A('.558'), A('.7972'))
    first_bound = (abs(U[0].imag)+abs(U[0].real)*phase1_cap.sin())/M[0]+error
    second_bound = 1/(1+points[1]**2).sqrt()+error
    assert first_bound < L[0] and second_bound < L[1]
    loss = A(0)
    for ell, m, radius, count in zip(L, M, radii, interval_counts):
        gap = (1+band+iz)*kappa*2*radius/count
        loss += ell*m*gap*(gap+A('.008'))/4
    remainder = margin-loss
    assert remainder > A('1.8e-6')
    # 4 grid values at first target, 9 at second; two carriers.
    reads = 2*sum(n+1 for n in interval_counts)
    assert reads == 26
    data = {'bits': ctx.prec, 'slope_cells': 66400, 'minimum_cell': cell,
            'reference_argument': str(center), 'aligned_margin_lower': str(margin),
            'gain_ratio_upper': str(kappa), 'theta2_second_derivative_upper': str(H),
            'real_response_lowers': [str(x) for x in real_lowers],
            'local_curvature_bounds_verified': [str(first_bound), str(second_bound)],
            'local_curvature_caps': [str(x) for x in L],
            'phase1_cap': str(phase1_cap),
            'interpolation_loss_upper': str(loss.upper()),
            'margin_after_interpolation_lower': str(remainder.lower()),
            'total_extra_real_readings': reads}
    print(json.dumps(data, indent=2))
    print('PASS: 26 extra real readings, with unknown gain and independent timing.')


if __name__ == '__main__':
    main()
