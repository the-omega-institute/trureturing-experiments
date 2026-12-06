"""Minimum weak-gain harmonic order for the two phase-sensitive TT preparations."""

from cmath import exp as cexp
from math import comb, exp, factorial, fsum, pi, sin, sqrt

from tt_delayed_packet import fringe_pair
from tt_qutrit_source import number_moment, source_kernel


def circle_coefficients(power_coefficients, scale):
    """Expand scale^N P((z-1)/(i*scale)) as a polynomial in z."""
    degree = len(power_coefficients)-1
    return [
        sum(value*comb(j,k)*(-1)**(j-k)*scale**(degree-j)/1j**j
            for j,value in enumerate(power_coefficients) if j >= k)
        for k in range(degree+1)
    ]


def ldl_pivots(gram):
    matrix = [row.copy() for row in gram]
    pivots = []
    for k in range(len(matrix)):
        pivot = matrix[k][k]
        assert abs(pivot.imag) < 1e-8 and pivot.real > 0
        pivots.append(pivot.real)
        for i in range(k+1, len(matrix)):
            for j in range(k+1, len(matrix)):
                matrix[i][j] -= matrix[i][k]*matrix[k][j]/pivot
    return pivots


def check_finite(model, step, overlap):
    if model == "specified":
        power_coefficients = [-1, 3, 2, -4]   # T2 - T3
    else:
        power_coefficients = [1, -3, -8, 4, 8]   # T4 + T3
    degree = len(power_coefficients)-1
    scale = 2*abs(overlap)*step
    coefficients = circle_coefficients(power_coefficients, scale)
    moments = {}
    for k in range(degree+1):
        r = k*step
        if model == "specified":
            ring, raw = fringe_pair(r, overlap)
            moment = raw/exp(-r*r/2)
        else:
            moment = number_moment(r*overlap, 1)
            _, joint = source_kernel(r*overlap, 1)
            assert abs(moment-2*joint) < 2e-12
        moments[k] = moment
        moments[-k] = moment.conjugate()
    lower = [[moments[j-i] for j in range(degree)] for i in range(degree)]
    pivots = ldl_pivots(lower)
    fourier = [sum(c*coefficients[i].conjugate() for i,c in enumerate(coefficients[k:]))
               for k in range(degree+1)]
    score = fourier[0].real+2*fsum((fourier[k]*moments[k]).real for k in range(1,degree+1))
    gain = 2*fsum(abs(fourier[k])*exp((k*step)**2/2) for k in range(1,degree+1))
    assert score < 0
    print(f"{model}: step={step}, harmonics={degree}, score={score:.10g}, "
          f"error_gain={gain:.7g}, raw tolerance={-score/gain:.6g}, "
          f"smallest lower pivot={min(pivots):.8g}")


def main():
    p0,p1,p2 = [fsum(exp(-1)/factorial(n) for n in range(j,36,3)) for j in range(3)]
    cross = 5*(p0-p2)/4
    gram = [[1,0,0,-p0/2],[0,.5,-p0/4,0],[0,-p0/4,.5,cross],[-p0/2,0,cross,.5]]
    print("heralded limiting lower-order pivots", *(f"{p:.8g}" for p in ldl_pivots(gram)))
    specified_limit = 1-5/exp(1)
    heralded_limit = 1-21*p1/2+35*p2/2-7*p0
    assert specified_limit < 0 and heralded_limit < 0
    print(f"limiting exclusion scores: specified={specified_limit:.9f}, heralded={heralded_limit:.9f}")
    overlap = sqrt(.5)*sin(pi/600)/(pi/600)*cexp(1j*pi/6)
    check_finite("specified", .25, overlap)
    check_finite("heralded", .30, overlap)


if __name__ == "__main__":
    main()
