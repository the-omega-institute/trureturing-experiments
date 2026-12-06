"""Independent qutrit/field and number-state replays of a heralded radiative packet."""

from cmath import exp as cexp
from math import comb, cos, exp, factorial, fsum, pi, sin, sqrt


def angles(count):
    return [2*pi*j/count for j in range(count)]


def flag_weight(flag, phi, visibility):
    return (1 + (visibility*cos(3*phi) if flag == 0 else 0))/2


def source_kernel(z, visibility, count=96):
    """Trace the Fourier-measured three-branch instrument against normal-ordered D(z)."""
    phases = [cexp(2j*pi*j/3) for j in range(3)]
    flag_prob = [0.0]*3
    accepted_moment = 0j
    for phi in angles(count):
        amplitudes = [cexp(1j*phi)*phase for phase in phases]
        for k in range(3):
            for j, ket in enumerate(amplitudes):
                for l, bra in enumerate(amplitudes):
                    branch = phases[(-k*(j-l)) % 3]*cexp(-1+bra.conjugate()*ket)/(9*count)
                    flag_prob[k] += branch.real
                    accepted_moment += (flag_weight(k, phi, visibility)*branch
                                        * cexp(z*bra.conjugate()-z.conjugate()*ket))
    return flag_prob, accepted_moment


def number_moment(z, visibility):
    """Number-basis expression for the normalized moment after heralding."""
    x = abs(z)**2
    ring = fsum((-x)**n/factorial(n)**2 for n in range(40))
    correction = []
    for n in range(0, 34, 3):
        laguerre = fsum(comb(n+3, n-j)*(-x)**j/factorial(j) for j in range(n+1))
        correction.append(laguerre/factorial(n+3))
    return ring + 1j*visibility*exp(-1)*(z**3).imag*fsum(correction)


def squared_score(degree, step, overlap):
    """Fourier coefficients of a nonnegative square give a bounded measurement."""
    scale = 2*step*abs(overlap)
    grid = angles(37)
    def polynomial(y):
        x = sin(y)/scale
        t3 = 4*x**3-3*x
        if degree == 3:
            return scale**3*(2*x**2-1-t3)
        return scale**4*(8*x**4-8*x**2+1+4*t3)

    coeff = [sum(polynomial(y)**2*cexp(-1j*k*y) for y in grid)/len(grid)
             for k in range(2*degree+1)]
    score = ring = coeff[0].real
    error_gain = 0.0
    for k in range(1, len(coeff)):
        z = k*step*overlap
        observed = number_moment(z, 1)
        _, from_branches = source_kernel(z, 1)
        assert abs(observed-2*from_branches) < 2e-12
        score += 2*(coeff[k]*observed).real
        ring += 2*coeff[k].real*observed.real
        error_gain += 2*abs(coeff[k])*exp((k*step)**2/2)
    return score, ring, error_gain


def main():
    probabilities = [exp(-1)/factorial(n) for n in range(36)]
    residues = [sum(probabilities[k::3]) for k in range(3)]
    for visibility in (-1, 0, 1):
        flags, acceptance = source_kernel(0, visibility)
        assert max(abs(a-b) for a,b in zip(flags, residues)) < 2e-13
        assert abs(acceptance-0.5) < 2e-13
        for z in (0.5, -1.1, 0.3+0.4j):
            _, branch = source_kernel(z, visibility)
            assert abs(2*branch-number_moment(z, visibility)) < 2e-13
    print("flag probabilities", *(f"{p:.9f}" for p in residues), "acceptance 0.5")
    overlap = sqrt(.5)*sin(pi/600)/(pi/600)*cexp(1j*pi/6)
    low, high = 0., 1.2
    for _ in range(55):
        r = (low+high)/2
        if exp(-r*r/2)*number_moment(r*sqrt(.5), 0).real > .5:
            low = r
        else:
            high = r
    click = (1+exp(-r*r/2)*number_moment(r*overlap, 1).imag)/2
    assert .50472 < click < .50473
    print(f"half-fringe gain {r:.9f}, delayed port 0.5 vs {click:.9f}")
    for degree,step,expected in ((3,.35,.001469),(3,.65,-.144601),(4,.35,-.027417)):
        score,ring,gain = squared_score(degree,step,overlap)
        assert abs(score-expected) < 1e-6 and ring > 0
        print(f"{2*degree} harmonics, step {step}: ring={ring:.9f} herald={score:.9f} "
              f"error_gain={gain:.5f} visibility_threshold={ring/(ring-score):.6f}")
    for n, m in ((0, 0), (1, 1), (2, 2), (3, 3), (0, 3), (1, 4), (3, 6), (0, 6)):
        flag = n % 3
        projected = sum(flag_weight(flag, phi, 1)*cexp(1j*(n-m)*phi) for phi in angles(48))
        element = 2*sqrt(probabilities[n]*probabilities[m])*projected/48
        expected = probabilities[n] if n == m else 0
        if m == n+3 and flag == 0:
            expected = sqrt(probabilities[n]*probabilities[m])/2
        assert abs(element-expected) < 2e-15
    print(f"bounded counting/coherence contrast at v=1: {sqrt(probabilities[0]*probabilities[3])/2:.9f}")


if __name__ == "__main__":
    main()
