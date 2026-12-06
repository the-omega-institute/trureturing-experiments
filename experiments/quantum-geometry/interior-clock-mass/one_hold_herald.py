"""A Bell reference, one controlled hold, and a source X herald."""

import cmath
import math
from itertools import product


def readout(theta, source_retention, clock_retention, warm, flag):
    """Mix the three physical classical inputs before normalizing either herald."""
    output = [[0j]*4 for _ in range(4)]
    for initial, za, zb in product(range(2), repeat=3):
        weight = (warm if initial else 1-warm)
        weight *= (1+(-1)**za*source_retention)*(1+(-1)**zb*clock_retention)/4
        # Bell RA, energy state B, Hadamard B, independent Z errors, diagonal hold.
        state = [0j]*8
        for i,j in product(range(2), repeat=2):
            sign = (-1)**(initial*j + za*i + zb*j)
            state[6*i+j] = sign*cmath.exp(1j*theta*i*j)/2
        amplitudes = [(state[4*r+j]+flag*state[4*r+2+j])/math.sqrt(2)
                      for r,j in product(range(2), repeat=2)]
        for i,j in product(range(4), repeat=2):
            output[i][j] += weight*amplitudes[i]*amplitudes[j].conjugate()
    success = sum(output[i][i].real for i in range(4))
    return success, [[v/success for v in row] for row in output]


def spectrum(theta, p, q):
    sine, cosine = math.sin(theta/2), math.cos(theta/2)
    odd = math.sqrt((p-q)**2 + 4*p*q*sine**2)
    even = math.sqrt((p-q)**2 + 4*p*q*cosine**2)
    return [(1-p*q-odd)/4, (1-p*q+odd)/4, (1+p*q-even)/4, (1+p*q+even)/4]


def verify(theta, p, bare_q, b):
    q = bare_q*(1-2*b)
    success, rho = readout(theta, p, bare_q, b, 1)
    other, minus = readout(theta, p, bare_q, b, -1)
    assert abs(success-0.5) < 1e-14 and abs(other-0.5) < 1e-14
    for i,j in product(range(4), repeat=2):
        a, k = divmod(i, 2)
        c, l = divmod(j, 2)
        predicted = p**(a!=c)*q**(k!=l)*cmath.exp(1j*theta*(a*k-c*l))/4
        assert abs(rho[i][j]-predicted) < 1e-14
        assert abs(minus[i][j] - (-1)**(a+c)*predicted) < 1e-14
    pt = [[rho[2*(i//2)+j%2][2*(j//2)+i%2] for j in range(4)] for i in range(4)]
    eigs = spectrum(theta, p, q)
    # Four power sums determine the complete spectrum, including repeated eigenvalues.
    power = pt
    for order in range(1,5):
        assert abs(sum(power[i][i] for i in range(4))-sum(v**order for v in eigs)) < 1e-13
        power = [[sum(power[i][k]*pt[k][j] for k in range(4)) for j in range(4)]
                 for i in range(4)]
    return rho


def best_ratio(g, gamma_a, gamma_b, s0, z):
    # Both linewidths are positive and both initial contrasts are strictly between 0 and 1.
    a, b = -math.log(s0), -math.log(z)
    lo, hi = 0.0, math.pi/g
    for _ in range(60):
        t = (lo+hi)/2
        slope = g/math.tan(g*t/2) - gamma_a/math.tanh(a+gamma_a*t) - gamma_b/math.tanh(b+gamma_b*t)
        if slope > 0:
            lo = t
        else:
            hi = t
    t = (lo+hi)/2
    ratio = math.sin(g*t/2)**2/(math.sinh(a+gamma_a*t)*math.sinh(b+gamma_b*t))
    return t, ratio


def main():
    cases = list(product((0,.7,math.pi/2,math.pi,5.1), (0,3/8,.8,1),
                         (0,.8,1), (0,.25,.5)))
    for theta, p, bare_q, b in cases:
        verify(theta, p, bare_q, b)
    print(f"{len(cases)} three-qubit preparations, both heralds, all four PT eigenvalues verified")
    rho = verify(math.pi, 3/8, 1, 1/4)
    signs = (1,1,1,-1)
    fidelity = sum(signs[i]*signs[j]*rho[i][j] for i,j in product(range(4),repeat=2)).real/4
    assert abs(fidelity-33/64) < 1e-14
    print(f"pi hold: graph fidelity={fidelity:.8f}, PT minimum={min(spectrum(math.pi,3/8,.5)):.8f}")
    for g in (5,10):
        t, ratio = best_ratio(g, .1, .2, 3/8, .5)
        p, q = (3/8)*math.exp(-.1*t), .5*math.exp(-.2*t)
        verify(g*t, p, math.exp(-.2*t), .25)
        minimum = min(spectrum(g*t,p,q))
        assert (ratio > 1) == (g == 10) == (minimum < 0)
        print(f"g={g}: T={t:.9f}, best detection ratio={ratio:.9f}, PT minimum={minimum:.9f}")
    clean = min(spectrum(math.pi,.8,.8))
    warm = min(spectrum(math.pi,.4,.4))
    assert clean < 0 < warm
    print(f"same physical hold: ideal input PT minimum {clean:.4f}, imperfect input {warm:.4f}")


if __name__ == "__main__":
    main()
