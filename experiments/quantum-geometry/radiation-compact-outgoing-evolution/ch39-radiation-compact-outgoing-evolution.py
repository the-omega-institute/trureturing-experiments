"""Test the actual radiation angular multiplier and finite-band commutator symbol."""
from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
from runpy import run_path

import numpy as np
from scipy.signal import fftconvolve

FROZEN_SHA = "7194a13957a226e4b41d3a3f33c48151f44142a964dca51f6fa0d298060c5975"


def frequencies(coefficients):
    width = (len(coefficients)-1)//2
    return np.arange(-width, width+1)


def evaluate(coefficients, theta):
    return np.dot(coefficients, np.exp(1j*frequencies(coefficients)*theta))


def evaluate_grid(coefficients, count):
    data = np.zeros(count, complex)
    data[frequencies(coefficients) % count] = coefficients
    return (count*np.fft.ifft(data)).real


def derivative(coefficients):
    return 1j*frequencies(coefficients)*coefficients


def weight_and_primitive(alpha, outgoing, incoming):
    """Use a squared Fejer kernel to resolve the very narrow positive arc."""
    first, last = sorted((outgoing, incoming))
    midpoint = (first+last)/2
    if evaluate(alpha, midpoint).real > 0:
        positive, negative = midpoint, midpoint+np.pi
    else:
        negative, positive = midpoint, midpoint+np.pi
    assert evaluate(alpha, positive).real > 0 > evaluate(alpha, negative).real
    degree = 8192
    triangle = 1-np.abs(np.arange(-degree+1, degree))/degree
    squared = fftconvolve(triangle, triangle)
    squared /= squared[len(squared)//2]
    j = frequencies(squared)
    epsilon = 1e-8
    positive_weight = squared.astype(complex)*np.exp(-1j*j*positive)
    negative_weight = squared.astype(complex)*np.exp(-1j*j*negative)
    positive_weight[len(j)//2] += epsilon
    negative_weight[len(j)//2] += epsilon
    i_plus = np.convolve(positive_weight, alpha)[len(j)//2+2].real
    i_minus = np.convolve(negative_weight, alpha)[len(j)//2+2].real
    assert i_plus > 0 > i_minus
    a = (-i_minus*positive_weight+i_plus*negative_weight)/(i_plus-i_minus)
    ap = np.convolve(a, alpha)
    m = frequencies(ap)
    assert abs(ap[len(m)//2]) < 1e-10
    f = np.zeros_like(ap)
    nonzero = m != 0
    f[nonzero] = -ap[nonzero]/(1j*m[nonzero])
    f[len(m)//2] = -(evaluate(f, outgoing)+evaluate(f, incoming)).real/2
    assert evaluate(f, outgoing).real > 0 > evaluate(f, incoming).real
    for root in (outgoing, incoming):
        assert (evaluate(derivative(alpha), root)*evaluate(f, root)).real > 0
    return a, f, i_plus, i_minus


def radial(x):
    """Smooth monotone plateau with uniformly positive derivative on [1,2]."""
    s = np.clip((x-.5)/2.5, 0., 1.)
    return s**3*(10+s*(-15+6*s)), 12*s**2*(1-s)**2


def actual_rows(normal, omega, parity, k):
    rows = []
    n = 2*k+parity
    for j, coefficient in enumerate(normal):
        source = n+4-2*j
        factor = np.ones_like(n, dtype=float)
        for r in range(4-j):
            factor *= source-r
        for r in range(1, j+1):
            factor *= n-j+r
        entry = coefficient*np.sqrt(factor)
        if j == 2:
            entry += omega*(n+.5)
        rows.append(entry)
    return rows


def exact_commutator_row(normal, omega, parity, k, R, f, theta, lam):
    j = frequencies(f)
    fj = f*np.exp(1j*j*theta)
    row = actual_rows(normal, omega, parity, np.array(float(k)))
    shifted_row = actual_rows(normal, omega, parity, k+j)
    g = lambda x: 1+lam*radial(x/R)[0]
    answer = 0j
    for ell, row_value, shifted_value in zip(2-np.arange(5), row, shifted_row):
        am = row_value*(g(k+ell)+g(k+ell+j))/2
        ma = shifted_value*(g(k)+g(k+j))/2
        answer += np.exp(1j*ell*theta)*np.dot(fj, am-ma)
    return 1j*answer


def check_case(frozen, physical_t):
    normal = frozen["wick_coefficients"](physical_t)
    alpha = 4*normal[::-1]
    unit_roots = [z for z in np.polynomial.polynomial.polyroots(normal[::-1])
                  if abs(abs(z)-1) < 1e-7]
    assert len(unit_roots) == 2
    angles = [np.angle(z) for z in unit_roots]
    outgoing = max(angles, key=lambda t: evaluate(derivative(alpha), t).real)
    incoming = min(angles, key=lambda t: evaluate(derivative(alpha), t).real)
    a, f, i_plus, i_minus = weight_and_primitive(alpha, outgoing, incoming)
    count = 131072
    p = evaluate_grid(alpha, count)
    pd = evaluate_grid(derivative(alpha), count)
    a_grid, f_grid = evaluate_grid(a, count), evaluate_grid(f, count)
    base = pd*f_grid
    assert a_grid.min() > 0
    negative = base < 0
    c0 = 1+2*np.max(-base[negative]/p[negative]**2)
    d = base+c0*p*p
    assert d.min() > 0
    a0 = a_grid.min()/2
    lam = min(0.1, a0/(4*c0))
    x = 1.5
    chi, chip = radial(x)
    principal_shell = (2*x*(1+lam*chi)*a_grid*p*p
                       +lam*x*x*chip*base)
    assert principal_shell.min() > 0
    print(f"t={physical_t:.5f}: Fejer signs {i_plus:.7g}, {i_minus:.7g}, "
          f"min a={a_grid.min():.7g}, min d={d.min():.7g}, lambda={lam:.7g}")

    # Direct row commutator against the angular exponential at moderate radii.
    # A larger lambda is chosen solely to diagnose the leading symbol numerically.
    test_lambda = .125
    angle_samples = (outgoing, incoming, outgoing+.05, outgoing+1)
    for parity in (0, 1):
        errors = []
        for radius in (100000, 200000, 400000):
            k = int(x*radius)
            g = 1+test_lambda*chi
            gp = test_lambda*chip/radius
            max_error = 0.0
            for theta in angle_samples:
                actual = exact_commutator_row(
                    normal, frozen["OMEGA"], parity, k, radius, f, theta, test_lambda)
                pth = evaluate(alpha, theta)
                dpth = evaluate(derivative(alpha), theta)
                fth = evaluate(f, theta)
                dfth = evaluate(derivative(f), theta)
                expected = k*k*gp*dpth*fth-2*k*g*pth*dfth
                max_error = max(max_error, abs(actual-expected))
            errors.append(max_error)
        assert errors[-1] < max(10*errors[0], 1e-5)
        assert errors[-1]/400000 < 1e-3
        print(f"  parity={parity}: commutator row remainder {errors}")


def main():
    parser = ArgumentParser(description=__doc__)
    sibling = Path(__file__).resolve().parent.parent
    parser.add_argument("--frozen", type=Path, default=sibling/
                        "radiation-frozen-resolvent-average/ch39-radiation-frozen-resolvent-average.py")
    args = parser.parse_args()
    assert sha256(args.frozen.read_bytes()).hexdigest() == FROZEN_SHA
    frozen = run_path(str(args.frozen))
    for physical_t in (0.3317, 0.332):
        check_case(frozen, physical_t)
    print("actual angular escape and commutator-symbol diagnostics passed")


if __name__ == "__main__":
    main()
