"""Five retarded STF channels, independent TT contractions and unequal qubits."""

from fractions import Fraction
from math import comb, factorial, sqrt
import numpy as np
from scipy.optimize import brentq


DERIVATIVES = ((0, 0, 12, 36, 36), (0, -4, -12, -24, -24), (2, 4, 6, 6, 6))
POLYNOMIALS = ((-16, 0, 0, 3600, 10800, 32400),
               (-16, 0, 400, -1200, 0, 14400),
               (-16, 100, -200, 300, -900, 900))
CHANNEL = (0, 1, 1, 2, 2)
Z_AXIS = np.array([0., 0., 1.])


def transfer(m, y):
    return 1.25*np.exp(1j*y)/y * sum(c*(1j/y)**k for k, c in enumerate(DERIVATIVES[m]))


def basis():
    out = [np.diag([-1., -1., 2.])/sqrt(6)]
    for i, j in ((0, 2), (1, 2)):
        e = np.zeros((3, 3))
        e[i, j] = e[j, i] = 1/sqrt(2)
        out.append(e)
    out.append(np.diag([1., -1., 0.])/sqrt(2))
    e = np.zeros((3, 3))
    e[0, 1] = e[1, 0] = 1/sqrt(2)
    return out + [e]


def curvature(e, f, y):
    # Set k=1. Differentiate the outgoing radial U=exp(i*y)/y up to fourth order.
    u, d1, d2, d3, d4 = [
        np.exp(1j*y)*sum(comb(j, i)*1j**(j-i)*(-1)**i*factorial(i)/y**(i+1)
                          for i in range(j+1)) for j in range(5)]
    s = np.sum(e*f)
    l = (e @ Z_AXIS) @ (f @ Z_AXIS)
    q = e[2, 2]*f[2, 2]
    hessian = (d2-d1/y)*l + d1/y*s
    fourth = ((d4-6*d3/y+15*d2/y**2-15*d1/y**3)*q
              + 4*(d3/y-3*d2/y**2+3*d1/y**3)*l + 2*(d2/y**2-d1/y**3)*s)
    return 2.5*(u*s + 2*hessian + fourth/2)


def verify_tensors():
    mu, weights = np.polynomial.legendre.leggauss(48)
    phi = 2*np.pi*np.arange(16)/16
    radial = np.sqrt(1-mu[:, None]**2)
    n = np.stack(np.broadcast_arrays(radial*np.cos(phi), radial*np.sin(phi), mu[:, None]), axis=-1)
    for i, e in enumerate(basis()):
        for j, f in enumerate(basis()):
            en, fn = n @ e, n @ f
            tt = (2*np.sum(e*f)-4*np.sum(en*fn, axis=-1)
                  + np.sum(n*en, axis=-1)*np.sum(n*fn, axis=-1))
            for y in (.9, 2., 4.3):
                expected = transfer(CHANNEL[i], y) if i == j else 0j
                overlap = np.sum(weights*np.cos(y*mu)*tt.mean(axis=1))*5/8
                np.testing.assert_allclose([curvature(e, f, y), overlap],
                                           [expected, expected.imag], atol=2e-12)


def positive_roots(coefficients):
    # Rational Sturm chain. Coefficients here are in descending order.
    poly = list(map(Fraction, reversed(coefficients)))
    chain = [poly, [c*(len(poly)-1-i) for i, c in enumerate(poly[:-1])]]
    while len(chain[-1]) > 1:
        p, q = chain[-2][:], chain[-1]
        while len(p) >= len(q):
            scale = p[0]/q[0]
            p = [c-scale*d for c, d in zip(p, q + [0]*(len(p)-len(q)))]
            while p and not p[0]:
                p.pop(0)
        if not p:
            break
        chain.append([-c for c in p])

    def variations(index):
        signs = [row[index] > 0 for row in chain if row[index]]
        return sum(a != b for a, b in zip(signs, signs[1:]))
    return variations(-1)-variations(0)


def direct_pt(n1, n2, overlap, phase):
    paths = np.array([[0, 0], [0, 1], [1, 0], [1, 1]])
    gram = np.array([[n1, overlap], [np.conj(overlap), n2]])
    records = paths @ gram @ paths.T
    norms = np.diag(records).real
    ab = paths[:, 0]*paths[:, 1]
    rho = np.exp(records.T-(norms[:, None]+norms[None, :])/2
                 + 1j*phase*(ab[:, None]-ab[None, :]))/4
    pt = rho.reshape(2, 2, 2, 2).transpose(0, 3, 2, 1).reshape(4, 4)
    return np.linalg.eigvalsh(pt)


if __name__ == "__main__":
    verify_tensors()
    for m, coef in enumerate(POLYNOMIALS):
        assert positive_roots(coef) == 1
        y = brentq(lambda x: abs(transfer(m, x))-1, .5, 4.)
        assert abs(np.polynomial.polynomial.polyval(1/y**2, coef)) < 1e-9
        print(f"|m|={m} cutoff y={y:.10f}, |Z(2)|={abs(transfer(m, 2)):.9f}")
    # Narrow, strictly supported band, unequal amplitudes, delay and spectral tilt.
    y, weights = np.polynomial.legendre.leggauss(64)
    weights /= 2
    frequencies = 2 + .02*y
    f1 = np.full_like(y, .18)
    f2 = .25*(1+.3*y)*np.exp(.41j*frequencies)
    n1, n2 = weights @ abs(f1)**2, weights @ abs(f2)**2
    for m in range(3):
        z = transfer(m, frequencies)
        bilinear = weights @ (np.real(f1.conj()*f2)*z)
        overlap = weights @ (f1.conj()*f2*z.imag)
        actual = direct_pt(n1, n2, overlap, bilinear.real)
        invariant = direct_pt(n1, n2, overlap.real, bilinear.real)
        np.testing.assert_allclose(actual, invariant, atol=1e-14)
        score = (np.sin(bilinear.real/2)**2 + np.sinh(overlap.real/2)**2
                 - np.sinh(n1/2)*np.sinh(n2/2))
        assert (actual[0]<0) == (score>0) == (m == 0)
        print(f"|m|={m} unequal delayed band: min PT={actual[0]:.9g}")
