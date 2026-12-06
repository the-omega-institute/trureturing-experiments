"""Conserved current quadrupole, its TT rotation and separated-station response."""

from math import pi
import numpy as np
from tt_five_quadrupoles import basis, transfer


def rotated(e, p):
    # Column i acts on basis vector i as v -> v cross p.
    curl = np.cross(np.eye(3), p).T
    return (curl @ e + (curl @ e).T)/2


def stress(e, p, k):
    # Common factors -c² q F(p)/2 are suppressed; upper spacetime indices.
    t = np.zeros((4, 4), complex)
    t[0, 0] = p @ e @ p
    t[0, 1:] = t[1:, 0] = k*(e @ p)
    t[1:, 1:] = k*k*e
    return t


METRIC = np.diag([-1., 1., 1., 1.])


def exchange(t, u):
    trace = np.trace(METRIC @ t)
    return np.sum(t.conj()*(METRIC @ u @ METRIC)) - trace.conjugate()*np.trace(METRIC @ u)/2


def verify_compact_source():
    # An independent position-space source. Units c=ell=1, f=(1-|r|²)^6_+.
    e = (basis()[0]+basis()[1]+basis()[4])/np.sqrt(3)
    def current(point):
        t, r = point[0], point[1:]
        v = max(0., 1-r@r)
        gradient = -12*v**5*r
        hessian = 120*v**4*np.outer(r, r) - 12*v**5*np.eye(3)
        div_h = sum(rotated(e, hessian[:, j])[:, j] for j in range(3))
        tensor = np.zeros((4, 4))
        tensor[0, 1:] = tensor[1:, 0] = np.sin(t)*div_h/2
        tensor[1:, 1:] = -np.cos(t)*rotated(e, gradient)/2
        return tensor
    for point in (np.array([.3, .15, .42, -.2]), np.array([.7, .93, .05, .1]),
                  np.array([1., 1.2, 0., 0.])):
        h = 1e-5
        tensor = current(point)
        div = sum((current(point+h*unit)[j]-current(point-h*unit)[j])/(2*h)
                  for j, unit in enumerate(np.eye(4)))
        np.testing.assert_allclose(div, 0, atol=5e-8)
        np.testing.assert_allclose([tensor[0, 0], np.trace(METRIC @ tensor)], 0, atol=1e-14)


def verify_tensors():
    length = .37
    for p in (np.array([.6, -.9, 1.3]), np.array([-1.2, .4, .5])):
        norm = np.linalg.norm(p)
        n = p/norm
        v = np.cross(n, [1., 0., 0.])
        v /= np.linalg.norm(v)
        u = np.cross(v, n)
        for e in basis():
            magnetic = 1j*length*rotated(e, p)
            plus = u @ e @ u - v @ e @ v
            cross = 2*u @ e @ v
            np.testing.assert_allclose([u @ magnetic @ u - v @ magnetic @ v, 2*u @ magnetic @ v],
                                       [1j*length*norm*cross, -1j*length*norm*plus], atol=1e-14)
            for k in (.71, norm, 2.04):
                t = stress(magnetic, p, k)
                np.testing.assert_allclose(np.r_[-k, p] @ t, 0, atol=2e-14)
                np.testing.assert_allclose([t[0, 0], np.trace(METRIC @ t)], 0, atol=2e-14)
                for f in basis():
                    b = stress(1j*length*rotated(f, p), p, k)
                    difference = exchange(t, b) - (k*length)**2*exchange(stress(e,p,k), stress(f,p,k))
                    expected = length**2*(p@p-k*k)*(k**4*np.sum(e*f)-k*k*(e@p)@(f@p)/2)
                    np.testing.assert_allclose(difference, expected, atol=6e-14)


def stations(order):
    # Flat electric number spectrum across an illustrative ±1% band.
    x, w = np.polynomial.legendre.leggauss(order)
    w /= 2
    ratio = 1 + .01*x
    k0 = 2*pi*18740/299792458
    length = .1
    relative_number = (k0*length*ratio)**2
    z = transfer(2, 2*ratio)
    magnetic_number = w @ relative_number
    coherent_cross = w @ (relative_number*z)
    return np.array([2/k0, magnetic_number, coherent_cross.real, coherent_cross.imag,
                     coherent_cross.real/magnetic_number, coherent_cross.imag/magnetic_number])


if __name__ == "__main__":
    verify_compact_source()
    verify_tensors()
    result = stations(48)
    np.testing.assert_allclose(result, stations(24), rtol=2e-13, atol=0)
    print("Ward identities, TT rotation, and 150 magnetic-magnetic contractions passed")
    print(f"D={result[0]:.6f} m, NB/NE={result[1]:.10g}")
    print(f"Phi/NE={result[2]:.10g}, Re C/NE={result[3]:.10g}")
    print(f"Phi/NB={result[4]:.10f}, Re C/NB={result[5]:.10f}")
