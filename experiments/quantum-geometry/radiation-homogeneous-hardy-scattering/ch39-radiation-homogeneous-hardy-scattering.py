"""Finite Fourier diagnostics for homogeneous Hardy reciprocal scattering."""

import argparse
from fractions import Fraction
from hashlib import sha256
from pathlib import Path

import numpy as np


def verify_canonical_and_reciprocal():
    Q = Fraction
    for length in (Q(1), Q(3, 2), Q(7)):
        for coefficient in (Q(1, 3), Q(4, 5)):
            for conserved in (Q(2), Q(1, 7)):
                R, a, adot = Q(4), Q(3), Q(2)
                exp_u = conserved * R / a
                raw = adot / a * (R + coefficient * a*a*exp_u/R)
                assert length * (raw - R*adot/a) == length*coefficient*conserved*adot
                V = length*coefficient*conserved
                b = 1/(1+V)
                assert b*(1+V) == 1
    # Finite matrix check of the bounded projected residual algebra.
    rng = np.random.default_rng(528)
    matrix = rng.normal(size=(5, 5))
    V = matrix.T @ matrix
    C = np.eye(5) + V
    b = np.linalg.inv(C)
    P = np.diag([1., 1., 0., 0., 0.])
    B = P @ b @ P
    np.testing.assert_allclose(P @ C - B @ C @ C,
                               P @ b @ (np.eye(5)-P) @ C @ C, atol=2e-13)


def verify_cayley():
    from math import pi, log, sqrt
    for x in (-10., -2., 0., 1., 20.):
        z = (x+1j)/(x-1j)
        assert abs(abs(z)-1) < 1e-14
        assert abs(-1j*(1+z)/(1-z)-x) < 1e-12
        assert abs(abs(1/(sqrt(pi)*(x-1j)))**2-1/(pi*(1+x*x))) < 1e-14
    for lam in (0.1, 0.4, 0.8, 0.999):
        Y = log((1-lam)/(2*lam))
        theta = 2*np.arctan2(1, Y)
        assert 0 < theta < 2*np.pi
        assert abs(1/(1+2*np.exp(1/np.tan(theta/2)))-lam) < 1e-12


def verify_comparison():
    # A compact C-infinity bump; the analytic comparison is on the real line.
    # This finite grid is much larger than its support. hbar=nu=1.
    size = 2**16
    width = 20.
    dx = width / size
    Y = -width/2 + np.arange(size)*dx
    mask = np.abs(Y) < 1
    f = np.zeros(size)
    f[mask] = np.exp(-1/(1-Y[mask]**2))
    f /= np.sqrt(dx*np.sum(f*f))
    V = np.exp(Y)
    momentum = 2*np.pi*np.fft.fftfreq(size,dx)
    old_leakage = float("inf")
    old_error = float("inf")
    for T in (8,16,32,64,128,256,512,1024):
        state = f*np.exp(-1j*T*V)
        probability = dx/size * np.abs(np.fft.fft(state))**2
        assert abs(float(np.sum(probability))-1)<1e-13
        leakage = float(np.sum(probability[momentum >= 0]))
        error = 0.
        for s in (0.2,0.7,1.):
            result = np.sum(probability*np.exp(1j*s*momentum/T))
            target = dx*np.sum(f*f*np.exp(-1j*s*V))
            error = max(error,abs(result-target))
        print(f"T={T:3d}: positive-frequency probability={leakage:.4e}, "
              f"ballistic characteristic error={error:.4e}")
        assert leakage < old_leakage
        assert error < old_error
        old_leakage, old_error = leakage, error
    assert old_leakage < 1e-15
    assert old_error < 2e-4


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source",type=Path,
        default=Path(__file__).resolve().parent.parent /
                "radiation-homogeneous-areal-boundary/README.md")
    args=parser.parse_args()
    assert sha256(args.source.read_bytes()).hexdigest()==(
        "9c98af8135d967bbb9b22c389ceedcc94b6fead5d0ba99863d69719818c10cf2"
    )
    verify_canonical_and_reciprocal()
    verify_cayley()
    print("Pinned source, canonical identity, reciprocal residual and Cayley checks passed.")
    verify_comparison()
    print("All finite Fourier diagnostics passed.")


if __name__=="__main__":
    main()
