"""Replay finite-degree sign concentration and quantitative deficit bounds."""

import argparse
import hashlib
import math
from pathlib import Path

import numpy as np


def check_sign_profile(m):
    theta = np.pi / (m + 1)
    coefficient = np.sin(np.arange(1, m + 1) * theta)
    assert np.all(coefficient > 0)
    # Endpoint Dirichlet adjacency eigenvector.
    extended = np.pad(coefficient, (1, 1))
    np.testing.assert_allclose(
        extended[:-2] + extended[2:],
        2 * np.cos(theta) * coefficient,
        rtol=1e-11, atol=1e-14,
    )
    assert abs(np.dot(coefficient[:-1], coefficient[1:]) -
               np.cos(theta) * np.dot(coefficient, coefficient)) < 1e-12 * m
    assert (1 - np.cos(theta)) * np.sum(coefficient)**2 > 0


def kernel_plateau(m):
    k = math.ceil(4 * math.log(m) / math.log(math.log(m)))
    n = m // k
    assert k * (n - 1) <= m
    assert n > 10
    mu = 2 / n
    # On the sign arc, Fejer squared modulus is at least 1-1/k^2.
    tail_bound = (2 / k)**k
    assert tail_bound <= m**-2
    beta = min(1 - mu / (1 - mu), 1 - m**-2 / (1 - mu))
    assert beta > 0

    # The complementary binomial probability at the arc boundary.
    x = np.pi/(m+1)
    t = (np.sinc(n*x/(2*np.pi))/np.sinc(x/(2*np.pi)))**2
    error = 1-t
    assert error <= 1/k**2
    deficiency = sum(math.comb(k, j)*t**j*error**(k-j)
                     for j in range((k+1)//2))
    assert deficiency <= tail_bound
    plateau = 1-deficiency
    return k, n, tail_bound, beta, plateau


def check_interpolation_certificate():
    # Constants sufficient in the proof for a chosen high-set measure
    # s>=1/(10(1+M)) and R=16*pi*(1+M). The factorial upper bound
    # for the remainder is checked in log arithmetic.
    for M in (1, 2, 5, 10, 25):
        s = 1 / (10*(1+M))
        R = 16*math.pi*(1+M)
        degree = math.ceil(256 * (1+M))
        log_remainder = (math.log(2) + degree*math.log(R+1)
                         - math.lgamma(degree+1))
        assert log_remainder < -math.log(4)
        log_amplification = ((degree-1)*math.log(4*degree*(R+1)/s)
                             -math.lgamma(degree))
        bound = degree*math.log(10000*(1+M)**2)
        assert log_amplification < bound
        print(f"M={M:2d}, interpolation nodes={degree}, "
              f"log remainder upper={log_remainder:.2f}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path,
        default=Path(__file__).resolve().parent.parent /
                "radiation-two-harmonic-polynomial-spectrum/README.md")
    args=parser.parse_args()
    assert hashlib.sha256(args.source.read_bytes()).hexdigest()==(
        "ff20ab8288155faf75b6cf166c8bce3bb134052b1df0e54a24cc78842586895e"
    )
    for m in (2, 3, 16, 64, 512, 4096):
        check_sign_profile(m)
    print("Sign-concentrated profile adjacency checks passed.")
    for m in (512, 1024, 2048, 4096, 8192):
        k,n,tail,beta,plateau=kernel_plateau(m)
        print(f"m={m:5d}, k={k}, n={n}, normalized tail bound={tail:.4e}, "
              f"certified beta={beta:.8f}, sampled plateau={plateau:.8f}")
    check_interpolation_certificate()
    print("All degree-exponent diagnostics passed.")


if __name__=="__main__":
    main()
