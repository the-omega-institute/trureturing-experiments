"""Squeezed Gaussian construction for the reciprocal areal spectral ceiling."""

import argparse
import hashlib
import runpy
from pathlib import Path

import numpy as np


BASELINE_PIN = "9b6a71deafd434ddff386aae931b082da9e6a8ee43b1f8e744eec61a832b929e"


def sample(N, samples, rng, r, b, g, energy_function):
    grid = 8 * N
    log_N = np.log(N)
    scale = N * log_N**0.25
    results = []
    sign_count = 0
    gaussian_averages = []
    for start in range(0, samples, 16):
        count = min(16, samples - start)
        q_coefficients = rng.normal(size=(count, 2, N)) * np.sqrt(g / N)
        p_coefficients = rng.normal(size=(count, 2, N)) * np.sqrt(N / g)

        def interpolate(coefficients):
            spectrum = np.zeros((count, grid // 2 + 1), complex)
            spectrum[:, 1:N+1] = (coefficients[:, 0] - 1j * coefficients[:, 1]) * grid / (2*np.sqrt(np.pi))
            field = np.fft.irfft(spectrum, n=grid, axis=1)
            derivative = np.fft.irfft(spectrum*(1j*np.arange(grid//2+1)), n=grid, axis=1)
            return field, derivative

        f, fx = interpolate(q_coefficients)
        p, px = interpolate(p_coefficients)
        momentum = p - b*N*np.sqrt(log_N)
        q = np.log(r*scale) + f
        R = np.exp(q)
        u = momentum/R
        L = 2*fx/3 - (px-momentum*fx)/R

        # Exact symbol and absolute-slope lower bound. The selected fixtures
        # have negative momentum throughout the evaluation grid.
        sign = np.max(momentum, axis=1) <= 0
        sign_count += int(np.sum(sign))
        assert np.all(sign)
        energy = np.mean(R + np.exp(u-q)*energy_function(np.exp(q-u)*L), axis=1)
        lower = np.mean(R+np.abs(L),axis=1)
        np.testing.assert_array_less(lower-1e-10,energy)
        np.testing.assert_array_less(energy,lower + np.mean(np.exp(-q),axis=1)+1e-10)
        results.extend(energy/scale)
        gaussian_averages.extend(zip(np.mean(np.exp(f),axis=1),
                                     np.mean(np.exp(-f)*np.abs(fx/N),axis=1)))
    return np.array(results), sign_count, np.array(gaussian_averages)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--baseline",type=Path,
        default=Path(__file__).resolve().parent.parent/
                "radiation-areal-double-scaling/ch39-radiation-areal-double-scaling.py")
    args=parser.parse_args()
    assert hashlib.sha256(args.baseline.read_bytes()).hexdigest()==BASELINE_PIN
    baseline=runpy.run_path(str(args.baseline))
    baseline["verify_constitutive"]()
    energy=baseline["constitutive_energy"]
    # hbar=g=1, M²=1/3, Hubble=a=R*=m*=1.
    g=1.
    A=g/np.pi
    b=3.5
    assert b>4/np.sqrt(g*np.pi)
    r=np.sqrt(b*np.sqrt(2*A/(3*np.pi)))
    exp_mean=np.exp(A/2)
    abs_slope_mean=exp_mean*np.sqrt(2*A/(3*np.pi))
    target=exp_mean*r+abs_slope_mean*b/r
    print(f"r={r:.8f}; limiting H/(2*pi*S_N)={target:.8f}")
    rng=np.random.default_rng(83215)
    for N in (128,512,2048,8192):
        results,count,averages=sample(N,128,rng,r,b,g,energy)
        median=np.median(results)
        reciprocal_mean=np.mean(1/(results+1/(2*np.pi*N*np.log(N)**0.25)))/(2*np.pi)
        print(f"N={N:4d} median={median:.8f}; sign={count}/128; "
              f"mean scaled reciprocal={reciprocal_mean:.8f}")
        if N==8192:
            assert abs(median-target)<0.08*target
            assert abs(float(np.mean(averages[:,0]))-exp_mean)<0.03
            assert abs(float(np.mean(averages[:,1]))-abs_slope_mean)<0.01
            assert abs(reciprocal_mean-1/(2*np.pi*target))<0.1/(2*np.pi*target)
    print("Squeezed construction diagnostics passed.")


if __name__=="__main__":
    main()
