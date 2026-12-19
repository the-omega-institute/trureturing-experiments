"""Finite-cutoff diagnostics for the two displaced ultraviolet regimes."""

import argparse
import hashlib
import runpy
from pathlib import Path

import numpy as np


BASELINE_PIN = "9b6a71deafd434ddff386aae931b082da9e6a8ee43b1f8e744eec61a832b929e"


def backgrounds(x):
    zeros = np.zeros_like(x)
    q = -0.3
    return {
        "nonconstant": (0.7 * np.cos(x), 0.5 * np.sin(2*x),
                        -0.7 * np.sin(x), np.cos(2*x)),
        "constant": (q + zeros, 0.6 + zeros, zeros, zeros),
        "exceptional": (q + zeros, (2/3)*(1-np.exp(q)) + zeros, zeros, zeros),
    }


def background_rows(x):
    rows = {}
    for name, (q, s, qx, sx) in backgrounds(x).items():
        u = s * np.exp(-q)
        L = 2*qx/3 - np.exp(-q)*(sx-s*qx)
        D = 2/3 - np.exp(-q)*(2/3-s)
        rows[name] = (q, s, qx, sx, u, L, D)
    return rows


def limiting_energy(energy_function, name, lam, order):
    A = 9 / (8*np.sqrt(3)*np.pi)
    nodes, weights = np.polynomial.hermite.hermgauss(order)
    x = np.arange(2048)*2*np.pi/2048
    q, _, _, _, u, L, D = background_rows(x)[name]
    if name == "exceptional":
        gamma = 2/3 * (1 + np.exp(-q[0]))
        arg_scale = np.exp(q[0]-u[0])*gamma*A*lam/np.sqrt(2)
        integral = np.sum(weights[:, None]*weights[None, :]
                          *energy_function(2*arg_scale*nodes[:, None]*nodes[None, :]))/np.pi
        return np.exp(q[0]) + np.exp(u[0]-q[0])*integral
    arguments = np.exp(q-u)[:, None] * (
        L[:, None] + np.sqrt(A*lam)*D[:, None]*nodes[None, :])
    mean_energy = energy_function(arguments) @ weights / np.sqrt(np.pi)
    return np.mean(np.exp(q) + np.exp(u-q)*mean_energy)


def sample(energy_function, N, lam, name, samples, seed, grid_factor=8):
    h = lam * N**(-3.0 if name == "exceptional" else -4.0)
    grid = grid_factor*N
    x = 2*np.pi*np.arange(grid)/grid
    q0,s0,q0x,s0x,u0,L0,D = background_rows(x)[name]
    if name == "exceptional":
        assert np.max(np.abs(D)) < 1e-14
        assert np.max(np.abs(L0)) < 1e-14
    else:
        assert np.max(np.abs(D)) > 0.05

    rng = np.random.default_rng(seed)
    omega_root = np.sqrt(np.arange(1,N+1)/np.sqrt(3))
    output = []
    slope_errors = []
    for start in range(0,samples,16):
        count = min(16,samples-start)
        qc = rng.normal(size=(count,2,N))*np.sqrt(h)/omega_root
        pc = rng.normal(size=(count,2,N))*np.sqrt(h)*omega_root
        f = 1.5*pc-2*qc
        ell = 2*qc/3

        def interpolate(coefficients):
            spectrum = np.zeros((count,grid//2+1),complex)
            spectrum[:,1:N+1] = (coefficients[:,0]-1j*coefficients[:,1])*grid/(2*np.sqrt(np.pi))
            return (np.fft.irfft(spectrum,n=grid,axis=1),
                    np.fft.irfft(spectrum*(1j*np.arange(grid//2+1)),n=grid,axis=1))

        f,fx = interpolate(f)
        ell,ellx = interpolate(ell)
        q = q0+f
        s = s0+2*f/3-ell
        qx = q0x+fx
        sx = s0x+2*fx/3-ellx
        u = s*np.exp(-q)
        L = 2*qx/3 - np.exp(-q)*(sx-s*qx)
        stable = (2*q0x/3 + 2*fx/3
                  + np.exp(-q0-f)*((s0+2*f/3-ell)*(q0x+fx)-s0x-2*fx/3+ellx))
        np.testing.assert_allclose(L,stable,atol=2e-12,rtol=2e-12)
        if name == "exceptional":
            gamma = 2/3*(1+np.exp(-q0))
            identity = -2*np.expm1(-f)*fx/3 + np.exp(-q0-f)*((2*f/3-ell)*fx+ellx)
            np.testing.assert_allclose(identity,L,atol=2e-12,rtol=2e-12)
            leading = gamma*f*fx
        else:
            leading = L0+D*fx
        slope_errors.extend(np.mean(np.abs(L-leading),axis=1))
        output.extend(np.mean(np.exp(q)+np.exp(u-q)*energy_function(np.exp(q-u)*L),axis=1))
    return np.array(output),np.array(slope_errors)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--baseline",type=Path,
                        default=Path(__file__).resolve().parent.parent/
                                "radiation-areal-double-scaling/ch39-radiation-areal-double-scaling.py")
    args=parser.parse_args()
    assert hashlib.sha256(args.baseline.read_bytes()).hexdigest()==BASELINE_PIN
    baseline = runpy.run_path(str(args.baseline))
    baseline["verify_exact_algebra"]()
    baseline["verify_constitutive"]()
    energy = baseline["constitutive_energy"]

    for name, lam in (("nonconstant",64.),("constant",64.),("exceptional",16.)):
        target=limiting_energy(energy,name,lam,128)
        refine=limiting_energy(energy,name,lam,160)
        assert abs(target-refine)<0.005
        classical=limiting_energy(energy,name,0.,128)
        assert target>classical+0.01
        print(f"{name}: classical={classical:.8f}, critical={target:.8f}")
        previous_error = float("inf")
        for N in (128,512,2048):
            values, errors = sample(energy,N,lam,name,192,12886+N)
            med = float(np.median(values))
            err = float(np.median(errors))
            print(f"  N={N:4d}, median={med:.8f}, slope L1 residual={err:.8f}")
            assert err<previous_error
            previous_error=err
            if N==2048:
                assert abs(med-target)<0.06*target
                assert err<0.2

        low,_=sample(energy,512,lam/100,name,192,8201)
        assert abs(float(np.median(low))-classical)<0.06*classical
        coarse,_=sample(energy,512,lam,name,12,1118,8)
        fine,_=sample(energy,512,lam,name,12,1118,16)
        assert np.max(np.abs(coarse-fine))<0.02
    print("All displaced scaling diagnostics passed.")


if __name__=="__main__":
    main()
