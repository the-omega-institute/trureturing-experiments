"""Check conjugated damping and exponential cutoff estimates on a finite band."""
import numpy as np
from scipy.linalg import expm


def evolution(weights, delta, duration):
    real = np.diag(0.2 * weights**2).astype(complex)
    for index in range(len(weights)-1):
        value = (0.2 + 0.1j) * weights[index]**2
        real[index,index+1] = value
        real[index+1,index] = value.conjugate()
    return -1j * real - delta*np.diag(weights**2)


def main():
    weights = np.arange(1,97, dtype=float)
    kappa = 0.05
    for delta in (0.025, 0.05, 0.1):
        duration = 0.25
        generator = evolution(weights, delta, duration)
        theta = kappa*delta
        conjugated = np.exp(theta*(weights[:,None]-weights[None,:]))*generator
        normalized = (conjugated+conjugated.conj().T)/(2*weights[:,None]*weights[None,:])
        assert np.linalg.eigvalsh(normalized).max() <= -0.5*delta
        full = expm(duration*generator)
        weight = np.exp(theta*weights)
        assert np.linalg.norm(weight[:,None]*full, ord=2) <= 2
        assert np.linalg.norm(full*weight[None,:], ord=2) <= 2
        for cutoff in (24,48,72):
            sliced = np.zeros_like(full)
            sliced[:cutoff,:cutoff] = expm(duration*generator[:cutoff,:cutoff])
            error = np.linalg.svd(sliced-full,compute_uv=False)
            assert error[0] <= 2*np.exp(-theta*cutoff/16)
            print("shift",delta,"cutoff",cutoff,"operator norm error",error[0])


if __name__ == "__main__":
    main()
