"""Finite replay of common-shift derivative and smoothed finite-band estimates."""
import numpy as np
from scipy.integrate import solve_ivp


def coefficients(weights):
    size = len(weights)
    A = np.diag(weights**2 * 0.4).astype(complex)
    for j in range(size-1):
        coupling = (0.2 + 0.1j) * min(weights[j], weights[j+1])**2
        A[j,j+1] = coupling
        A[j+1,j] = coupling.conjugate()
    return A, np.diag(weights**2)


def propagate(A, D, shift, start, end, vector):
    def rhs(time, state):
        return (-1j*(A + time*D)-shift*D) @ state
    result = solve_ivp(rhs, (start,end), vector, rtol=1e-10, atol=1e-12)
    assert result.success
    return result.y[:,-1]


def test_fixture():
    # Banded quotient model, with one weight per index. The inequalities
    # use bounded occupation transfers and polynomial matrix growth.
    sizes = [18, 30, 42]
    start, end = 0.1, 0.3
    shift = 0.04
    rng = np.random.default_rng(43)
    size = 48
    weights = np.arange(1,size+1, dtype=float)
    A,D = coefficients(weights)
    psi = np.zeros(size, dtype=complex)
    phi = psi.copy()
    psi[:4] = rng.normal(size=4)+1j*rng.normal(size=4)
    phi[:4] = rng.normal(size=4)+1j*rng.normal(size=4)
    psi /= np.linalg.norm(psi)
    phi /= np.linalg.norm(phi)
    full = propagate(A,D,shift,start,end,psi)
    for cutoff in sizes:
        local_A = A[:cutoff,:cutoff]
        local_D = D[:cutoff,:cutoff]
        p = psi[:cutoff]
        shifted = propagate(local_A,local_D,shift,start,end,p)
        unshifted = propagate(local_A,local_D,0,start,end,p)
        norm_gap = np.linalg.norm(shifted-unshifted)
        assert norm_gap <= shift*(end-start)*cutoff**2 + 1e-9
        small = 1e-7
        nearby = propagate(local_A,local_D,shift+small,start,end,p)
        derivative = np.vdot(phi[:cutoff],nearby-shifted)/small
        terminal_A = local_A+(end-1j*shift)*local_D
        source_A = local_A+(start-1j*shift)*local_D
        expected = -np.vdot(terminal_A.conj().T @ phi[:cutoff],shifted)
        expected += np.vdot(phi[:cutoff],propagate(local_A,local_D,shift,start,end,source_A @ p))
        assert abs(derivative-expected) < 1e-4
        assert abs(expected) <= (
            np.linalg.norm(terminal_A.conj().T @ phi[:cutoff])
            + np.linalg.norm(source_A @ p)
        ) + 1e-9

        fraction = weights/cutoff
        smooth = np.clip(2-3*fraction,0,1)
        # The piecewise linear numerical multiplier is sufficient for
        # the discrete commutator fixture.
        comm = (smooth[:,None]-smooth[None,:])*A
        normalized = comm/(weights[:,None]*weights[None,:])
        assert np.linalg.norm(normalized,ord=2) <= 3/cutoff
        truncated = np.r_[shifted,np.zeros(size-cutoff)]
        assert np.linalg.norm(smooth*full-truncated) <= (
            np.linalg.norm(normalized,ord=2)/(np.sqrt(2)*shift)+1e-8
        )
        print("cutoff",cutoff,"weighted commutator",np.linalg.norm(normalized,ord=2),
              "cutoff localization discrepancy",np.linalg.norm(smooth*full-truncated))


if __name__ == "__main__":
    test_fixture()
