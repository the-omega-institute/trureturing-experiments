"""Inclusive shell/clock analyzer probabilities at four exterior hold intervals."""

from math import sqrt

import numpy as np


X = np.array([[0, 1], [1, 0]])
Y = np.array([[0, -1j], [1j, 0]])
Z = np.diag([1, -1])


def analyzer(columns, axis):
    # Give every orthogonal output the predetermined positive outcome.
    return np.eye(8) + columns @ (axis - np.eye(2)) @ columns.conj().T


def joint_counts(rho, a, b):
    # rho is indexed by shell, clock, shell, clock.
    outcomes = []
    for h in (1, -1):
        for k in (1, -1):
            ea = (np.eye(8)+h*a)/2
            eb = (np.eye(8)+k*b)/2
            outcomes.append(np.einsum('iajb,ji,ba', rho, ea, eb).real)
    assert min(outcomes) > -1e-12
    np.testing.assert_allclose(sum(outcomes), 1)
    return np.dot([1,-1,-1,1], outcomes)


def main():
    j = np.arange(8)
    weights = np.array([9]+[1]*7)/16
    markers = np.sqrt(weights)*np.exp(-1j*np.pi*np.outer(j,j))
    psi = markers/sqrt(8)
    base = np.einsum('ia,jb->iajb', psi, psi.conj())
    parity = (-1)**j
    shell_basis = np.column_stack([np.ones(8),parity])/sqrt(8)
    alpha, beta = markers[:2]
    overlap = np.vdot(alpha,beta).real
    transverse = sqrt(1-overlap**2)
    clock_basis = np.column_stack([(alpha+beta)/sqrt(2*(1+overlap)), (alpha-beta)/sqrt(2*(1-overlap))])
    shell_axes = [analyzer(shell_basis,a) for a in [X,Y,Z]]
    clock_axes = [analyzer(clock_basis,a) for a in [X,Y,Z]]
    for lam in [0,0.25,0.5,0.75,1]:
        mask = np.where(parity[:,None]==parity[None,:],1,lam)
        rho = base*mask[:,None,:,None]
        tensor = np.array([[joint_counts(rho,a,b) for b in clock_axes] for a in shell_axes])
        np.testing.assert_allclose(tensor,np.diag([transverse,-lam*transverse,lam]),atol=1e-13)
        singular = np.linalg.svd(tensor,compute_uv=False)
        optimum = 2*np.linalg.norm(singular[:2])
        length = sqrt(transverse**2+lam**2)
        b0 = analyzer(clock_basis,(transverse*X+lam*Z)/length)
        b1 = analyzer(clock_basis,(transverse*X-lam*Z)/length)
        score = (joint_counts(rho,shell_axes[0],b0)+joint_counts(rho,shell_axes[0],b1)
                 +joint_counts(rho,shell_axes[2],b0)-joint_counts(rho,shell_axes[2],b1))
        np.testing.assert_allclose(score,optimum)
        a = np.einsum('iaja->ij',rho)
        pu,pv = np.diag(shell_basis.conj().T@a@shell_basis).real
        np.testing.assert_allclose(pu-pv,lam*overlap,atol=1e-13)
        pguess = (1+joint_counts(rho,shell_axes[0],clock_axes[0]))/2
        np.testing.assert_allclose(pguess,(1+transverse)/2)
        print(f"lambda={lam:4.2f}  parity accuracy={pguess:.9f}  p_u-p_v={pu-pv:.6f}  CHSH={score:.9f}")


if __name__ == "__main__":
    main()
