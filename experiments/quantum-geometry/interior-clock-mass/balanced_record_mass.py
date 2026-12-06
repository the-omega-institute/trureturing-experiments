"""Calibrate the binary preparation/mass model with two coherent clock projections."""

from itertools import combinations
from math import sqrt

import numpy as np

from radial_flux_mass import mass_slopes


def envelope(eta):
    return (3*eta + sqrt(eta*(8-7*eta))) / 4


def inverse(t):
    return (1+3*t-sqrt((1-t)*(1+7*t))) / 4


def main():
    identity = np.eye(8)
    # A nontrivial phase on every input mode tests phase-reference covariance.
    u = np.exp(1j*np.arange(8)**2 / 7) / sqrt(8)
    proj = np.outer(u, u.conj())
    tests = 0
    for subset in combinations(range(8), 4):
        signs = np.full(8, -1.)
        signs[list(subset)] = 1
        x = np.diag(signs)
        v = x @ u
        for eta in [0, 0.05, 0.33, 0.5, 0.95, 1]:
            a, b = 1-7*eta/8, eta/8
            root = sqrt(b)*identity + (sqrt(a)-sqrt(b))*proj
            omega = root @ root
            plus = root @ ((identity+x)/2) @ root
            minus = root @ ((identity-x)/2) @ root
            np.testing.assert_allclose(plus+minus, omega, atol=1e-14)
            for state in [plus, minus]:
                assert np.linalg.eigvalsh(state)[0] >= -1e-14
                np.testing.assert_allclose(np.trace(state), 0.5)
            corr = np.trace(x @ (plus-minus)).real
            np.testing.assert_allclose(corr, envelope(eta), atol=1e-14)
            np.testing.assert_allclose(inverse(corr) if corr < 1 else 1, eta, atol=1e-13)
            pu, pv = np.vdot(u, omega@u).real, np.vdot(v, omega@v).real
            obs = 1 - (sqrt(max(0, pu))-sqrt(max(0, pv)))**2
            np.testing.assert_allclose(obs, corr, atol=2e-8)
            tests += 1
    # Exact integer numerators for unphased eta=1/2. Both flags have denominator 256.
    z = 4*np.eye(8, dtype=int) + np.ones((8, 8), dtype=int)
    nums = z[:, :4] @ z[:, :4].T
    assert list(np.diag(nums)) == [28]*4+[4]*4
    assert np.trace(nums) == 128
    print(f"{tests} full ensembles checked; half-pinching P(match)=7/8, correlation=3/4")
    # A meter distinguishes the flags with disjoint outcomes and a biased event.
    meter = np.array([[0.25, 0.75, 0], [0, 0, 1.]])
    conditional = np.array([[7/8, 1/8], [1/8, 7/8]]) @ meter
    tv = sum(abs(conditional[0] - conditional[1])) / 2
    assert tv == 0.75
    for subset in ((), (0,), (1,), (2,), (0,1), (0,2), (1,2), (0,1,2)):
        event = np.isin(np.arange(3), subset)
        contrast = (conditional[0]-conditional[1]) @ event
        assert abs(contrast) <= tv

    # A nonsymmetric preparation outside the parametric family, including biased X.
    rng = np.random.default_rng(1320)
    for _ in range(120):
        flags = []
        for _flag in [-1, 1]:
            cols = rng.normal(size=(8, 2))+1j*rng.normal(size=(8, 2))
            rho = cols @ cols.conj().T
            flags.append(0.5*rho/np.trace(rho))
        omega = sum(flags)
        pu, pv = [np.vdot(w, omega@w).real for w in [u,v]]
        corr = np.trace(x @ (flags[1]-flags[0])).real
        assert abs(corr) <= 1-(sqrt(pu)-sqrt(pv))**2+1e-14
        means = [np.diag(flag).real for flag in flags]
        xmean = np.trace(x@omega).real
        pos = signs>0
        contrast = means[1][pos].sum()/np.diag(omega)[pos].real.sum() - means[1][~pos].sum()/np.diag(omega)[~pos].real.sum()
        np.testing.assert_allclose((1-xmean**2)*contrast,corr,atol=1e-14)
    early, late = mass_slopes(1, 2, 6, 10, 2048)
    print(f"half-pinching mass contrast ceilings per source strength: early={0.75*early:.10f}, late={0.75*late:.10f}")


if __name__ == "__main__":
    main()
