"""A reversible nine-level realization of the finite two-polarization delay table."""

from math import pi, sqrt
import numpy as np


S = (1, 7, 9, 10, 12, 16, 26, 33, 34)
PERIOD = 37
PEAK = 31
ALPHA = .0026768485
I = np.eye(len(S))


def difference_modes():
    # The quartic residues realize two independent axes for every nonzero gap.
    assert sorted({pow(j, 4, PERIOD) for j in range(1, PERIOD)}) == list(S)
    dc = 1/sqrt(2*PERIOD)
    x = np.zeros((2, len(S), len(S)), complex)
    x[0, 0, 0], x[0, 1, 1] = dc, -dc
    x[1, 2, 2], x[1, 3, 3] = dc, -dc
    for k in range(1, PERIOD//2+1):
        edges = [(i, j) for i in range(len(S)) for j in range(len(S))
                 if (S[i]-S[j]) % PERIOD == k]
        assert len(edges) == 2
        for channel, (i, j) in enumerate(edges):
            x[channel, i, j] = x[channel, j, i] = 1/sqrt(PERIOD)
    return x


def replay(alpha):
    generators = difference_modes()
    np.testing.assert_allclose(np.trace(generators, axis1=1, axis2=2), 0, atol=2e-15)
    np.testing.assert_allclose(generators.reshape(2, -1).conj() @ generators.reshape(2, -1).T,
                               np.eye(2), atol=2e-15)
    unitary = np.diag(np.exp(2j*pi*np.array(S)/PERIOD))
    shift = np.linalg.matrix_power(unitary, PEAK)
    writes = np.array([[(I+sign*x)/len(S) for sign in (1,-1)] for x in generators])
    effects = (I+len(S)*alpha*(shift @ generators @ shift.conj().T))/2
    assert np.linalg.eigvalsh(writes).min() >= -2e-15
    assert np.linalg.eigvalsh(effects).min() >= -2e-15
    assert np.linalg.eigvalsh(I-effects).min() >= -2e-15
    np.testing.assert_allclose(np.trace(writes, axis1=2, axis2=3), 1, atol=2e-15)
    table = []
    for n in range(69):
        probs = np.einsum("iab,jsba->ijs", effects, writes).real
        diff = probs[:, :, 0]-probs[:, :, 1]
        target = (alpha if n % PERIOD == PEAK else 0.) * np.eye(2)
        np.testing.assert_allclose(diff, target, atol=2e-14, rtol=0)
        np.testing.assert_allclose(probs[:, :, 0], .5+target/2, atol=2e-14, rtol=0)
        np.testing.assert_allclose(probs[:, :, 1], .5-target/2, atol=2e-14, rtol=0)
        table.append(diff)
        writes = unitary @ writes @ unitary.conj().T
    hankel = np.block([[table[i+j] for j in range(32)] for i in range(32)])
    np.testing.assert_allclose(np.linalg.svd(hankel, compute_uv=False), abs(alpha),
                               atol=5e-14, rtol=0)
    orbit = []
    advancing = generators.copy()
    for _ in range(PERIOD):
        orbit.extend(advancing.reshape(2, -1))
        advancing = unitary @ advancing @ unitary.conj().T
    np.testing.assert_allclose(np.array(orbit).conj() @ np.array(orbit).T, np.eye(74),
                               atol=2e-14, rtol=0)
    # Only negative delays can occupy the top-right corner of the extended witness.
    times = np.add.outer(np.arange(-6, 32), np.arange(37, -1, -1))
    rows, cols = np.where(times < 0)
    assert (rows < 6).all() and (cols >= 32).all()
    assert np.array_equal(times == PEAK, np.eye(38, dtype=bool))
    precision = alpha**2/(76*(12+abs(alpha)))
    print(f"alpha={alpha:.10g}, Hankel rank={np.linalg.matrix_rank(hankel, tol=1e-12)}, "
          f"diagonal contrast at n=31, 63, 68: {table[31][0,0]:.10g}, "
          f"{table[63][0,0]:.2g}, {table[68][0,0]:.10g}; "
          f"unitary exclusion tolerance < {precision:.6g}")


if __name__ == "__main__":
    replay(ALPHA)
    replay(1/9)
