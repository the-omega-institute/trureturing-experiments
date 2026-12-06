"""One four-port interferometer for correlated random phases and coherent tags."""

from math import ceil, exp, log, pi, sqrt
import numpy as np


W = np.exp(2j*pi/3)
ORDER = np.arange(3)
PORTS = np.array([[1, 1, 1, 1], [-3, 1, 1, 1],
                  [0, 1, W, W**2], [0, 1, W**2, W]], complex).T
PORTS /= np.linalg.norm(PORTS, axis=0)
SCORES = np.array([0, 12, -1, 3])


def coherent_density(load):
    amplitudes = sqrt(load)*np.array([0, 1, W, W**2])
    overlaps = (amplitudes[:, None]*amplitudes[None, :].conj()
                - abs(amplitudes[:, None])**2/2 - abs(amplitudes[None, :])**2/2)
    return np.exp(overlaps)/4


def number_replay(load, cutoff=32):
    amplitudes = sqrt(load)*np.array([0, 1, W, W**2])
    joint = np.empty((4, cutoff), complex)
    joint[:, 0] = np.exp(-abs(amplitudes)**2/2)/2
    for n in range(1, cutoff):
        joint[:, n] = joint[:, n-1]*amplitudes/sqrt(n)
    return np.sum(abs(PORTS.conj().T @ joint)**2, axis=1)


def measurement(load):
    rho = coherent_density(load)
    probabilities = np.diag(PORTS.conj().T @ rho @ PORTS).real
    np.testing.assert_allclose(number_replay(load), probabilities, atol=2e-14)
    p1 = (1+2*(W.conjugate()*np.exp(load*(W-1))).real)/3
    predicted = 0.75*(-6*np.expm1(-load/2)-4*p1)
    score = SCORES @ probabilities
    assert abs(score-predicted) < 3e-14
    return probabilities, score


if __name__ == "__main__":
    np.testing.assert_allclose(PORTS.conj().T @ PORTS, np.eye(4), atol=2e-15)
    for load in (0, 0.01, 0.18, 0.5, 2):
        probabilities, score = measurement(load)
        print(f"lambda={load:g}  ports={probabilities.round(8)}  S={score:.9f}")
    # A grid is a numerical control for the separate universal phase inequality.
    angles = np.exp(2j*pi*np.arange(19)/19)
    a, b, c = np.meshgrid(angles, angles, angles)
    rays = np.stack([np.ones(a.size), a.ravel(), b.ravel(), c.ravel()])/2
    classical = SCORES @ abs(PORTS.conj().T @ rays)**2
    assert min(classical) > -3e-14
    score = measurement(.18)[1]
    assert score < -0.0638
    n = ceil(2*13**2*log(20)/score**2)
    print(f"score total-variation budget={-score/13:.8f}  two-error 5% trials={n}")
