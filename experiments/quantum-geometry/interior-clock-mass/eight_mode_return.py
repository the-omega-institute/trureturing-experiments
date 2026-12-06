"""Replay a binary eight-mode calibration and its uniform port-error envelope (NumPy)."""

from math import acos, ceil, log, sqrt

import numpy as np


def port_bound(p):
    radius = max(0.0, 4 * sqrt(p) - 3)
    return sqrt(max(0.0, 1 - radius**2))


def phases_for_return(p):
    if p > 9 / 16:
        angle = acos(4 * sqrt(p) - 3)
        return np.array([angle, -angle] + [0] * 6)
    angle = acos(8 * sqrt(p) / 6)
    return np.array([0, np.pi] + [angle, -angle] * 3)


def trace_distance(gram, weights):
    amplitudes = np.sqrt(weights)
    difference = np.outer(amplitudes, amplitudes) * (gram - 1)
    return np.sum(np.abs(np.linalg.eigvalsh(difference))) / 2


def main():
    flat = np.full(8, 1 / 8)
    pair = np.array([0.5, 0.5] + [0] * 6)
    for p in [*np.linspace(0, 1, 65), 0.999, 0.999999]:
        phases = np.exp(1j * phases_for_return(p))
        gram = np.outer(phases, phases.conj())
        np.testing.assert_allclose((flat @ gram @ flat).real, p, atol=1e-14)
        np.testing.assert_allclose(trace_distance(gram, pair), port_bound(p), atol=1e-12)

    s = 3 / 8
    pinching = s * np.ones((8, 8)) + (1 - s) * np.eye(8)
    p = flat @ pinching @ flat
    assert p == 29 / 64
    np.testing.assert_allclose(trace_distance(pinching, flat), 35 / 64)
    print(f"retention {s}: return={p}, pinching port error={35 / 64}, maximum={port_bound(p)}")

    rng = np.random.default_rng(1288)
    for strength in [0.01, 0.1, 0.5, 2]:
        records = rng.normal(size=(8, 3)) + 1j * rng.normal(size=(8, 3))
        records *= strength
        records[:, 0] += 1
        records /= np.linalg.norm(records, axis=1, keepdims=True)
        gram = records @ records.conj().T
        p = (flat @ gram @ flat).real
        for weights in rng.dirichlet(np.ones(8), size=64):
            assert trace_distance(gram, weights) <= port_bound(p) + 1e-12
    print("67 diagonal gates attain the envelope; 256 trace distances with hidden records satisfy it")

    confidence_tail = 0.05
    tolerance = 0.05
    required_p = ((3 + sqrt(1 - tolerance**2)) / 4)**2
    trials = ceil(log(confidence_tail) / log(required_p))
    assert port_bound(confidence_tail**(1/trials)) <= tolerance
    assert port_bound(confidence_tail**(1/(trials-1))) > tolerance
    print(f"all-return design, 95% one-sided: n={trials}, lower p={confidence_tail**(1/trials):.9f}")


if __name__ == "__main__":
    main()
