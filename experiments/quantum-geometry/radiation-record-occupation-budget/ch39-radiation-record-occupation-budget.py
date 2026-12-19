"""Replay the finite weighted Duhamel estimate using diagonal analytic paths."""

from cmath import exp
from math import expm1, isclose, sqrt


def verify(weights, source, terminal, shift, start, stop):
    elapsed = stop - start
    phase = (stop**2 - start**2) / 2
    overlap = 0j
    budget = 0.0
    damping = 0.0
    for weight, initial, final in zip(weights, source, terminal, strict=True):
        frequency = weight**2
        amplitude_loss = -expm1(-shift * elapsed * frequency)
        overlap += final.conjugate() * initial * exp(-1j * phase * frequency) * amplitude_loss
        budget += elapsed * frequency * abs(final)**2
        damping += abs(initial)**2 * -expm1(-2 * shift * elapsed * frequency)
    input_norm_squared = sum(abs(initial)**2 for initial in source)
    bound = shift * input_norm_squared * budget / 2
    assert damping <= input_norm_squared * (1 + 1e-14)
    assert abs(overlap)**2 <= bound * (1 + 1e-14)
    return abs(overlap), budget


def main():
    start, stop = 1.0, 2.0
    for cutoff in (16, 64, 256, 1024):
        weight = int(sqrt(cutoff))
        shift = 1 / cutoff
        loss, budget = verify((weight,), (1.0,), (1.0,), shift, start, stop)
        assert budget == cutoff
        assert isclose(loss, -expm1(-1), rel_tol=1e-14)
        verify(
            (1, weight, cutoff),
            (1 / sqrt(2), 1j / 2, 1 / 2),
            (1 / sqrt(2), -1j / 2, 1 / 2),
            shift,
            start,
            stop,
        )
        print(f"cutoff {cutoff:4d}  single-occupation budget {budget:6.0f}  loss {loss:.9f}")
    print("Finite weighted Duhamel bound passed in eight cases.")


if __name__ == "__main__":
    main()
