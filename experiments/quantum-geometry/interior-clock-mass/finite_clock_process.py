"""Compare all clock histories of a fixed vacuum bath to repeated joint pinching."""
from cmath import exp
from itertools import product
from math import log, pi, sin, sqrt


LABELS = tuple((za/2, zb/2, za*zb/2) for za, zb in product((1, -1), repeat=2))


def record(history, angles, couplings):
    """Return coherent amplitudes and phase in the Schrödinger picture, starting in vacuum."""
    width = len(angles)
    rotations = [exp(-1j*angle) for angle in angles]
    amplitudes = [0j]*(width*len(LABELS[0]))
    phase = 0.0
    for label in history:
        for axis, strength in enumerate(LABELS[label]):
            for mode, (angle, rotation, coupling) in enumerate(zip(angles, rotations, couplings)):
                index = width*axis+mode
                load = strength*coupling  # branch-dependent force coupling divided by ω
                rotated = rotation*amplitudes[index]
                displacement = load*(rotation-1)
                phase += load**2*(angle-sin(angle))
                phase += (displacement*rotated.conjugate()).imag
                amplitudes[index] = rotated+displacement
    return amplitudes, phase


def influence(left, right):
    """Vacuum trace of the two complete conditional evolutions."""
    a, phase_a = left
    b, phase_b = right
    overlap_phase = sum((y.conjugate()*x).imag for x, y in zip(a, b))
    norm_squared = sum(abs(x-y)**2 for x, y in zip(a, b))
    return exp(-norm_squared/2 + 1j*(phase_a-phase_b+overlap_phase))


def main():
    horizon = 3
    retention = 3/8
    angles = [(2*j+1)*pi/horizon for j in range(horizon)]
    # Each axis has its own independent modes with equal one-step displacements.
    couplings = [sqrt(-log(retention)/horizon)/abs(1-exp(-1j*angle)) for angle in angles]
    histories = list(product(range(len(LABELS)), repeat=horizon))
    records = [record(history, angles, couplings) for history in histories]
    error = 0.0
    for left, a in zip(histories, records):
        for right, b in zip(histories, records):
            mismatches = sum(x != y for x, y in zip(left, right))
            error = max(error, abs(influence(a, b)-retention**mismatches))
    assert error < 1e-12
    print(f"Three-step ordered history pairs {len(histories)**2}, maximum complex error {error:.3e}")

    for steps, expected in ((4, retention**2), (6, 1.0)):
        a = record([0]*steps, angles, couplings)
        b = record([1]*steps, angles, couplings)
        held = influence(a, b)
        memoryless = retention**steps
        assert abs(held-expected) < 1e-12
        assert abs(held-memoryless) > 0.1
        print(f"Hold for {steps} steps: fixed bath {held.real:.9f}, "
              f"repeated joint pinching {memoryless:.9f}")


if __name__ == "__main__":
    main()
