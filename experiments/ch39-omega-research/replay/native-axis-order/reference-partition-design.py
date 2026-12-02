"""Select a single one-bit calibration setting before choosing a native frame.

A reference batch imposes a known partition of the six prime clocks. Its
orthogonality probability is 75/512 plus the unknown modulation amplitude
times the known signed slope. Maximize the smallest absolute slope over the
twelve possible calibrated frames, using the first two positive zeta heights.
"""

from importlib import import_module
from itertools import product

from flint import acb, arb, ctx

amplitude = import_module("height-partition-unknown-amplitude")
replay = amplitude.replay
gate = replay.gate


def designs():
    heights = [z.imag for z in acb.zeta_zeros(1, 2)]
    mean = sum(heights) / 2
    half_difference = (heights[1] - heights[0]) / 2
    logs = [arb(p).log() for p in replay.PRIMES]
    cells = [(cell, gate.side_word(*cell))
             for cell in product(range(gate.CELLS), repeat=3)]
    endpoints = sorted({word for _, word in cells})
    words = [(cell, endpoints.index(word)) for cell, word in cells]
    accepts = [[(i, j) for i, left in enumerate(endpoints)
                for j, right in enumerate(endpoints) if gate.accepts(frame, left, right)]
               for frame in gate.FRAMES]
    partitions = replay.partitions(6)
    for mode in replay.MODES:
        axes = tuple(i for i, n in enumerate(mode) if n)
        left = replay.side_measure(mode[:3], words)
        right = replay.side_measure(mode[3:], words)
        coefficients = [sum(left[i] * right[j] for i, j in pairs) for pairs in accepts]
        values = amplitude.scores(mode, partitions, coefficients, logs, mean, half_difference)
        # The two unmodulated clocks can be assigned to any admissible blocks.
        for local in replay.partitions(len(axes)):
            extensions = [part for part in partitions if replay.restrict(part, axes) == local]
            reference = extensions[0]
            worst = abs(values[0, reference])
            for frame in range(1, len(gate.FRAMES)):
                worst = worst.min(abs(values[frame, reference]))
            yield mode, local, worst, extensions


def main():
    ctx.prec = 192
    candidates = list(designs())
    ordered = sorted(candidates, key=lambda candidate: float(candidate[2].mid()), reverse=True)
    mode, local, worst, extensions = ordered[0]
    assert len(ordered) == 45
    assert all(worst > other[2] for other in ordered[1:])
    assert ordered[1][2] > max(other[2].upper() for other in ordered[2:])
    assert mode == (5, 3, 0, -1, -2, 0) and local == (0, 0, 0, 0)
    assert len(extensions) == 5 and (0,) * 6 in extensions
    assert arb("1.61314411615e-6") < worst < arb("1.61314411616e-6")
    print("Optimal mode and restricted clock partition:", mode, local)
    print("Minimum absolute slope:", worst)
    print("Next-best worst slope:", ordered[1][2])
    print("Number of optimal full partitions:", len(extensions))
    print("One optimal reference:", extensions[0])


if __name__ == "__main__":
    main()
