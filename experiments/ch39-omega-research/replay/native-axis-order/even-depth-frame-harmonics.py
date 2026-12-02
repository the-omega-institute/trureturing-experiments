"""Enumerate depth-two bilateral words and the frame dependence of their spectra.

The six phase coordinates drive the signs of cos(theta) and cos(2 theta).
Bits in an address are ordered left step 1, left step 2, right step 1,
right step 2, with three axis bits in each block. A set bit gives a minus
sign. Reuse the entire sampled word for the second application. The event
is pairwise orthogonality of the initial ray and its two successive images.

The optional JSON input is a nondecreasing list of positive zero ordinates
with multiplicity. It illustrates a rounded catalogue with unit modulation
and weights (t/T)^2 (1-t/T)^2. All Walsh coefficients and the four-coordinate
contraction are exact. The reported catalogue means use floating point.

Gate convention and sample (trureturing-books, commit 9822d4b3):
books/omega-unification/en/ch03-s04-s16-individual-gate-word-frequencies.md
books/omega-unification/films/two-quaternion-clocks/data/zeros.json
"""

import argparse
import json
from decimal import Decimal
from itertools import product
from math import cos, fsum, isfinite, log, pi, sqrt
from pathlib import Path


def multiply(p, q):
    a, b, c, d = p
    e, f, g, h = q
    return (a*e - b*f - c*g - d*h, a*f + b*e + c*h - d*g,
            a*g - b*h + c*e + d*f, a*h + b*g - c*f + d*e)


def dot(p, q):
    return sum(a*b for a, b in zip(p, q, strict=True))


def endpoint_word(bits):
    # The common positive denominators leave all three zero dot products intact.
    def gate(step):
        return (1, *(1 - 2*((bits >> (3*step + axis)) & 1) for axis in range(3)))

    return multiply(gate(1), gate(0))


def event_spectrum(frame, words, conjugates):
    values = []
    for right in conjugates:
        for left in words:
            middle = multiply(multiply(left, frame), right)
            end = multiply(multiply(left, middle), right)
            values.append(int(dot(frame, middle) == dot(frame, end) == dot(middle, end) == 0))

    # Unnormalized Walsh transform. Integer values are 4096 times the means.
    step = 1
    while step < len(values):
        for start in range(0, len(values), 2*step):
            for i in range(start, start + step):
                a, b = values[i], values[i + step]
                values[i], values[i + step] = a + b, a - b
        step *= 2
    return values


def exact_spectra():
    frames = [tuple(int(i == j) for i in range(4)) for j in range(4)]
    frames += [(1, *signs) for signs in product((1, -1), repeat=3)]
    words = [endpoint_word(bits) for bits in range(64)]
    conjugates = [(w, -i, -j, -k) for w, i, j, k in words]
    spectra = [event_spectrum(frame, words, conjugates) for frame in frames]
    if any(row[0] != 384 for row in spectra):
        raise ArithmeticError("Unexpected Haar event count")

    varying = [0]*7
    for mask, coefficients in enumerate(zip(*spectra, strict=True)):
        if len(set(coefficients)) > 1:
            axes = {bit % 3 + 3*(bit // 6) for bit in range(12) if mask & (1 << bit)}
            varying[len(axes)] += 1
    if varying != [0, 0, 0, 0, 162, 108, 18]:
        raise ArithmeticError(f"Unexpected frame-sensitive support counts {varying}")

    # Integrate against exp(i*(theta_0 + theta_1 - theta_3 - theta_4)).
    # On each of these four axes only s_0 and s_0*s_1 have a first harmonic,
    # respectively 2/pi and 2*(sqrt(2)-1)/pi. All sine integrals vanish.
    identity, k_frame = spectra[0], spectra[3]
    first_bits = (0, 1, 6, 7)
    base = sum(1 << bit for bit in first_bits)
    contrast = [0]*5
    for include_second in product((0, 1), repeat=4):
        mask = base + sum(use << (bit + 3) for bit, use in zip(first_bits, include_second))
        contrast[sum(include_second)] += k_frame[mask] - identity[mask]
    if contrast != [0, 0, 256, 0, 0]:
        raise ArithmeticError(f"Unexpected first-harmonic contraction {contrast}")
    print("Walsh masks varying across frames, by coordinate support:", varying)
    print("Four-axis contrast at zero carrier phase: (sqrt(2)-1)^2/pi^4")
    return (sqrt(2) - 1)**2 / pi**4


def weighted_readout(catalogue, cutoff, contrast):
    heights = json.loads(catalogue.read_text())
    if not isinstance(heights, list) or not heights or not all(
        type(t) in (int, float) and isfinite(t) and t > 0 for t in heights
    ) or any(a > b for a, b in zip(heights, heights[1:])):
        raise ValueError("Expected a nondecreasing list of finite positive ordinates")
    if not isfinite(cutoff) or cutoff <= heights[0]:
        raise ValueError("The finite positive cutoff must include at least one ordinate")
    sample = [t for t in heights if t < cutoff]
    # Keep the common weight scale until normalization, including at large cutoffs.
    limit = Decimal(cutoff)
    weights = [(t * (limit - t) / limit**2)**2 for t in map(Decimal, sample)]
    total = sum(weights)
    normalized = [float(w/total) for w in weights]
    omega = log(77/6)
    raw = fsum(w*cos(omega*t) for t, w in zip(sample, normalized))
    # A conditionally independent sign tag has mean cos((omega+log(2))*t).
    tagged = fsum(w*cos(omega*t)*cos((omega + log(2))*t) for t, w in zip(sample, normalized))
    print(f"Catalogue entries below {cutoff:g}: {len(sample)}, total weight {total:.12g}")
    print(f"Raw and tagged probability contrasts: {contrast*raw:.12g}, "
          f"{contrast*tagged:.12g}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--zeros", type=Path, help="JSON array of positive ordinates, with multiplicity")
    parser.add_argument("--cutoff", type=float, default=284)
    args = parser.parse_args()
    gap = exact_spectra()
    if args.zeros is not None:
        weighted_readout(args.zeros, args.cutoff, gap)
