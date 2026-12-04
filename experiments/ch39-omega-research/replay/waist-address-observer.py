"""Replay the shared observer codes on the 133 positive cells at zeta zero 660.

Run beside waist-exchange-threshold.py with python-flint installed. Addresses are
integers 0..63. A binary mask acts on the six bits of that integer over F_2.
"""
from itertools import combinations
from pathlib import Path
from runpy import run_path


CLIQUE = (22, 48, 16, 52, 0, 18, 50, 20, 54)
NINE_SYMBOLS = (
    4, 2, 8, 1, 2, 0, 0, 3, 3, 3, 1, 2, 5, 2, 1, 2,
    2, 1, 5, 6, 7, 4, 0, 2, 2, 7, 3, 3, 1, 3, 3, 3,
    7, 2, 3, 0, 0, 4, 7, 0, 3, 6, 0, 0, 4, 5, 0, 7,
    1, 8, 6, 7, 3, 3, 8, 7, 2, 3, 2, 6, 3, 2, 5, 7,
)
# The top two bits copy the address bits selected by masks 4 and 2.
TWO_RAW_BITS = (
    0, 0, 4, 4, 8, 8, 13, 12, 0, 0, 5, 4, 10, 8, 12, 12,
    2, 1, 5, 5, 11, 10, 13, 12, 0, 0, 4, 5, 11, 8, 12, 12,
    3, 0, 4, 7, 10, 11, 14, 12, 0, 3, 7, 7, 11, 10, 13, 12,
    1, 3, 6, 4, 9, 8, 14, 15, 0, 0, 6, 5, 8, 10, 14, 15,
)


def image_edges(edges, labels):
    return {(labels[x], labels[y]) for x, y in edges}


def detects_reversal(image):
    return all((y, x) not in image for x, y in image)


def incompatible_pairs(edges):
    # Equal labels on a directed edge create a loop; equal labels at the
    # ends of a directed two-edge walk create both orientations.
    pairs = {frozenset(edge) for edge in edges}
    pairs.update(frozenset((x, z)) for x, y in edges for a, z in edges if a == y)
    return pairs


def three_dimensional_kernels():
    spaces = {frozenset({0})}
    for _ in range(3):
        spaces = {
            space | {x ^ direction for x in space}
            for space in spaces for direction in range(1, 64) if direction not in space
        }
    return spaces


def mixed_observers(edges, conflicts):
    # A four-bit word can retain two linear bits and two calibrated table bits.
    assert all(TWO_RAW_BITS[x] >> 2 == (x & 6) >> 1 for x in range(64))
    assert detects_reversal(image_edges(edges, TWO_RAW_BITS))

    # For three independent parities the fourth bit must separate every
    # conflicting pair inside a common coset of the three-parity kernel.
    triangles = [(a, b, c) for a, b, c in combinations(range(64), 3)
                 if all(frozenset(pair) in conflicts for pair in ((a, b), (a, c), (b, c)))]
    triangle_differences = {(a ^ b, a ^ c) for a, b, c in triangles}
    kernels = three_dimensional_kernels()
    assert len(kernels) == 1395
    exceptions = [k for k in kernels if not any(u in k and v in k for u, v in triangle_differences)]
    kernel, = exceptions
    assert kernel == {0, 14, 21, 27, 37, 43, 48, 62}

    # In the exceptional quotient the fourth bit flips twice along each
    # displayed sequence, so it agrees at its endpoints. The first pair
    # of endpoints and the second pair then force a reversal collision.
    for a, b, c in ((5, 32, 59), (54, 56, 35)):
        assert a ^ b in kernel and b ^ c in kernel
        assert frozenset((a, b)) in conflicts and frozenset((b, c)) in conflicts
    assert (5, 54) in edges and (35, 59) in edges
    return len(kernels) - len(exceptions)


def two_bit_contrast(ordered_edges, masses):
    """Check the best pair of raw bits and its four independent bit-flip channels."""
    from flint import arb

    contrasts = {}
    for first, second in combinations(range(6), 2):
        labels = [2*((x >> (5-first)) & 1) + ((x >> (5-second)) & 1) for x in range(64)]
        table = [[arb(0) for _ in range(4)] for _ in range(4)]
        for (x, y), mass in zip(ordered_edges, masses, strict=True):
            table[labels[x]][labels[y]] += mass
        skew = [table[i][j] - table[j][i] for i, j in combinations(range(4), 2)]
        contrasts[first, second] = sum(abs(z) for z in skew)
        if (first, second) == (0, 3):
            d01, d02, _, _, _, d23 = skew
            a = (d01-d23)/2
            u, v = a-d01, -a-d02
    maximum = contrasts.pop((0, 3))
    assert a > u > v > 0
    assert maximum > arb("0.77143356") and maximum < arb("0.77143357")
    assert all(value < arb("0.14795213") for value in contrasts.values())

    # For the winning window (two bits in each arm), a balanced
    # antisymmetric table has three Walsh components. After independent
    # flips they give TV = 4a*t^2 + 2u*t^3, with t=1-2*epsilon.
    t = arb(98)/100
    noisy = 4*a*t**2 + 2*u*t**3
    assert arb("0.74064536") < noisy < arb("0.74064537")
    return maximum, noisy


def certificate():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled to check the observer certificates.")
    calibration = run_path(str(Path(__file__).with_name("waist-exchange-threshold.py")))
    masses = calibration["invisible_pairing_masses"]()
    ordered_edges = calibration["INVISIBLE_SUPPORT"]
    edges = set(ordered_edges)
    assert len(edges) == 133 and detects_reversal(edges)
    conflicts = incompatible_pairs(edges)
    assert len(CLIQUE) == 9 and len(set(CLIQUE)) == 9
    assert all(frozenset(pair) in conflicts for pair in combinations(CLIQUE, 2))
    assert set(NINE_SYMBOLS) == set(range(9))
    image = image_edges(edges, NINE_SYMBOLS)
    assert detects_reversal(image) and len(image) == 36

    # Any non-injective affine binary encoder identifies x and x XOR t
    # for some nonzero t. Even the finest quotient identifying these pairs
    # loses orientation. Every further deterministic coarsening inherits it.
    for direction in range(1, 64):
        quotient = [min(x, x ^ direction) for x in range(64)]
        assert not detects_reversal(image_edges(edges, quotient))

    clean, noisy = two_bit_contrast(ordered_edges, masses)
    print("Best two raw bits, TV at zero and one percent bit noise:", clean.str(16), noisy.str(16))
    print("Minimum shared symbols and occupied ordered symbol pairs:", len(CLIQUE), len(image))
    print("Nonzero one-dimensional kernels with collisions:", 63)
    print("Three-parity kernels excluded by an internal triangle:", mixed_observers(edges, conflicts))
    print("Maximum independent affine outputs of a perfect four-bit record:", 2)


if __name__ == "__main__":
    certificate()
