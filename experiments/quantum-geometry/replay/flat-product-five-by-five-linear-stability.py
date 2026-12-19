"""Replay the finite checks in the companion linear stability proof."""

from fractions import Fraction
from hashlib import sha256
from itertools import combinations, product
from pathlib import Path


PROOF_SHA256 = "c9584371a02b1ff59f5f9e31d426b53b87524d9d0430b678e9448f1e77052ca6"


def require(condition, message):
    if not condition:
        raise SystemExit(message)


def check_companion_proof():
    proof = Path(__file__).resolve().parent.parent / (
        "flat-product-five-by-five-linear-stability.md"
    )
    try:
        digest = sha256(proof.read_bytes()).hexdigest()
    except OSError as error:
        raise SystemExit(f"Cannot read companion analytic proof {proof.name}") from error
    require(digest == PROOF_SHA256, f"SHA256 mismatch for {proof.name}")
    print(f"Companion analytic proof SHA256 {digest}")


def check_constants():
    radius = Fraction(1, 100)
    root = Fraction(1, 10)
    require(root**2 == radius and radius < 1, "Initial radius")
    alpha = root + radius
    beta = root + 2 * radius
    rho = radius + 4 * alpha**2 + 2 * beta
    wedge_bound = Fraction(67, 80)
    require(1 - rho == Fraction(4385, 6250) > wedge_bound**2, "Skew slice bound")
    sigma = wedge_bound - alpha
    epsilon = 1 - sigma**2
    require(alpha == Fraction(11, 100), "Initial symmetric-part bound")
    require(sigma == Fraction(291, 400), "Initial least singular value")
    require(epsilon == Fraction(75319, 160000), "Initial block deficit")
    print(f"Initial slice sigma_min(U) >= {sigma}, epsilon <= {epsilon}")

    half = Fraction(1, 2)
    stages = (
        (half, Fraction(18)),
        (half, Fraction(11)),
        (Fraction(1), Fraction(8)),
        (Fraction(1), Fraction(7)),
        (Fraction(1), Fraction(6)),
        (Fraction(1), Fraction(11, 2)),
    )
    symmetric_bound = alpha
    for index, (x, next_border) in enumerate(stages, start=1):
        bracket = 1 - radius - symmetric_bound**2 - (1 + x) * epsilon
        require(bracket > 0, f"Positive Schur bracket at stage {index}")
        require(
            (1 + x) * (1 + 1 / x) <= next_border * bracket,
            f"Border bound at stage {index}",
        )
        print(f"Stage {index} x={x}, bracket >= {bracket}, border <= {next_border} delta")
        epsilon = (1 + 2 * next_border) * radius
        if next_border == 6:
            symmetric_factor = Fraction(15, 4)
            require(
                1 + next_border <= (symmetric_factor - 1)**2,
                "Improved symmetric-part bound",
            )
            symmetric_bound = symmetric_factor * radius

    trace_factor = 1 + 2 * next_border
    symmetric_factor = Fraction(18, 5)
    polar_defect = Fraction(49, 4)
    polar_root = Fraction(12, 13)
    require(trace_factor == 12, "Retained trace bound")
    require(1 + next_border <= (symmetric_factor - 1)**2, "Final symmetric-part bound")
    require(trace_factor + symmetric_factor**2 * radius <= polar_defect, "Polar defect")
    require(1 - polar_defect * radius >= polar_root**2, "Polar square root")
    require(polar_defect / (1 + polar_root) + symmetric_factor <= 10, "Polar drift")

    # The second and fourth moment denominators give 12/4 in the norm
    # estimate. The replacement errors cost delta and 10 delta.
    error_square = 3 * (1 + 10**2)
    error_bound = Fraction(35, 2)
    require(error_bound**2 > error_square, "Compression error square root")
    factor = 1 - error_bound * radius
    require(factor == Fraction(33, 40) > 0, "Compression absorption")
    constant = 3 * (1 + trace_factor) / factor**2

    small_radius = Fraction(1, 10_000)
    small_border = Fraction(4011, 1000)
    small_bracket = 1 - (1 + 2 * trace_factor) * small_radius
    small_bracket -= (symmetric_factor * small_radius)**2
    require(small_bracket > 0 and 4 <= small_border * small_bracket, "Small border")
    small_factor = 1 - error_bound * small_radius
    require(small_factor > 0, "Small compression absorption")
    small_constant = 3 * (2 + 2 * small_border) / small_factor**2
    require(constant < 58 and small_constant < 31, "Compression coefficients")
    print(f"Compression coefficients {constant} < 58 and {small_constant} < 31")

    require(2 + 58 * radius == Fraction(129, 50) < 3, "Fifth-eigenvalue cutoff")
    require(4 - radius == Fraction(399, 100), "Fourth-eigenvalue cutoff")
    require(radius**2 == small_radius, "First-eigenvalue cutoff")
    print("Spectral cutoffs 399/100 and 4 - 1/10000")


def check_moments():
    axes = range(4)
    # Represent each unit direction by sqrt(2) times its coordinates.
    vectors = []
    for i, j in combinations(axes, 2):
        for sign in (-1, 1):
            vector = [0] * 4
            vector[i], vector[j] = 1, sign
            vectors.append(tuple(vector))

    count = len(vectors)
    require(count == len(set(vectors)) == 12, "Twelve distinct directions")
    for vector in vectors:
        require(sum(coordinate**2 for coordinate in vector) == 2, "Unit normalization")

    for i, j in product(axes, repeat=2):
        actual = Fraction(sum(v[i] * v[j] for v in vectors), 2 * count)
        require(actual == Fraction(i == j, 4), f"Second moment {(i, j)}")
    for i, j, k, l in product(axes, repeat=4):
        actual = Fraction(sum(v[i] * v[j] * v[k] * v[l] for v in vectors), 4 * count)
        pairings = sum((i == j and k == l, i == k and j == l, i == l and j == k))
        require(actual == Fraction(pairings, 24), f"Fourth moment {(i, j, k, l)}")
    print("Verified 12 directions, 16 second moments and 256 fourth moments")


if __name__ == "__main__":
    check_companion_proof()
    check_constants()
    check_moments()
