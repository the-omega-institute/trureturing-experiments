"""Exact positive-definiteness certificate for the unpinned 19-site shell."""

from fractions import Fraction
from hashlib import sha256
from json import dumps
from pathlib import Path
from runpy import run_path

SOURCE_COMMIT = "fcbd199db37a151a0c8f7fc36ef1fcc5e365b7e8"
SOURCE_SHA256 = "47747b46cdfcc7ea4af120042b2fd9a99de3b5bbd317c71cd944bff5c9daab84"
BOUNDS = {
    -4: (Fraction("0.13529656"), Fraction("23.32")),
    2: (Fraction("0.03403338"), Fraction("23.25")),
}
PIVOT_SCALE = 10**8


def multiply(left, right):
    # Pairs represent a + b sqrt(-3).
    a, b = left
    c, d = right
    return a*c - 3*b*d, a*d + b*c


def charge_phase(pair, charge):
    a, b = pair
    norm = a*a + 3*b*b
    square = (Fraction(a*a - 3*b*b, norm), Fraction(2*a*b, norm))
    if charge == 2:
        return square
    real, imag = multiply(square, square)
    return real, -imag  # q = -4


def positive_pivots(matrix):
    """Eliminate a Hermitian matrix by exact Schur complements."""
    pivots = []
    for k in range(len(matrix)):
        pivot, imag = matrix[k][k]
        assert imag == 0 and pivot > 0, (k, pivot, imag)
        pivots.append(pivot)
        for i in range(k + 1, len(matrix)):
            a, b = matrix[i][k]
            for j in range(k + 1, i + 1):
                left, right = multiply((a/pivot, b/pivot), matrix[k][j])
                real, imag = matrix[i][j]
                matrix[i][j] = real - left, imag - right
                if i != j:
                    matrix[j][i] = real - left, right - imag
    return [p * PIVOT_SCALE // 1 for p in pivots]


def spectrum_certificate(root):
    source = root / "ch39-shell-clock-holonomy.py"
    assert sha256(source.read_bytes()).hexdigest() == SOURCE_SHA256
    shell = run_path(str(source))
    sites, directed, _ = shell["build"]()
    n = len(sites)
    pole = sites.index(shell["POLE"])
    edges = {edge: data for edge, data in directed.items() if edge[0] < edge[1]}
    fixed = {edge: pair for edge, (a, b, pair) in edges.items() if (a, b) == (0, 0)}
    assert (n, pole, len(edges), len(fixed)) == (19, 14, 135, 123)
    assert all(directed[pole, i] == (0, 0, (1, 0)) for i in range(n) if i != pole)
    triangles = [shell["transport"]((pole, i, j, pole), directed)
                 for i, j in fixed if pole not in (i, j)]
    assert len(triangles) == 105 and all(label == (0, 0) for label, _ in triangles)
    assert sum(pair[1] != 0 for _, pair in triangles) == 102
    example = shell["transport"]((pole, 0, 2, pole), directed)
    assert example == ((0, 0), (2181, -52))

    fixed_degree = [0] * n
    clock_degree = [0] * n
    for i, j in edges:
        degree = fixed_degree if (i, j) in fixed else clock_degree
        degree[i] += 1
        degree[j] += 1

    result = {}
    for charge, (lower, upper) in BOUNDS.items():
        below = [[(Fraction(0), Fraction(0)) for _ in range(n)] for _ in range(n)]
        above = [row.copy() for row in below]
        for i in range(n):
            below[i][i] = fixed_degree[i] - lower, Fraction(0)
            above[i][i] = upper - fixed_degree[i] - 2 * clock_degree[i], Fraction(0)
        for (i, j), pair in fixed.items():
            a, b = charge_phase(pair, charge)
            assert a*a + 3*b*b == 1
            below[i][j], below[j][i] = (-a, -b), (-a, b)
            above[i][j], above[j][i] = (a, b), (a, -b)
        charged_triangle = charge_phase(example[1], charge)
        assert charged_triangle[1] != 0
        result[charge] = {
            "spectral_lower": str(lower),
            "spectral_upper": str(upper),
            "lower_pivot_ticks": positive_pivots(below),
            "upper_pivot_ticks": positive_pivots(above),
        }

    ratio = max(upper for _, upper in BOUNDS.values()) / min(lower for lower, _ in BOUNDS.values())
    assert ratio < Fraction("26.18")**2 and ratio < 686
    return {
        "source_commit": SOURCE_COMMIT,
        "source_sha256": SOURCE_SHA256,
        "vertices": n,
        "pole": pole,
        "edges": len(edges),
        "zero_clock_edges": len(fixed),
        "zero_clock_pole_triangles": len(triangles),
        "nonreal_zero_clock_pole_triangles": 102,
        "triangle_14_0_2_14_primitive_pair": example[1],
        "clock_degree": clock_degree,
        "pivot_scale": PIVOT_SCALE,
        "charges": result,
        "eigenvalue_ratio_upper": str(ratio),
        "square_root_mass_ratio_strict_upper": "26.18",
    }


if __name__ == "__main__":
    print(dumps(spectrum_certificate(Path(__file__).resolve().parent), sort_keys=True))
