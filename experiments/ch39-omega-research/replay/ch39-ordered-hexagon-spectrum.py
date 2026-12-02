#!/usr/bin/env python3
"""Exact shell-walk certificate with an optional independent spectral replay."""

import argparse
from collections import Counter, defaultdict
from itertools import combinations, permutations, product
from math import gcd, sqrt


RADIUS_SQUARED = 867
POLE = (17, 17, 17)
WORD = (724, 804, 296, 504, 224, 296)
SOURCE_LOOP = (0, 7, 2, 9, 12, 13, 0)
TRIANGLE = (32, 724, 804)
UNIT = (1, 0, 0, 0)


def require(condition, message):
    if not condition:
        raise ValueError(message)


def dot(left, right):
    return sum(x * y for x, y in zip(left, right, strict=True))


def determinant(pole, left, right):
    return sum(
        pole[i] * (left[(i + 1) % 3] * right[(i + 2) % 3]
                   - left[(i + 2) % 3] * right[(i + 1) % 3])
        for i in range(3)
    )


def primitive(x, y):
    divisor = gcd(x, y)
    require(divisor > 0, "nonzero transport numerator")
    return x // divisor, y // divisor


def shell_transports():
    # Source station order and diagonal-pole phase at 3e6d143c.
    outer = sorted(set(permutations((1, 5, 29))))
    inner = sorted(set(permutations((13, 13, 23))))
    sphere = {
        point for point in product(range(30), repeat=3)
        if dot(point, point) == RADIUS_SQUARED
    }
    sites = outer + inner + sorted(sphere.difference(outer, inner))
    require(len(sites) == 19, "shell size")
    colors = defaultdict(lambda: [{} for _ in sites])
    for i, j in combinations(range(len(sites)), 2):
        left, right = sites[i], sites[j]
        color = 2 * (RADIUS_SQUARED - dot(left, right))
        if color > 804:
            continue
        x = RADIUS_SQUARED * (RADIUS_SQUARED + dot(POLE, left)
                             + dot(left, right) + dot(right, POLE))
        y = -17 * determinant(POLE, left, right)
        if color == 200:
            x, y = -x, -y
        x, y = primitive(x, y)
        a, b = int(color == 724), int(color == 804)
        colors[color][i][j] = (x, y, a, b)
        colors[color][j][i] = (x, -y, -a, -b)
    require(sum(len(row) for rows in colors.values() for row in rows) == 270,
            "135 undirected shell edges")
    return sites, dict(colors)


def multiply(left, right):
    x, y, a, b = left
    u, v, c, d = right
    re, im = primitive(x * u - 3 * y * v, x * v + y * u)
    return re, im, a + c, b + d


def walks(matrices, starts):
    paths = [(i,) for i in starts]
    for matrix in matrices:
        paths = [(*path, j) for path in paths for j in matrix[path[-1]]]
    return paths


def closed_walks(matrices):
    return [path for path in walks(matrices, range(len(matrices[0])))
            if path[0] == path[-1]]


def phase(path, matrices):
    result = UNIT
    for i, matrix in enumerate(matrices):
        result = multiply(result, matrix[path[i]][path[i + 1]])
    return result


def trace(matrices):
    return Counter(phase(path, matrices) for path in closed_walks(matrices))


def coordinate_orbit(sites, path):
    return {
        tuple(sites.index(tuple(sites[i][axis] for axis in perm)) for i in path)
        for perm in permutations(range(3))
    }


def circuit(x, y, count, direction=1):
    return Counter({(x, sign * y, direction, -direction): count for sign in (-1, 1)})


def layer_moments(colors, order):
    by_winding = defaultdict(Counter)
    for layer in range(len(WORD)):
        for steps in product((-1, 1), repeat=order):
            turns, remainder = divmod(sum(steps), len(WORD))
            if remainder:
                continue
            matrices = []
            current = layer
            for step in steps:
                matrices.append(colors[WORD[(current + min(0, step)) % len(WORD)]])
                current += step
            by_winding[turns].update(trace(matrices))
    return dict(by_winding)


def path_components(matrix):
    remaining = {i for i, row in enumerate(matrix) if row}
    paths = []
    for start, row in enumerate(matrix):
        if start not in remaining or len(row) != 1:
            continue
        path = []
        current = start
        while current in remaining:
            path.append(current)
            remaining.remove(current)
            neighbors = [j for j in matrix[current] if j in remaining]
            require(len(neighbors) <= 1, "component branches")
            if not neighbors:
                break
            current = neighbors[0]
        paths.append(path)
    require(not remaining, "all nontrivial components are paths")
    return paths


def parity_support(paths, size):
    support = [set() for _ in range(size)]
    for path in paths:
        for i, site in enumerate(path):
            support[site].update(path[1 - (i % 2)::2])
    return support


def exact_certificate(sites, colors):
    shell_reflection = [sites.index((y, x, z)) for x, y, z in sites]
    for rows in colors.values():
        for i, row in enumerate(rows):
            for j, (x, y, a, b) in row.items():
                require(rows[shell_reflection[i]][shell_reflection[j]] == (x, -y, a, b),
                        "reflection reverses geometric phase and preserves clock exponents")

    inner = set(range(6, 9))
    for color in set(WORD + TRIANGLE):
        for i, row in enumerate(colors[color]):
            for j in row:
                if color in (724, 804):
                    require((i in inner and j < 6) or (j in inner and i < 6),
                            "common clock comes from inner-station rephasing")
                else:
                    require(i not in inner and j not in inner, "uncharged color misses inner stations")

    ordered = [colors[color] for color in WORD]
    loops = closed_walks(ordered)
    require(set(loops) == coordinate_orbit(sites, (0, 7, 2, 9, 18, 13, 0)),
            "unmasked word uses exactly one coordinate orbit")
    hexagons = Counter(phase(path, ordered) for path in loops)
    require(hexagons == circuit(9782883, 851122, 3), "ordered unmasked hexagons")
    source_matrices = [colors[color] for color in (724, 804, 296, 224, 504, 296)]
    source_orbit = coordinate_orbit(sites, SOURCE_LOOP)
    require(Counter(phase(path, source_matrices) for path in source_orbit) == hexagons,
            "same geometric conjugates and signed clock as the thirteen-reading source")
    for order, count in ((2, 168), (4, 624)):
        require(layer_moments(colors, order) == {0: Counter({UNIT: count})},
                f"layer trace at order {order}")
    sixth = layer_moments(colors, 6)
    require(sixth == {
        -1: circuit(9782883, 851122, 18, direction=-1),
        0: Counter({UNIT: 2904}),
        1: circuit(9782883, 851122, 18),
    }, "every sixth-moment winding coefficient")

    components = {color: path_components(colors[color]) for color in set(WORD)}
    require({color: sorted(map(len, paths)) for color, paths in components.items()} == {
        724: [3] * 3, 804: [3] * 3, 296: [2] * 6, 504: [5] * 3, 224: [3] * 3,
    }, "each color path decomposition")
    odd_support = [parity_support(components[color], len(sites)) for color in WORD]
    require(set(closed_walks(odd_support)) == set(loops), "all odd-power closed walks")
    centers = {path[2] for path in components[504]}
    # A unitary change of phase on each path reduces this to integer walk counts.
    for center in centers:
        third = Counter(path[-1] for path in walks([colors[504]] * 3, (center,)))
        require(third == Counter({j: 3 for j in colors[504][center]}), "504 center cubic")
    index_504 = WORD.index(504)
    require(all(len(centers.intersection(path[index_504:index_504 + 2])) == 1
                for path in loops), "504 transitions use a center and its neighbor")

    small = [{} for _ in sites]
    for color in TRIANGLE:
        for i, row in enumerate(colors[color]):
            small[i].update(row)
    require([i for i, row in enumerate(small) if row] == list(range(9)),
            "nine active stations in B")
    require(trace([small] * 3) == (
        circuit(816, 23, 9) + circuit(816, 23, 9, direction=-1)
    ), "all ordered triangles in B")
    require(9782883**2 + 3 * 851122**2 == 97878025768341, "hexagon norm squared")
    require(816**2 + 3 * 23**2 == 667443, "triangle norm squared")
    print("H dimension 114, traces at orders 2 and 4: 168, 624")
    print("H sixth winding counts -1, 0, +1: 36, 2904, 36")
    print("each nonzero winding: 18 per geometric conjugate")
    print("odd-power support: six closed walks, 504 uses the P5 centers", sorted(centers))
    print("B: 9 active stations, 36 closed cubic walks")


def numerical_certificate(sites, colors):
    import numpy as np

    size = len(sites)
    amplitude = 9782883 / sqrt(97878025768341)
    triangle_amplitude = 816 / sqrt(667443)
    lambdas = np.sqrt([2, 2, 1, 3, 2, 1])
    errors = defaultdict(float)

    def check_close(name, measured, expected):
        errors[name] = max(errors[name], abs(measured - expected))
        require(np.isclose(measured, expected, rtol=2e-12, atol=2e-13), name)

    for d in (0.0, -9.33795355398359e-8, 9.34152325954771e-8, -0.23, 0.23, 0.5):
        phi = 2 * np.pi * d
        matrices = {}
        for color in set(WORD + TRIANGLE):
            matrix = np.zeros((size, size), dtype=complex)
            for i, row in enumerate(colors[color]):
                for j, (x, y, a, b) in row.items():
                    # Choose a nonzero common clock so the check includes its cancellation.
                    matrix[i, j] = ((x + 1j * sqrt(3) * y) / sqrt(x*x + 3*y*y)
                                    * np.exp(1j * ((a + b) * 0.37 + a * phi)))
            require(np.array_equal(matrix, matrix.conj().T), "Hermitian color")
            matrices[color] = matrix

        for chi in (0.0, np.pi / 2, -0.67):
            h = np.zeros((size * len(WORD),) * 2, dtype=complex)
            for layer, color in enumerate(WORD):
                next_layer = (layer + 1) % len(WORD)
                left = slice(layer * size, (layer + 1) * size)
                right = slice(next_layer * size, (next_layer + 1) * size)
                coupling = matrices[color] * (np.exp(1j * chi) if next_layer == 0 else 1)
                h[left, right], h[right, left] = coupling, coupling.conj().T
            require(np.array_equal(h, h.conj().T), "Hermitian layered matrix")
            eigenvalues = np.linalg.eigvalsh(h)
            expected = 2904 + 72 * amplitude * np.cos(phi + chi)
            check_close("sixth spectral moment", np.sum(eigenvalues**6), expected)
            check_close("sixth matrix trace", np.trace(np.linalg.matrix_power(h, 6)), expected)

        spectra = {color: np.linalg.eigh(matrices[color]) for color in set(WORD)}
        for times in ((0.21, 0.13, 0.24, 0.17, 0.20, 0.12),
                      (0.30, 1.10, 0.65, 0.72, 1.35, 0.90)):
            kernel = np.eye(size, dtype=complex)
            for color, time in zip(WORD, times, strict=True):
                eig, vectors = spectra[color]
                kernel = kernel @ ((vectors * np.sinh(time * eig)) @ vectors.conj().T)
            expected = 6 * amplitude * np.exp(1j * phi) * np.prod(np.sinh(lambdas * times) / lambdas)
            check_close("ordered odd heat trace", np.trace(kernel), expected)

        b = sum(matrices[color] for color in TRIANGLE)
        eigenvalues = np.linalg.eigvalsh(b)
        check_close("B cubic spectral moment", np.sum(eigenvalues**3),
                    36 * triangle_amplitude * np.cos(phi))

    for name, error in sorted(errors.items()):
        print(f"{name}: maximum absolute numerical difference {error:.3g}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--numeric", action="store_true", help="also run dense NumPy eigensolver checks")
    args = parser.parse_args()
    sites, colors = shell_transports()
    exact_certificate(sites, colors)
    if args.numeric:
        numerical_certificate(sites, colors)


if __name__ == "__main__":
    main()
