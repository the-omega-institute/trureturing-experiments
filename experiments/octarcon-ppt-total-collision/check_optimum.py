"""Certify the common separable and PPT minimum of the full collision probability."""
import json
from fractions import Fraction
from pathlib import Path

from interval_root import certify
from system import annihilating_rows, coefficients, verify_seed_orbit

RADIUS = Fraction(1, 10**24)
LOWER = Fraction(957308561833103734717, 10**23)
UPPER = LOWER + Fraction(1, 10**23)


def determinant(matrix):
    if len(matrix) == 1:
        return matrix[0][0]
    return sum((-1)**j * value * determinant([row[:j] + row[j+1:] for row in matrix[1:]])
               for j, value in enumerate(matrix[0]))


def check(center_path):
    data = json.loads(center_path.read_text())
    if len(data) != 18 or any(not isinstance(entry, str) for entry in data):
        raise ValueError("Expected 18 exact rational strings")
    center = list(map(Fraction, data))
    blocks = annihilating_rows()
    verify_seed_orbit(blocks)
    proof = certify(coefficients(blocks), center, RADIUS)
    if not (proof.certified and proof.contraction_bound < Fraction(1, 10**12)
            and proof.image_radius < RADIUS / 10**9):
        raise ValueError("Root isolation failed")

    offset = 4
    for rows in blocks:
        n = len(rows)
        matrix = [[Fraction(0)]*n for _ in range(n)]
        for i in range(n):
            for j in range(i, n):
                matrix[i][j] = matrix[j][i] = center[offset]
                offset += 1
        # A symmetric entrywise perturbation of radius r has operator norm at most n*r.
        for i in range(n):
            matrix[i][i] -= n * RADIUS
        for k in range(1, n + 1):
            if determinant([row[:k] for row in matrix[:k]]) <= 0:
                raise ValueError("Dual matrix is not certified positive on the entire box")
    if offset != 16 or min(center[:4]) <= RADIUS:
        raise ValueError("Unexpected dual dimensions or nonpositive product parameter")
    lo = center[-2] + center[-1] - 2*RADIUS
    hi = center[-2] + center[-1] + 2*RADIUS
    if not LOWER < lo < hi < UPPER:
        raise ValueError("Collision interval lies outside the claimed precision")
    print("Unique root in the rational box; five positive dual matrices.")
    print("All five compressions vanish on each of the 14 separable product seeds.")
    print("PPT and separable total collision minimum lies in the open interval")
    print("0.00957308561833103734717 < q < 0.00957308561833103734718")


if __name__ == "__main__":
    check(Path(__file__).with_name("center.json"))
