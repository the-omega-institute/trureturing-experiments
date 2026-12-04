"""Compare the signed S-midpoint literal graph with its Fourier blocks exactly."""

from collections import Counter
from fractions import Fraction
from itertools import product
from pathlib import Path
import runpy


data = runpy.run_path(str(Path(__file__).with_name("s-arc-confined-acute.py")))
confined_edges = data["confined_acute_edges"]
dimension = 3
state_labels = list(product(range(dimension), product((-1, 1), repeat=dimension)))
states = [tuple(sign * (8 if i == large else 4) for i, sign in enumerate(signs)) + (0,)
          for large, signs in state_labels]
indices = {state: index for index, state in enumerate(states)}
assert set(data["best_reachable_products"]((8, -4, -4, 0))) == set(states)

lower_overlap = Fraction(2, 3)
higher_overlap = Fraction(5, 6)
neighbors = []
for row, (large, signs) in enumerate(state_labels):
    observed = Counter((indices[endpoint], weight) for endpoint, weight in confined_edges(states[row]))
    expected = Counter()
    for i in range(dimension):
        if i == large:
            continue
        moved = tuple(sign * (8 if j == i else 4) for j, sign in enumerate(signs)) + (0,)
        expected[(indices[moved], higher_overlap)] = 1
        flipped = list(states[row])
        flipped[i] = -flipped[i]
        expected[(indices[tuple(flipped)], lower_overlap)] = 2
    assert observed == expected
    neighbors.append(observed)


def literal_traces(lower_weight, higher_weight):
    size = len(states)
    weighted = [{index: count * (lower_weight if overlap == lower_overlap else higher_weight)
                 for (index, overlap), count in row.items()} for row in neighbors]
    matrix = [[int(row == column) for column in range(size)] for row in range(size)]
    result = []
    for _ in range(size):
        matrix = [[sum(weight * matrix[index][column] for index, weight in weighted[row].items())
                   for column in range(size)] for row in range(size)]
        result.append(sum(matrix[i][i] for i in range(size)))
    return result


def spectral_traces(h, ell):
    upper_block_trace = ell + 4 * h
    lower_block_trace = ell - 4 * h
    upper_block_det = 4 * h * ell - 2 * ell**2
    lower_block_det = -4 * h * ell - 2 * ell**2
    upper_previous, upper_power = 2, upper_block_trace
    lower_previous, lower_power = 2, lower_block_trace
    result = []
    for degree in range(1, len(states) + 1):
        value = ((4 * h + 2 * ell)**degree + 2 * (4 * h - ell)**degree
                 + (2 * ell - 4 * h)**degree + 2 * (-4 * h - ell)**degree
                 + 6 * (-ell)**degree + 3 * upper_power + 3 * lower_power)
        result.append(value)
        upper_previous, upper_power = upper_power, upper_block_trace * upper_power - upper_block_det * upper_previous
        lower_previous, lower_power = lower_power, lower_block_trace * lower_power - lower_block_det * lower_previous
    return result


for weights in ((1, 1), (1, 2), (3, 8), (9, 10), (1, 10)):
    assert literal_traces(*weights) == spectral_traces(*weights)

print("Exact signed midpoint graph and 120 characteristic traces verified.")
