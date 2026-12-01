#!/usr/bin/env python3
"""Replay the finite count-to-height argument with synthetic rational inputs."""

from bisect import bisect_right
from fractions import Fraction
from itertools import combinations_with_replacement, pairwise, product
from math import floor


def round_half_up(value):
    return floor(value + Fraction(1, 2))


def predict(grid, samples, indices):
    return {
        index: grid[sum(value < index for value in samples)]
        for index in indices
    }


def check_rounding_and_grid():
    assert [round_half_up(Fraction(n, 2)) for n in (-3, -1, 1, 3)] == [-1, 0, 1, 2]
    exact_values = tuple(Fraction(n, 8) for n in range(-24, 25))
    perturbations = tuple(Fraction(n, 8) for n in range(-2, 3))
    for value, perturbation in product(exact_values, perturbations):
        assert abs(round_half_up(value + perturbation) - value) <= Fraction(3, 4)

    for slope, width in product(range(-3, 4), (Fraction(1, 2), Fraction(3, 4))):
        exact_error = slope**6 * width**7 / 7
        derivative_moment = slope**6 * width
        assert exact_error <= width**6 * derivative_moment

    grid = tuple(Fraction(i) for i in range(4))
    assert predict(grid, (19, 18, 18), (18, 19, 20)) == {
        18: grid[0],
        19: grid[2],
        20: grid[3],
    }


def check_model(grid, truth, preceding_count, scoring_indices, sample_words):
    true_breakpoints = {height for height in truth if grid[0] < height < grid[-1]}
    endpoints = sorted(set(grid) | true_breakpoints)
    cells = []
    radii = (1, 2, 4)
    span_moments = dict.fromkeys(radii, Fraction(0))
    for left, right in pairwise(endpoints):
        width = right - left
        middle = (left + right) / 2
        cell = bisect_right(grid, middle) - 1
        rank = bisect_right(truth, middle)
        assert bisect_right(truth, left) == rank
        spans = {}
        for radius in radii:
            # The paper's endpoints have absolute indices k+R+1 and k-R.
            assert 0 <= rank - radius - 1 < rank + radius < len(truth)
            span = truth[rank + radius] - truth[rank - radius - 1]
            spans[radius] = span
            span_moments[radius] += width * span**2
        errors = {
            index: abs(middle - truth[index - preceding_count - 1])
            for index in scoring_indices
        }
        cells.append((width, left, cell, preceding_count + rank, spans, errors))

    gap_cubes = sum((right - left)**3 for left, right in pairwise(truth))
    for radius, moment in span_moments.items():
        assert moment <= (2 * radius + 1)**2 * gap_cubes

    checked = 0
    for samples in sample_words:
        sorted_samples = sorted(samples)
        estimates = predict(grid, samples, scoring_indices)
        raw_moment = Fraction(0)
        ranked_moment = Fraction(0)
        raw_max = 0
        ranked_max = 0
        layer_width = dict.fromkeys(radii, Fraction(0))
        layer_integral = dict.fromkeys(radii, Fraction(0))
        for width, left, cell, count, spans, errors in cells:
            estimate_count = sorted_samples[cell]
            raw_error = abs(samples[cell] - count)
            rank_error = abs(estimate_count - count)
            raw_moment += width * raw_error**6
            ranked_moment += width * rank_error**6
            raw_max = max(raw_error, raw_max)
            ranked_max = max(rank_error, ranked_max)
            for index, estimate in estimates.items():
                assert (estimate <= left) == (index <= estimate_count)
            if rank_error == 0:
                continue
            radius = 1 << (rank_error - 1).bit_length()
            low, high = sorted((count, estimate_count))
            crossed_distances = sum(error for index, error in errors.items() if low < index <= high)
            assert crossed_distances <= radius * spans[radius]
            layer_width[radius] += width
            layer_integral[radius] += width * crossed_distances

        assert ranked_moment <= raw_moment
        assert ranked_max <= raw_max
        assert layer_width[1] <= grid[-1] - grid[0]
        for radius in (2, 4):
            assert layer_width[radius] * radius**6 <= 64 * ranked_moment
        for radius in radii:
            assert layer_integral[radius]**2 <= (
                radius**2 * layer_width[radius] * span_moments[radius]
            )

        direct = sum(
            (height - truth[index - preceding_count - 1])**2
            for index, height in estimates.items()
        )
        assert direct == 2 * sum(layer_integral.values())
        checked += 1
    return checked


def main():
    check_rounding_and_grid()
    grid = tuple(Fraction(i) for i in range(4))
    prefix = tuple(Fraction(i) for i in (-5, -4, -3, -2, -1))
    suffix = tuple(Fraction(i) for i in (4, 5, 6, 8, 10))
    preceding_count = 17
    first_index = preceding_count + len(prefix) + 1
    centers = (Fraction(1, 2), Fraction(1), Fraction(2), Fraction(5, 2))
    scoring_indices = tuple(
        index for index, center in enumerate(centers, first_index) if 1 <= center <= 2
    )
    assert scoring_indices == (first_index + 1, first_index + 2)

    raw_sample_values = range(first_index - 1, first_index + len(centers))
    sample_words = tuple(product(raw_sample_values, repeat=len(grid) - 1))
    true_heights = tuple(Fraction(i, 2) for i in range(7))
    checked = 0
    truth_models = 0
    for truth in combinations_with_replacement(true_heights, len(centers)):
        checked += check_model(
            grid, prefix + truth + suffix, preceding_count, scoring_indices, sample_words
        )
        truth_models += 1
    print(f"PASS {truth_models} rational zero lists × {len(sample_words)} count words = {checked} cases")
    print("Checked absolute indices, both crossings, multiplicity, closed scoring, ties and endpoints,")
    print("L6/L-infinity sorting bounds, cubed gaps, dyadic layers, and squared height error.")


if __name__ == "__main__":
    main()
