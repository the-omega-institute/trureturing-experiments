"""Replay the two-beat Klein64 heralding examples using exact fractions."""

import json
from fractions import Fraction
from math import prod


def gram(frame):
    return [[sum(a * b for a, b in zip(row, other)) for other in frame] for row in frame]


def projection(frame, retention):
    # Store the frame up to its common scalar, including the factor 1/sqrt(8).
    norm_squared = sum(value**2 for row in frame for value in row)
    retained = [
        [entry * (1 if i == j else retention) / norm_squared for j, entry in enumerate(row)]
        for i, row in enumerate(gram(frame))
    ]
    row_gram = gram(retained)
    purity = sum(row[i] for i, row in enumerate(row_gram))
    marginal = [[entry / purity for entry in row] for row in row_gram]
    return retained, marginal, purity / len(frame)


def pass_fraction(apparatus, beat, history):
    if apparatus == "after_first_success" and any(success for _, success in history):
        return Fraction(1, 2)
    if apparatus == "after_first_root_failure" and beat == 2 and (2, False) in history:
        return Fraction(1, 2)
    return Fraction(1)


def geometric(rate):
    return 1 / rate, (1 - rate) / rate**2


def random_sum(attempt_moments, count_moments):
    mean, variance = attempt_moments
    count_mean, count_variance = count_moments
    return count_mean * mean, count_mean * variance + count_variance * mean**2


def retry_seed_moments(first_rate, root_rate):
    fresh_leaf = random_sum((2, 0), geometric(first_rate))
    thinned_leaf = random_sum((2, 0), geometric(first_rate / 2))
    fresh = random_sum(tuple(2 * moment for moment in fresh_leaf), geometric(root_rate))
    all_thinned = random_sum(tuple(2 * moment for moment in thinned_leaf), geometric(root_rate / 2))
    # The first completed leaf uses the calibrated rate until its first success.
    after_success = tuple(
        thinned + fresh_first - thinned_first
        for thinned, fresh_first, thinned_first in zip(all_thinned, fresh_leaf, thinned_leaf)
    )

    # The first root attempt always runs. After it fails, the extra attempt
    # count is geometric at the thinned rate.
    retry_mean, retry_variance = geometric(root_rate / 2)
    fail = 1 - root_rate
    root_count = (1 + fail * retry_mean, fail * (retry_variance + root_rate * retry_mean**2))
    after_root_failure = random_sum(tuple(2 * moment for moment in fresh_leaf), root_count)
    return fresh, after_success, after_root_failure


def main():
    seed = (2, 1, 0, 0, 0, 0, 0, 0)
    empty_environment_labels = [Fraction(0)] * (len(seed) - 1)
    frame = [[Fraction(amplitude), *empty_environment_labels] for amplitude in seed]
    retention = Fraction(1, 2)
    first_frame, _, first_rate = projection(frame, retention)
    _, final_marginal, root_rate = projection(first_frame, retention)
    assert (first_rate, root_rate) == (Fraction(19, 200), Fraction(611, 5776))
    expected_marginal = ((1181, 190), (190, 41))
    assert final_marginal == [
        [Fraction(expected_marginal[i][j], 1222) if i < 2 and j < 2 else 0 for j in range(8)]
        for i in range(8)
    ]

    apparatuses = ("fresh", "after_first_success", "after_first_root_failure")
    expected_batches = (Fraction(611, 640000), Fraction(611, 2560000), Fraction(611, 640000))
    expected_moments = (
        (Fraction(243200, 611), Fraction(55720729600, 373321)),
        (Fraction(18238800, 11609), Fraction(331991431541600, 134768881)),
        (Fraction(8752800, 11609), Fraction(82347987409600, 134768881)),
    )
    all_success_calls = (
        (1, first_rate, ()),
        (1, first_rate, ((1, True),)),
        (2, root_rate, ((1, True), (1, True))),
    )
    moments = retry_seed_moments(first_rate, root_rate)
    assert moments == expected_moments
    results = {}
    for apparatus, expected_batch, (mean, variance) in zip(apparatuses, expected_batches, moments):
        # Success and failure maps share one Kraus operator and one failure
        # state. Their only parameter is the pass fraction (see README).
        assert pass_fraction(apparatus, 1, ()) == pass_fraction(apparatus, 2, ()) == 1
        rates = [
            rate * pass_fraction(apparatus, beat, history)
            for beat, rate, history in all_success_calls
        ]
        batch = prod(rates)
        assert batch == expected_batch
        results[apparatus] = {
            "all_success_path_rates": rates,
            "fixed_batch_delivery": batch,
            "seed_count_mean": mean,
            "seed_count_variance": variance,
        }

    failed_root = ((1, True), (1, True), (2, False))
    assert pass_fraction("after_first_root_failure", 1, failed_root) == 1
    assert pass_fraction("after_first_root_failure", 2, failed_root) == Fraction(1, 2)
    print(json.dumps({
        "seed_numerators": seed,
        "retention": retention,
        "isolated_rates": (first_rate, root_rate),
        "conditional_row_marginal_nonzero_block": [row[:2] for row in final_marginal[:2]],
        "apparatuses": results,
    }, default=str, indent=2))


if __name__ == "__main__":
    main()
