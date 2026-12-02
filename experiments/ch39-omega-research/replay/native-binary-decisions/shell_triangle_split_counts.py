"""Classify symmetric splits of three short exact-count tickets at five fair bits.

Run from the replay directory with python-flint 0.9.0 using
    python3 native-binary-decisions/shell_triangle_split_counts.py .
"""

from math import comb

import shell_triangle_count_bias as model

calibration = model.calibration


def window_margins(displacement):
    """Positive margins at all eight endpoints certify a simultaneous pass."""
    settings = ((29, 3008, 18), (1, 2978 - displacement, 17),
                (1, 2978, 17), (1, 2978 + displacement, 17))
    return count_margins(settings)


def count_margins(settings, moments=None, indices=range(8)):
    """Evaluate the eight signed margins of a weighted menu of exact counts."""
    degree = max(length for _, length, _ in settings)
    assert degree + 7 < calibration.grid // 2
    coefficients = [(tickets * comb(length, count), length - count, count)
                    for tickets, length, count in settings]

    def likelihood(p):
        return sum(coefficient * p**success * (1-p)**fail
                   for coefficient, success, fail in coefficients)

    # The seed selects a setting before sampling. The ordinate stays fixed
    # throughout the trial, so all count likelihoods use the same p.
    grid_weights = [likelihood(p) for p, _ in calibration.data]
    atom_weights = [prior * likelihood(p) for prior, p, _ in calibration.atoms]
    mass = calibration.Fourier(grid_weights, degree, moments=moments) + sum(atom_weights)
    assert mass > 0
    width = calibration.width
    strip_weight = sum(tickets * width.cosh()**n for tickets, n, _ in settings)
    margins = []
    for j, endpoints in enumerate(calibration.limits):
        for side, (sign, boundary) in enumerate(zip((1, -1), endpoints)):
            if 2*j + side not in indices:
                continue
            offset = calibration.centers[j] - boundary
            grid = [weight * sign * (observed[j] + offset)
                    for weight, (_, observed) in zip(grid_weights, calibration.data)]
            prefix = sum(weight * sign * (observed[j] + offset)
                         for weight, (_, _, observed) in zip(atom_weights, calibration.atoms))
            if j == 3:
                cutoff = calibration.grid // 2
                strip_bound = strip_weight * (calibration.maximum + abs(boundary))
                alias_error = 4 * strip_bound * (-width*cutoff).exp() / (1-(-width).exp())
                residual = calibration.Fourier(grid, cutoff, alias_error, moments=moments)
            else:
                residual = calibration.Fourier(grid, degree + (3, 3, 7)[j], moments=moments)
            approximation = mass * calibration.arb(0, calibration.errors[j])
            margins.append(prefix + residual + approximation)
    return margins


def classify():
    # The larger positive-ordinate prefixes sharpen only decisions whose
    # directed enclosures still contain a window boundary.
    pending = list(range(31))
    passing = []
    failing = []
    for cutoff in (len(calibration.atoms), 16384, 65536):
        if cutoff > len(calibration.atoms):
            model.refine_ordinate_tail(cutoff)
        unresolved = []
        for displacement in pending:
            margins = window_margins(displacement)
            if all(value > 0 for value in margins):
                passing.append(displacement)
            elif any(value < 0 for value in margins):
                failing.append(displacement)
            else:
                unresolved.append(displacement)
        print('direct prefix', cutoff, 'unresolved displacements', unresolved, flush=True)
        pending = unresolved
        if not pending:
            break
    assert not pending, pending
    print('strictly inside', sorted(passing), flush=True)
    print('strictly outside', sorted(failing), flush=True)
    return sorted(passing), sorted(failing)


if __name__ == '__main__':
    classify()
