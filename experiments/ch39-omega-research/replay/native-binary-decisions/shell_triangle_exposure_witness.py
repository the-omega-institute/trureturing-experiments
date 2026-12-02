"""Certify a 13-exposure deficit on the 29 words targeting 18 destructive readings.

From the replay directory, with python-flint 0.9.0, run
    python3 native-binary-decisions/shell_triangle_exposure_witness.py .
"""

from shell_triangle_split_counts import calibration, count_margins


def residual_moments(cutoff):
    """Subtract the same directly integrated atoms from each additional cosine moment."""
    known = calibration.mu
    full = calibration.prime_moments(cutoff)
    weights_and_cosines = [(weight, (2*p-1)/calibration.C)
                           for weight, p, _ in calibration.atoms]
    extra = [full[k] - sum(weight*cosine.chebyshev_t(k)
                           for weight, cosine in weights_and_cosines)
             for k in range(len(known), cutoff+1)]
    return known + extra


if __name__ == '__main__':
    # Each of the 32 words has the same probability. Their likelihoods therefore
    # share a positive factor of 1/32, which cancels in each strict inequality.
    settings = ((16, 3008, 18), (13, 3007, 18), (1, 2976, 17),
                (1, 2981, 17), (1, 2990, 17))
    assert sum(words for words, _, _ in settings) == 32
    deficit = sum(words*(3008-length) for words, length, count in settings if count == 18)
    margins = count_margins(settings, residual_moments(312))
    for index, (lower, upper) in enumerate(zip(margins[::2], margins[1::2]), 1):
        print('window', index, 'lower margin', lower.str(12), 'upper margin', upper.str(12))
    assert all(margin > 0 for margin in margins)
    print('certified exposure deficit on count-18 words', deficit)
