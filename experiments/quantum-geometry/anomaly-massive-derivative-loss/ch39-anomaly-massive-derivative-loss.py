"""Check the local subtraction coefficient against a positive scalar cut."""

from fractions import Fraction as Q
from math import asinh, isclose, log, pi, sqrt


def check_subtraction():
    # alpha, r, W'_2|X' coefficient (with the 1/omega factor stripped).
    # The first-jet energy terms use W'^2/(8W^3) and -alpha H W'/(2W^2).
    for alpha, r in ((Q(2, 3), Q(1, 4)), (Q(-3, 7), Q(8, 9)), (Q(1, 2), Q(1))):
        first_jet_cross = r/4 - alpha/2
        frequency_slope = (alpha - r/2)/2
        assert first_jet_cross*frequency_slope == -(alpha - r/2)**2/4

    # Matched thresholds 1,2,3 at common xi=1/4. The scalar cut is
    # s^2 times a nonnegative second difference of (1-x/s)_+^(5/2).
    thresholds = (1, 2, 3)
    weights = (1, -2, 1)
    masses = [sqrt(x)/2 for x in thresholds]
    alpha = 0.5
    log_sum = sum(c*alpha**2*log(m) for c, m in zip(weights, masses))
    expected = -log_sum/(48*pi*pi)
    assert expected > 0

    def integrand(y):
        if y == 0:
            return 0.0
        return sum(c*max(1-x*y, 0)**2.5 for c, x in zip(weights, thresholds))/y

    total = 0.0
    count = 4096
    boundaries = (0.0, 1/3, 0.5, 1.0)
    for left, right in zip(boundaries, boundaries[1:]):
        step = (right-left)/count
        interior = sum((4 if j % 2 else 2)*integrand(left+j*step)
                       for j in range(1, count))
        total += step*(integrand(left)+interior+integrand(right))/3
    assert isclose(total/(384*pi*pi), expected, rel_tol=1e-9)

    scale, cutoff = 3, 200
    primitives = [asinh(cutoff/(scale*m)) - cutoff/sqrt(cutoff**2+(scale*m)**2)
                  for m in masses]
    finite_part = sum(c*alpha**2*p for c, p in zip(weights, primitives))
    assert isclose(finite_part, -log_sum, rel_tol=1e-6)
    print(f"Positive scalar moment {expected:.12g}; radial finite part {finite_part:.12g}.")


def check_oscillatory_response():
    # Apply X' variation at a=t to the positive-frequency test on its
    # interior. For f=N^-r exp(iNt), its normalization removes N^(3-r).
    t = 5
    for order in (1, 3, 5):
        errors = []
        for n in (32, 64, 128):
            second = -(n**2)*n**(-order)
            third = -1j*n**3*n**(-order)
            value = third/t - second/t**2
            errors.append(abs(value*n**(order-3) + 1j/t))
        assert isclose(errors[0]/errors[-1], 4)
    print("The normalized highest derivative has a nonzero limit for all three norms.")


if __name__ == "__main__":
    check_subtraction()
    check_oscillatory_response()
