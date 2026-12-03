#!/usr/bin/env python3
"""Replay rational endpoints for the fixed-continuum photon exclusion."""

from fractions import Fraction as Q
from hashlib import sha256
import json
from math import comb, factorial, isqrt
from pathlib import Path

MODEL_PIN = "fcbd199db37a151a0c8f7fc36ef1fcc5e365b7e8"
MODEL_INPUTS = {
    "ch39-central-weak-vortex.md": "3821c4356c1647a8c0970d44a4162ddc24c66eab9e2df265cd249c10b9efa2aa",
    "ch39-weak-phase-diagram.md": "b7b99acbf9f8f6bc5542380b7f0b7fd5999bfe84a3edc6ea0a848429bbdf5457",
    "ch39-weak-quartic-selection.md": "3aacecea5f29d5c2cf3da01d22cde0d667dbd8af5a4e374a12e17bdaf2dcfc50",
    "ch39-photon-flux-window.md": "d4e360b377bfdc9263cb019247d8197112b7b3e2eb62a15b17a4568c4cb82084",
    "ch39-prime-cubic-flux-selector.md": "70734fd9fcf81e3dd3f8f9f3eb4f8667a7b7e17c43cb1ef6d6b8fc14952752f5",
}
GRID = 10**14


def pi_bounds():
    def atan_bounds(inverse):
        x = Q(1, inverse)
        lower = sum((-1)**k * x**(2*k+1) / (2*k+1) for k in range(12))
        return lower, lower + x**25 / 25

    a_lo, a_hi = atan_bounds(5)
    b_lo, b_hi = atan_bounds(239)
    return 16*a_lo - 4*b_hi, 16*a_hi - 4*b_lo


def sqrt_bounds(lo, hi):
    lo, hi = lo * GRID**2, hi * GRID**2
    return (Q(isqrt(lo.numerator // lo.denominator), GRID),
            Q(isqrt(hi.numerator // hi.denominator) + 1, GRID))


def exp_negative_bounds(lo, hi):
    def partial_sum(x):
        return sum((-x)**k / factorial(k) for k in range(40))

    lower = GRID * partial_sum(hi)
    upper = GRID * (partial_sum(lo) + lo**40 / factorial(40))
    return (Q(lower.numerator // lower.denominator, GRID),
            Q(-(-upper.numerator // upper.denominator), GRID))


def quartic_bounds(h, pi, multiplier):
    h_lo, h_hi = h
    pi_lo, pi_hi = pi
    along = exp_negative_bounds(multiplier*pi_lo*h_lo, multiplier*pi_hi*h_hi)
    across = exp_negative_bounds(multiplier*pi_lo/h_hi, multiplier*pi_hi/h_lo)

    def theta_bounds(residue, ratio):
        lo, hi = ratio
        assert 0 < lo <= hi < 1
        squares = [j*j for j in range(-5, 6) if j % 3 == residue]
        tail = 2 * hi**36 / (1 - hi**13)
        return sum(lo**s for s in squares), sum(hi**s for s in squares) + tail

    a0, a1 = (theta_bounds(r, along) for r in (0, 1))
    b0, b1 = (theta_bounds(r, across) for r in (0, 1))
    return tuple(a0[i]*b0[i] + 2*a1[i]*b1[i] for i in range(2))


def beta_bounds(w, h, pi):
    h_lo, h_hi = h
    pi_lo, pi_hi = pi
    ratio_lo, ratio_hi = sqrt_bounds(h_lo/pi_hi, h_hi/pi_lo)
    root_lo, root_hi = sqrt_bounds(Q(1, 2), Q(1, 2))
    exp_lo, exp_hi = exp_negative_bounds(pi_lo/h_hi, pi_hi/h_lo)

    def denominator(root, ratio, h_over_pi):
        return (root + ratio*w/4)**2 / Q(3, 4) + w*(1 + h_over_pi*w/4)

    return (exp_lo / denominator(root_hi, ratio_hi, h_hi/pi_lo),
            exp_hi / denominator(root_lo, ratio_lo, h_lo/pi_hi))


def lower_endpoint():
    w = Q("2.887074")
    a = w / 2
    z = a - 1
    n = (1 - 2*z, 3 - 2*z - 3*a/8, Q(2))
    assert 0 < z < Q(1, 2) and all(c > 0 for c in n)
    assert a*z / 8 < 1
    coefficients = [sum(n[j]*n[k-j] for j in range(3) if 0 <= k-j < 3)
                    for k in range(5)]
    coefficients[1] -= a / 2
    coefficients[2] -= a / 2

    def certify(left, right, depth):
        # Transform to the power basis on [0,1], then to the Bernstein basis.
        size = right - left
        powers = [sum(coefficients[k]*comb(k, j)*left**(k-j)*size**j
                      for k in range(j, 5)) for j in range(5)]
        bernstein = [sum(powers[j]*Q(comb(k, j), comb(4, j))
                         for j in range(k+1)) for k in range(5)]
        if min(bernstein) > 0:
            return 1
        assert depth > 0
        mid = (left + right) / 2
        return certify(left, mid, depth-1) + certify(mid, right, depth-1)

    return w, certify(Q(0), z, 12)


def check_shape(h, pi, lower, upper_bracket, degree_two_bracket):
    i0_lo, i0_hi = quartic_bounds(h, pi, Q(2, 3))
    i3_lo, i3_hi = quartic_bounds(h, pi, Q(1, 3))
    assert 1 < i0_lo <= i0_hi and 1 < i3_lo <= i3_hi
    w_left, w_right = map(Q, upper_bracket)
    assert lower < w_left < w_right < Q(9, 2)

    def split(w, i3, beta):
        return 2*w - 9 + (w-1)**2*beta/(1+beta) + (6-w)**2/(4*i3)

    assert split(w_left, i3_lo, beta_bounds(w_left, h, pi)[1]) < 0
    assert split(w_right, i3_hi, beta_bounds(w_right, h, pi)[0]) > 0

    def center(ratio, i0):
        return 4*ratio - (4*ratio-2)**2 + (4*ratio-1)**2/i0

    ratio_left, ratio_right = map(Q, degree_two_bracket)
    assert 1 < ratio_left < ratio_right
    assert center(Q(1), i0_hi) > 0
    assert center(ratio_left, i0_hi) > 0 > center(ratio_right, i0_lo)
    return {
        "degree_one_necessary_open_interval_at_lambda_over_g_squared_one":
            ["2.887074", upper_bracket[1]],
        "strict_bracket_for_split_inequality_cutoff": upper_bracket,
        "strict_bracket_for_degree_two_center_inequality_cutoff": degree_two_bracket,
        "degree_two_lambda_over_g_squared_strict_lower_bound": degree_two_bracket[0],
    }


def check_algebra():
    # Products of these small Gaussian integers are represented exactly.
    for p, q in ((1, 1j), (2-3j, 4+1j), (-7+4j, 2-6j), (1j, 1j)):
        top = -1j*(p*q.conjugate() - q*p.conjugate())
        assert top == -2*(p.conjugate()*q).imag
        circular = -1j*(p*(-1j*p.conjugate()) - 1j*p*p.conjugate())
        assert circular == -2*abs(p*p.conjugate())
    young = Q(8, 7)
    other = young / (young - 1)
    assert 2*young == Q(16, 7) and 4*young+other == Q(88, 7)
    endpoint = 1 + Q(7, 16)
    assert (endpoint-1)*max(2*young, Q(11, 7)*endpoint) == 1


def main():
    for name, digest in MODEL_INPUTS.items():
        assert sha256(Path(__file__).with_name(name).read_bytes()).hexdigest() == digest
    check_algebra()
    pi = pi_bounds()
    lower, leaves = lower_endpoint()
    print(json.dumps({
        "evidence": "rational certificate for the numerical steps of a written proof",
        "model_pin": MODEL_PIN,
        "lower_endpoint_bernstein_subintervals": leaves,
        "dimensionless_w": "g^2 v^2 / pi",
        "square": check_shape((Q(1), Q(1)), pi, lower,
                              ["4.126959", "4.126960"], ["25.636490", "25.636491"]),
        "one_to_three": check_shape(sqrt_bounds(Q(3), Q(3)), pi, lower,
                                    ["4.014641", "4.014642"], ["46.943579", "46.943580"]),
    }, indent=2))


if __name__ == "__main__":
    main()
