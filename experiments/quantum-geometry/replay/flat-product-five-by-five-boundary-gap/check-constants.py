from fractions import Fraction


def fifth_bound(parameters, lower_bounds):
    e, root_e, ell, s, rho, h = map(Fraction, parameters)
    lower_bounds = list(map(Fraction, lower_bounds))
    f = e / (1 - e)
    assert root_e >= 0 and root_e**2 >= e
    assert 0 <= ell < 1 and (1 - ell)**2 <= 1 - e
    assert s > 0 and s**2 > f
    assert rho > e + root_e + 2 * ell
    assert h >= rho + 2 * s

    first = lower_bounds[0]
    u = rho + f
    low = 1 - u - first**2
    assert 0 < u < low < 1
    assert (low - u) * low**2 > first**2 * (1 - low)**2
    for previous, next_bound in zip(lower_bounds, lower_bounds[1:]):
        assert next_bound > previous > s
        border = h / ((previous - s)**2 + h)
        assert next_bound**2 < 1 - (e + f) / 2 - border
    return 6 - (1 + lower_bounds[-1])**2 + f


primary = fifth_bound(
    ("0.01", "0.1", "0.00502", "0.1006", "0.1201", "0.3213"),
    ("0.600", "0.653", "0.690", "0.713", "0.727", "0.734", "0.738", "0.740", "0.741"),
)
secondary = fifth_bound(
    ("0.0064", "0.08", "0.00321", "0.0803", "0.0929", "0.2535"),
    ("0.600", "0.713", "0.778", "0.806", "0.817", "0.821"),
)
assert primary < Fraction("2.98")
assert secondary < Fraction("2.70")

assert Fraction("4.01") + 12 + Fraction("2.98") == Fraction("18.99")
assert Fraction("4.2936") + 12 + Fraction("2.70") == Fraction("18.9936")
assert 4 - Fraction("0.005")**2 == Fraction("3.999975")
assert 19 - Fraction("0.01") + Fraction("0.005") == Fraction("18.995")
assert 16 + Fraction("2.98") < Fraction("18.995")

root_delta = Fraction("0.0111")
endpoint = 4 - root_delta**2
assert Fraction(19, 5) < endpoint == Fraction("3.99987679")
assert root_delta <= Fraction(1, 2)
assert 19 - Fraction("0.01") + root_delta - root_delta**2 < Fraction("19.001")
assert 16 + Fraction("2.98") < Fraction("19.001")
print(f"conditional fifth bounds {primary} and {secondary}")
print(f"strict 19.001 prefix threshold for leading eigenvalue at least {endpoint}")
