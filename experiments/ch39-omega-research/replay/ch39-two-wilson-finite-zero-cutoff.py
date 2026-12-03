"""Certify the finite zero cutoff of the published two-Wilson-loop matrix."""
from fractions import Fraction as Q
from hashlib import sha256
from itertools import product
from math import ceil, comb, factorial, floor
from pathlib import Path
import json

from flint import acb, arb, ctx

SOURCE_COMMIT = "757457c599b0a4725955d6bb06cbae95f526b45e"
SOURCE_FILE = "ch39-two-wilson-prime-bandwidth.json"
SOURCE_SHA256 = "85f4613218b4fdb7a80ddc0178bc3ef6d0188d0edc615666c225682ef29d9e77"
BANDWIDTH = Q(1, 5000)
ROWS = (12, 15)
CARRIERS = (16, 17, 18)
SHAPE = Q(3822025, 12563572)
LOOP_BOUNDS = (Q(5, 8), Q(7, 4))
ROOT_BOUNDS = {16: Q(4), 17: Q(33, 8), 18: Q(17, 4)}
STRIP_BOUND = 32000
CUTOFF_EXPONENT = 20
STRIP_EXPONENT = 40
SCALE = 10**12


def ball(rational):
    return arb(rational.numerator) / rational.denominator


def encloses(value, enclosure):
    low, high = (ball(Q(endpoint, SCALE)) for endpoint in enclosure)
    return low <= value <= high


def arb_enclosure(value, scale):
    low, high = (value * scale).lower(), (value * scale).upper()
    return [int(low.floor().unique_fmpz()), int(high.ceil().unique_fmpz())]


def log_series_lower_and_upper(value, terms):
    ratio = (value - 1) / (value + 1)
    lower = 2 * sum(ratio**(2*n+1) / (2*n+1) for n in range(terms))
    tail = 2 * ratio**(2*terms+1) / ((2*terms+1) * (1-ratio**2))
    return lower, lower + tail


def rational_inputs():
    log_two_low, log_two_high = log_series_lower_and_upper(Q(2), 5)
    assert Q(2, 3) < Q(69, 100) < log_two_low <= log_two_high < Q(7, 10)
    assert log_series_lower_and_upper(Q(6), 5)[0] > Q(7, 4)
    assert 4 * Q(69, 100) + log_series_lower_and_upper(Q(19, 16), 1)[0] > Q(29, 10)
    assert sum(Q(3)**i / factorial(i) for i in range(7)) > 19
    assert Q(47, 50)**2 < Q(17, 19)
    assert 0 < SHAPE < Q(1, 3)
    assert 2 * SHAPE < LOOP_BOUNDS[0]
    assert 8 * SHAPE * (1-SHAPE) < LOOP_BOUNDS[1]
    assert all(root**2 >= m for m, root in ROOT_BOUNDS.items())
    assert 8 * Q(16, 3) * (4 + Q(16, 3)) < 400
    assert 400 * 5 * 2**4 == STRIP_BOUND

    c, v = loop_vectors()
    onset_coefficient_lower = (
        2 * Q(69, 100) * Q(47, 50) * Q(29, 10) * determinant(c, v)
    )
    assert onset_coefficient_lower > Q(1, 100)
    assert all(x > 0 for x in (*c, *v))
    assert sum(c) < Q(3, 5) and sum(v) < Q(1, 5)
    assert Q(3, 5) * (Q(7, 10) + 3) + Q(1, 5) * 3 < 3

    # The affine count-remainder numerator is bounded by 3*k for k >= 11.
    assert count_remainder_term(Q(7, 10) * 11) < 3 * 11
    assert Q(7, 3) * Q(2, 5) * Q(7, 10) < 3
    assert Q(7, 180) + Q(3, 2**11) < Q(1, 24)
    assert Q(7, 30) * 11 + Q(1, 36) < Q(1, 4) * 11
    assert max(ROOT_BOUNDS.values()) * max(LOOP_BOUNDS) * 32 < 240
    assert 192000 == 240 * 800


def count_remainder_term(log_height_upper):
    return Q(7, 3) * (Q(2, 5) * log_height_upper + 10) + Q(8, 45)


def tail_integrals(exponent):
    """Upper bounds for the sum of gamma^-4 and weighted archimedean integral."""
    height = 2**exponent
    log_height_upper = Q(7, 10) * exponent
    zeros = (
        (log_height_upper - Q(17, 12)) / 18
        + count_remainder_term(log_height_upper) / height
    ) / height**3
    archimedean = ((log_height_upper - Q(1, 4)) / 3 + Q(1, 9)) / height**3
    return zeros, archimedean


def entry_errors(arch_cut):
    zeros, archimedean = tail_integrals(CUTOFF_EXPONENT)
    far_zeros, _ = tail_integrals(STRIP_EXPONENT)
    return {
        m: [
            ROOT_BOUNDS[m] / BANDWIDTH**3 * (
                384 * (bound * zeros + STRIP_BOUND * far_zeros)
                + (64 * bound * archimedean if arch_cut else 0)
            )
            for bound in LOOP_BOUNDS
        ]
        for m in CARRIERS
    }


def determinant(left, right):
    return left[0] * right[1] - left[1] * right[0]


def determinant_error(entry_upper, entry_errors):
    a, c = entry_upper[16]
    b, d = entry_upper[17]
    ea, ec = entry_errors[16]
    eb, ed = entry_errors[17]
    return d*ea + a*ed + c*eb + b*ec + ea*ed + eb*ec


def loop_vectors():
    s = SHAPE
    return (s/2, 3*s/2 - 9*s*s/8), (s/8, s*(1-s)/2)


def bandwidth_source(a, b):
    data = Path(__file__).with_name(SOURCE_FILE).read_bytes()
    assert sha256(data).hexdigest() == SOURCE_SHA256
    source = json.loads(data)
    first, second = source["contacts_in_order"][:2]
    assert (first["column"], first["mode"], first["prime_power"]) == (17, [-1, 1], 19)
    first_enclosure = first["gap_exact_enclosure_1e12"]
    first_gap = 2*(b-a) - (arb(19)/17).log()
    assert first_gap > 0
    assert encloses(first_gap, first_enclosure)
    assert Q(first_enclosure[1], SCALE) < BANDWIDTH < Q(second["gap_exact_enclosure_1e12"][0], SCALE)
    assert BANDWIDTH < 2 * Q(first_enclosure[0], SCALE)

    c, v = loop_vectors()
    assert determinant(c, v) == SHAPE**2 * (4-7*SHAPE)/64
    assert all(f"{value}" == expected for value, expected in zip(c, source["haar"]))
    assert all(f"{value}" == expected for value, expected in zip(v, first["coefficient"]))
    atom = (arb(17)/19).sqrt() * arb(19).log() * 2*(1-first_gap/ball(BANDWIDTH))**3
    exact = {
        16: [ball(x)*arb(2).log() for x in c],
        17: [ball(x)*arb(17).log()+ball(y)*atom for x, y in zip(c, v)],
        18: [arb(0), arb(0)],
    }
    published = source["samples"][str(BANDWIDTH)]
    columns = published["columns_1e12"]
    entry_upper = {
        m: [Q(max(map(abs, endpoints)), SCALE) for endpoints in columns[str(m)]]
        for m in CARRIERS
    }
    for m in CARRIERS:
        for value, endpoints in zip(exact[m], columns[str(m)]):
            assert encloses(value, endpoints)
    minor = published["minors_1e12"]["16,17"]
    assert encloses(determinant(exact[16], exact[17]), minor)
    return first_enclosure, columns, entry_upper, minor


def h_coefficient(power, index):
    if abs(index) > power:
        return Q(0)
    sign = -1 if index % 2 else 1
    return Q(sign * comb(2*power, power+index), 4**power)


def fourier_check(t, a, b, actions):
    totals = [arb(0), arb(0)]
    for u, v in product(range(-2, 3), repeat=2):
        c = 2*SHAPE*h_coefficient(1, u)*h_coefficient(1, v)
        d = 8*SHAPE*h_coefficient(2, u)*(h_coefficient(1, v)-SHAPE*h_coefficient(2, v))
        cosine = (2*(a*u+b*v)*t).cos()
        totals[0] += ball(c)*cosine
        totals[1] += ball(d)*cosine
    assert all(total.overlaps(action) for total, action in zip(totals, actions))


def low_zero_prefix(a, b):
    height = 100
    number = int(arb(height).zeta_nzeros().unique_fmpz())
    assert number == 29
    zeros = acb.zeta_zeros(1, number+1)
    assert all(z.real == arb(1)/2 for z in zeros)
    ordinates = [z.imag for z in zeros]
    assert 0 < ordinates[0]
    assert all(left < right for left, right in zip(ordinates, ordinates[1:]))
    assert ordinates[-2] < height < ordinates[-1]

    bwidth = ball(BANDWIDTH)
    s = ball(SHAPE)
    positive = {m: [arb(0), arb(0)] for m in CARRIERS}
    negative = {m: [arb(0), arb(0)] for m in CARRIERS}
    for positive_t in ordinates[:-1]:
        for t, sums in ((positive_t, positive), (-positive_t, negative)):
            A, D = (a*t).sin()**2, (b*t).sin()**2
            E = s*A*D
            actions = (2*E, 8*E*(A-E))
            fourier_check(t, a, b, actions)
            x = bwidth*t/4
            weight = (3*bwidth)/(8*arb.pi()) * (x.sin()/x)**4
            for m in CARRIERS:
                carrier = (t*arb(m).log()).cos()
                for i, action in enumerate(actions):
                    sums[m][i] += weight * carrier * action

    pole = {}
    z = acb(0, arb(1)/2)
    x = bwidth*z/4
    weight = 3*bwidth/(8*arb.pi()) * (x.sin()/x)**4
    A, D = (a*z).sin()**2, (b*z).sin()**2
    E = s*A*D
    for m in CARRIERS:
        carrier = (z*arb(m).log()).cos()
        pole[m] = [2*weight*carrier*action for action in (2*E, 8*E*(A-E))]
        assert all(value.imag.contains(0) for value in pole[m])
        assert all(x.overlaps(y) for x, y in zip(positive[m], negative[m]))

    return {
        "height": height,
        "positive_zero_count": number,
        "first_and_last_ordinate_1e12": [arb_enclosure(t, SCALE) for t in (ordinates[0], ordinates[-2])],
        "unscaled_bilateral_zero_sum_1e12": {
            m: [arb_enclosure(x + y, SCALE) for x, y in zip(positive[m], negative[m])]
            for m in CARRIERS
        },
        "unscaled_pole_1e12": {
            m: [arb_enclosure(value.real, SCALE) for value in pole[m]] for m in CARRIERS
        },
    }


def main():
    if not __debug__:
        raise SystemExit("Replay requires Python assertions")
    ctx.prec = 160
    ctx.threads = 1
    rational_inputs()
    theta = [(1-arb(distance)/1734).acos() for distance in (244, 724, 804)]
    a, b = [angle-theta[0] for angle in theta[1:]]
    assert 0 < a < b < arb(1)/2
    first, columns, entry_upper, minor = bandwidth_source(a, b)
    height = 2**CUTOFF_EXPONENT
    strip_from = 2**STRIP_EXPONENT
    assert 2**11 <= height < strip_from < 3*10**12
    far_zeros, _ = tail_integrals(STRIP_EXPONENT)
    assert max(ROOT_BOUNDS.values()) * 384 * STRIP_BOUND * far_zeros / BANDWIDTH**3 < Q(1, 10**16)

    estimates = {}
    for name, arch_cut, threshold in (
        ("zero_cutoff", False, Q(29, 100000)),
        ("zero_and_archimedean_cutoff", True, Q(61, 10**6)),
    ):
        errors = entry_errors(arch_cut)
        minor_error = determinant_error(entry_upper, errors)
        lower = Q(minor[0], SCALE) - minor_error
        assert lower > threshold
        estimates[name] = {
            "entry_error_upper_1e12": {
                m: [ceil(error*SCALE) for error in errors[m]] for m in CARRIERS
            },
            "minor_error_upper_1e12": ceil(minor_error*SCALE),
            "minor_enclosure_1e12": [floor(lower*SCALE), ceil(minor[1]+minor_error*SCALE)],
        }
    evaluation_error = Q(1, 100000)
    evaluation_errors = {
        m: [error + evaluation_error for error in bounds]
        for m, bounds in entry_errors(arch_cut=True).items()
    }
    evaluation_minor_lower = Q(minor[0], SCALE) - determinant_error(entry_upper, evaluation_errors)
    assert evaluation_minor_lower > Q(4, 100000)

    count = int(arb(height).zeta_nzeros().unique_fmpz())
    assert count == 1839931
    print(json.dumps({
        "source_commit": SOURCE_COMMIT,
        "source_result_sha256": SOURCE_SHA256,
        "row_order": ROWS,
        "column_order": CARRIERS,
        "bandwidth": str(BANDWIDTH),
        "first_contact_1e12": first,
        "infinite_corrected_columns_1e12": columns,
        "infinite_minor_16_17_1e12": minor,
        "zero_cutoff_inclusive": height,
        "real_line_verified_through_at_least": strip_from,
        "far_strip_entry_error_upper": "1/10000000000000000",
        "positive_zero_count_at_cutoff_from_flint": count,
        "cutoff_certificates": estimates,
        "joint_cut_extra_entry_evaluation_error": str(evaluation_error),
        "joint_cut_minor_with_evaluation_error_lower_1e12": floor(evaluation_minor_lower*SCALE),
        "onset_rule": "For delta=B-B1>0 and B<=2*B1, take T=2^k with k>=11 and delta^3*T^3>=192000*k. The joint-cut minor exceeds (delta/B)^3/200 by the real-ordinate bound.",
        "independent_low_prefix": low_zero_prefix(a, b),
    }, indent=2))


if __name__ == "__main__":
    main()
