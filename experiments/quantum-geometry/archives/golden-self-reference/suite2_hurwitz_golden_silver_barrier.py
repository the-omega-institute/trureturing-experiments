"""Exhaustive rational scans with comparisons in real quadratic fields."""

from fractions import Fraction
from math import gcd

from flint import arb

from arb_common import as_arb, fibs, run_suite


def sign(value):
    return (value > 0) - (value < 0)


def quadratic_sign(a, b, d):
    """Sign of a + b*sqrt(d), using integer arithmetic."""
    if a == 0 or b == 0 or sign(a) == sign(b):
        return sign(a or b)
    return sign(a) * sign(a * a - d * b * b)


def scan(name, interval, root, critical_denominator, caps, expected_critical, balls):
    shift, d, scale = root
    # The root is (shift + sqrt(d))/scale and the critical constant is sqrt(d)/critical_denominator.
    sqrt_d = arb(d).sqrt()
    lagrange = critical_denominator / sqrt_d
    lower, upper = interval
    cap_hits = {str(c): [] for c in caps}
    counts = {"reduced": 0, "below": 0, "above": 0, "critical_equal": 0,
              "below_violations": 0, "above_violations": 0}
    critical_hits = []
    norm_histogram = {}
    for q in range(1, 251):
        for p in range(lower * q, upper * q + 1):
            if gcd(p, q) != 1:
                continue
            counts["reduced"] += 1
            assert abs(p * p - p * q - q * q) >= 1
            translated_p = scale * p - shift * q
            norm = (
                p * p - p * q - q * q if name == "phi"
                else translated_p**2 - d * q**2
            )
            assert norm != 0
            norm_histogram[norm] = norm_histogram.get(norm, 0) + 1
            side = quadratic_sign(translated_p, -q, d)
            assert side
            side_name = "above" if side > 0 else "below"
            counts[side_name] += 1
            a = side * translated_p * q
            b = -side * q * q
            critical_cmp = quadratic_sign(
                a * critical_denominator, b * critical_denominator - scale, d
            )
            if side < 0:
                assert critical_cmp > 0
            if critical_cmp < 0:
                counts[f"{side_name}_violations"] += 1
                critical_hits.append([p, q])
            counts["critical_equal"] += critical_cmp == 0
            for c in caps:
                if quadratic_sign(a * c.numerator - scale * c.denominator, b * c.numerator, d) < 0:
                    # C(C-L)q² < 1, where L = critical_denominator/sqrt(d).
                    assert quadratic_sign(
                        d * (c.numerator**2 * q**2 - c.denominator**2),
                        -c.numerator * c.denominator * critical_denominator * q**2,
                        d,
                    ) < 0
                    cap_hits[str(c)].append([p, q])
    assert critical_hits == expected_critical
    assert counts["critical_equal"] == 0 and counts["below_violations"] == 0
    for c in caps:
        c_arb = as_arb(c)
        balls[f"{name}_cap[C={c}]"] = 1 / (c_arb * (c_arb - lagrange)).sqrt()
    return {
        "interval": list(interval),
        "max_denominator": 250,
        "counts": counts,
        "minimum_absolute_norm": min(map(abs, norm_histogram)),
        "strict_critical_hits": critical_hits,
        "strict_cap_hits": cap_hits,
    }


def evaluate():
    sqrt5 = arb(5).sqrt()
    sqrt2 = arb(2).sqrt()
    phi = (1 + sqrt5) / 2
    sigma = 1 + sqrt2
    silver_slope = sqrt2 - 1
    balls = {
        "sqrt(5)": sqrt5,
        "1/sqrt(5)": 1 / sqrt5,
        "2*sqrt(2)": 2 * sqrt2,
        "1/(2*sqrt(2))": 1 / (2 * sqrt2),
        "sigma": sigma,
        "silver_slope": silver_slope,
    }
    golden_hits = [[2, 1], [5, 3], [13, 8], [34, 21], [89, 55], [233, 144]]
    silver_hits = [[5, 2], [29, 12], [169, 70]]
    golden = scan("phi", (1, 2), (1, 5, 2), 5, (Fraction(5, 2), Fraction(3)),
                  golden_hits, balls)
    silver = scan("sigma", (2, 3), (1, 2, 1), 4, (Fraction(3), Fraction(7, 2)),
                  silver_hits, balls)
    slope = scan("slope", (0, 1), (-1, 2, 1), 4, (Fraction(3), Fraction(7, 2)),
                 [[p - 2 * q, q] for p, q in silver_hits], balls)
    assert golden["strict_cap_hits"] == {"5/2": [[2, 1]], "3": []}
    assert silver["strict_cap_hits"] == {"3": [], "7/2": []}
    assert slope["strict_cap_hits"] == {"3": [], "7/2": []}

    fib = fibs(17)
    fibonacci = []
    pell = []
    p, q = 0, 1
    for n in range(1, 17):
        fnum, fden = fib[n + 1], fib[n]
        assert fnum**2 - fnum * fden - fden**2 == (-1)**n
        fibonacci.append({"n": n, "p": fnum, "q": fden, "norm": (-1)**n})
        balls[f"fibonacci_scaled_error[{n:02}]"] = (
            fden**2 * abs(as_arb(Fraction(fnum, fden)) - phi)
        )
        p, q = p + q, 2 * p + q
        assert q**2 - 2 * p**2 == (-1)**n
        pell.append({"n": n, "P": p, "Q": q, "norm": (-1)**n})
        error_sigma = p**2 * abs(as_arb(Fraction(p + q, p)) - sigma)
        error_sqrt2 = p**2 * abs(as_arb(Fraction(q, p)) - sqrt2)
        enclosure = arb(p) / (q + p * sqrt2)
        assert error_sigma.overlaps(enclosure) and error_sqrt2.overlaps(enclosure)
        assert (enclosure < 1 / (2 * sqrt2)) == (n % 2 == 0)
        balls[f"pell_scaled_error[{n:02}]"] = enclosure
    return {"golden_scan": golden, "silver_ratio_scan": silver, "silver_slope_scan": slope,
            "fibonacci_convergents": fibonacci, "pell_convergents": pell}, balls


if __name__ == "__main__":
    run_suite("suite2", evaluate)
