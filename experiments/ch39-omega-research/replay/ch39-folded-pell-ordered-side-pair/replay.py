"""Verify the uniform native parameter estimate and its rational approach witnesses."""

from fractions import Fraction
import json
from pathlib import Path
from runpy import run_path


CAP = Fraction(137, 10000)
E_MIN = Fraction(46767, 453233)
E_MAX = Fraction(3743, 36257)
NATIVE = Path(__file__).resolve().parents[1] / "ch39-folded-pell-native-language.py"


def mobius(e, value):
    return (e + value) / (1 + e * value)


def chart(coefficients):
    w, x, a, b, z = coefficients
    return 2 * x / (w + z), (a + b) / (w + z), (w - z) / (w + z), (a - b) / (a + b)


def witness(e, cap, n, square):
    p, lower = mobius(e, cap), mobius(e, -cap)
    c = (1 - e) / (1 + e)
    t, h = cap, -cap
    u = (1 + e * t) / (n * (1 - e))
    v = (1 + e * t) / (n * (1 + e * h))
    coefficients = ((1 + t) / 2, u / 2, v * (1 + h) / 2,
                    v * (1 - h) / 2, (1 - t) / 2)
    assert all(value > 0 for value in coefficients)
    assert chart(coefficients) == (u, v, t, h)
    w, x, a, b, z = coefficients
    first = square(w, c * x, a, c * b, c * z)
    second = square(first[0], c * first[1], c * first[2], first[3], c * first[4])

    first_t = (p**2 + lower**2 / n**2) / (1 + Fraction(2, n**2))
    first_h = p * lower
    assert chart(first)[2:] == (first_t, first_h)
    magnitude = abs(chart(second)[3])
    assert magnitude == mobius(e, first_t) * abs(mobius(e, -first_h))
    upper = mobius(e, p**2) * mobius(e, -p * lower)
    naive = mobius(e, p**2)**2
    difference = upper - magnitude
    assert 0 < difference < Fraction(2, n**2)
    assert upper < naive
    return {
        "epsilon": str(e),
        "denominator": n,
        "magnitude": str(magnitude),
        "sharp_upper": str(upper),
        "composed_upper": str(naive),
        "gap_to_sharp_upper": str(difference),
    }


def main():
    p_upper = E_MAX + CAP
    derivative_lower = (
        2 * E_MIN**2 - E_MAX**2 - 3 * E_MAX * (1 + E_MAX**2) * p_upper**2
        - E_MAX**2 * p_upper**4
    )
    assert E_MIN > CAP
    assert derivative_lower > Fraction(3, 500)
    p_lower = mobius(E_MIN, CAP)
    lower_lower = mobius(E_MIN, -CAP)
    relative_upper = mobius(E_MAX, -p_lower * lower_lower) / mobius(E_MIN, p_lower**2)
    assert relative_upper < Fraction(4, 5)
    square = run_path(str(NATIVE))["square_coordinates"]
    report = {
        "parameter_interval": list(map(str, (E_MIN, E_MAX))),
        "input_cap": str(CAP),
        "derivative_quartic_lower": str(derivative_lower),
        "sharp_to_composed_ratio_upper": str(relative_upper),
        "native_witnesses": [
            witness(e, CAP, n, square)
            for e in (E_MIN, (E_MIN + E_MAX) / 2, E_MAX)
            for n in (100, 10**5)
        ],
        "boundary_witnesses": [
            witness(e, cap, 10**5, square)
            for e, cap in ((Fraction(1, 5), Fraction(0)), (Fraction(1, 5), Fraction(1, 5)),
                           (Fraction(1, 5), Fraction(1, 2)))
        ],
    }
    print(json.dumps(report, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
