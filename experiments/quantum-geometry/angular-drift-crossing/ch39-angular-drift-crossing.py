"""Exact angular delay fixtures in the tuned initial orthonormal frame."""

from fractions import Fraction as F


def normalized_rate(w, expansion, directional_expansion):
    velocity_square = F(7, 25)
    return (
        (1 - velocity_square) * (w * expansion - directional_expansion)
        / (1 - w * velocity_square)
    )


def check_delay():
    # Divide g by c_s so the exact delay Hessian does not depend on a radical.
    cold_rate = normalized_rate(F(0), F(1), F(-1, 2))
    assert cold_rate == F(9, 25)
    assert 1 / (2 * cold_rate) == F(25, 18)
    for w in (F(0), F(1, 27), F(1, 8), F(1, 4)):
        for direction in (F(-1, 2), F(-3, 8), F(-1, 4)):
            rate = normalized_rate(w, F(1), direction)
            assert rate >= F(9, 50)
            # A stereographic angular parameter x has e_x=(1-x²)/(1+x²).
            # This exact initial angular gap is positive for x≠0.
            for x in (F(1, 10), F(1, 20), F(1, 40)):
                component_x = (1 - x*x) / (1 + x*x)
                component_y = 2*x / (1 + x*x)
                assert component_x**2 + component_y**2 == 1
                delay = (1 - component_x) / rate
                quadratic_prediction = component_y**2 / (2 * rate)
                assert delay > 0
                assert delay / quadratic_prediction == 1 + x*x

    print("Twelve initial-frame rate fixtures and three angular scales verify the delay coefficient.")
    print("Cold delay coefficient in units of 1/K0:", F(25, 18))


if __name__ == "__main__":
    check_delay()
